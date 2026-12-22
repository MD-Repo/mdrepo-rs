//! Replace an existing simulation's metadata text without reprocessing it.
//!
//! A wrong sentence in a description used to cost a full `reprocess`: every
//! original file fetched from iRODS, the trajectories processed again, and
//! everything pushed back. Only two things hold the text: the simulation's row
//! and the `mdrepo-metadata.toml` uploaded beside its original files, which
//! `reprocess` reads back. This replaces those two and nothing else.
//!
//! Only fields that are text about the simulation and that no processed file
//! holds may change ([`UPDATABLE`]). The new file is compared, field by field,
//! with the one uploaded now, and any other difference is refused, naming the
//! fields: a file for another simulation differs in its file names, IDs,
//! ligands or contributors, and a file that changes what processing used, or
//! what a processed file holds, needs `reprocess`. `short_description` is the
//! title in `full.mmcif` and `minimal.mmcif`, so it is not updatable here. The
//! alias is not either: `promote` recognizes a promoted simulation by it.
//!
//! The uploaded file is fetched for the comparison unless the md5 recorded for
//! it already equals the new file's. iRODS is written once, by one `gocmd put`
//! verified on the server, and only when the uploaded file differs.

use crate::{reprocess::irods_fetch, ticket::dsn_for, types::UpdateMetadataArgs};
use anyhow::{Result, anyhow, bail};
use diesel::Connection;
use dotenvy::dotenv;
use libmdrepo::{
    common::{get_md5, get_simulation_id},
    metadata::{Level, Meta, MetaCheckOptions},
};
use log::{debug, info};
use mdr_db::models::{Simulation, SimulationUpdate, UploadedFileUpdate};
use std::{env, fs, path::Path, process::Command};

/// The metadata fields this command may change: prose and labels the import
/// copies into the simulation's row verbatim, which no processed file holds.
pub const UPDATABLE: &[&str] = &[
    "description",
    "run_commands",
    "forcefield",
    "forcefield_comments",
    "protonation_method",
];

const META_FILENAME: &str = "mdrepo-metadata.toml";

// --------------------------------------------------
pub fn update_metadata(args: &UpdateMetadataArgs) -> Result<()> {
    dotenv().ok();
    let simulation_id = get_simulation_id(&args.simulation_id)?;
    let sim_id = i64::try_from(simulation_id)?;
    let mdrepo_id = format!("MDR{simulation_id:08}");
    let server = &args.server;

    let new = Meta::from_file(&args.meta)?;
    let errors: Vec<String> = new
        .findings(Some(MetaCheckOptions {
            allow_no_pdb_uniprot: args.no_id,
            agent_imported: args.agent_imported,
        }))
        .into_iter()
        .filter(|f| f.level == Level::Error)
        .map(|f| f.message)
        .collect();
    if !errors.is_empty() {
        bail!(
            "{} does not pass the metadata check:\n{}",
            args.meta.display(),
            errors.join("\n")
        );
    }

    let url =
        env::var(dsn_for(server)).map_err(|e| anyhow!("{}: {e}", dsn_for(server)))?;
    let mut conn =
        mdr_db::connect(&url).map_err(|e| anyhow!("Failed to connect: {e}"))?;
    let row = mdr_db::ops::get_simulation(&mut conn, sim_id)
        .map_err(|e| anyhow!("{mdrepo_id}: {e}"))?;
    let file_id = mdr_db::ops::find_uploaded_file_id(&mut conn, sim_id, META_FILENAME)?
        .ok_or_else(|| anyhow!("{mdrepo_id} has no uploaded {META_FILENAME}"))?;
    let uploaded = mdr_db::ops::get_uploaded_file(&mut conn, file_id)?;
    let irods_path = format!(
        "/iplant/home/shared/mdrepo/{server}/release/{mdrepo_id}/original/{META_FILENAME}"
    );

    let md5 = get_md5(&args.meta)?;
    let size = i64::try_from(fs::metadata(&args.meta)?.len())?;
    let recorded_current = uploaded.md5_hash.as_deref() == Some(md5.as_str());

    // What is uploaded now. When the md5 recorded for it is the new file's,
    // the new file is that file and nothing needs fetching.
    let file_current = if recorded_current {
        true
    } else {
        let dir = tempfile::tempdir()?;
        let local = dir.path().join(META_FILENAME);
        irods_fetch(Path::new(&irods_path), &local)
            .map_err(|e| anyhow!("{mdrepo_id}: fetching {irods_path}: {e}"))?;
        let stored = Meta::from_file(&local).map_err(|e| {
            anyhow!("{mdrepo_id}: the uploaded {META_FILENAME} does not parse: {e}")
        })?;
        let refused = refusals(&stored, &new)?;
        if !refused.is_empty() {
            bail!(
                "{mdrepo_id}: {} describes another simulation, or changes what only \
                `mdr-process reprocess` may change; it differs from the uploaded \
                {META_FILENAME} in {}",
                args.meta.display(),
                refused.join(", ")
            );
        }
        get_md5(&local)? == md5
    };

    let changed = text_changes(&row, &new);
    if changed.is_empty() && recorded_current {
        info!("{mdrepo_id}: the metadata is already as given; nothing to do");
        return Ok(());
    }
    info!(
        "{mdrepo_id}: changes {}{}",
        if changed.is_empty() {
            "no text".to_string()
        } else {
            changed.join(", ")
        },
        if file_current {
            ""
        } else {
            "; uploads the file"
        }
    );
    if args.dry_run {
        info!("{mdrepo_id}: dry run, nothing written");
        return Ok(());
    }

    // The file first: a row updated beside a stale file would be undone by
    // the next reprocess, which reads the file. A file replaced beside a stale
    // row is put right by running this again, since the row's md5 is still
    // the old one. One gocmd call: it verifies the checksum on the server.
    if !file_current {
        irods_put(&args.meta, &irods_path)?;
    }

    conn.transaction(|c| {
        mdr_db::ops::update_simulation(
            c,
            sim_id,
            SimulationUpdate {
                description: Some(new.description.clone()),
                run_commands: Some(new.run_commands.clone()),
                forcefield: Some(new.forcefield.clone()),
                forcefield_comments: Some(new.forcefield_comments.clone()),
                protonation_method: Some(new.protonation_method.clone()),
                ..Default::default()
            },
        )?;
        mdr_db::ops::update_uploaded_file(
            c,
            file_id,
            UploadedFileUpdate {
                md5_hash: Some(Some(md5.clone())),
                file_size_bytes: Some(Some(size)),
                ..Default::default()
            },
        )?;
        diesel::QueryResult::Ok(())
    })
    .map_err(|e| {
        anyhow!("{mdrepo_id}: database update failed after the upload: {e}")
    })?;
    info!("{mdrepo_id}: updated");
    Ok(())
}

// --------------------------------------------------
/// The fields outside [`UPDATABLE`] on which the uploaded metadata and the
/// new file differ, including one present in only one of them. Compared as
/// parsed, so `1` and `1.0`, or a reordered table, are not differences.
pub fn refusals(stored: &Meta, new: &Meta) -> Result<Vec<String>> {
    let (serde_json::Value::Object(a), serde_json::Value::Object(b)) =
        (serde_json::to_value(stored)?, serde_json::to_value(new)?)
    else {
        bail!("metadata did not serialize to a table");
    };
    let mut keys: Vec<&String> = a.keys().chain(b.keys()).collect();
    keys.sort();
    keys.dedup();
    Ok(keys
        .into_iter()
        .filter(|k| !UPDATABLE.contains(&k.as_str()))
        .filter(|k| {
            a.get(*k).filter(|v| !v.is_null()) != b.get(*k).filter(|v| !v.is_null())
        })
        .cloned()
        .collect())
}

/// The [`UPDATABLE`] fields on which a metadata file and a row differ.
pub fn text_changes(row: &Simulation, meta: &Meta) -> Vec<&'static str> {
    let pairs: [(&'static str, Option<&str>, Option<&str>); 5] = [
        (
            "description",
            row.description.as_deref(),
            meta.description.as_deref(),
        ),
        (
            "run_commands",
            row.run_commands.as_deref(),
            meta.run_commands.as_deref(),
        ),
        (
            "forcefield",
            row.forcefield.as_deref(),
            meta.forcefield.as_deref(),
        ),
        (
            "forcefield_comments",
            row.forcefield_comments.as_deref(),
            meta.forcefield_comments.as_deref(),
        ),
        (
            "protonation_method",
            row.protonation_method.as_deref(),
            meta.protonation_method.as_deref(),
        ),
    ];
    pairs
        .into_iter()
        .filter(|(_, a, b)| a != b)
        .map(|(k, _, _)| k)
        .collect()
}

// --------------------------------------------------
/// Upload one file over an existing iRODS object, one transfer thread, as
/// `irods_fetch` reads one (see its note on CyVerse's connection ceiling),
/// gocmd checking the checksum on the server after the transfer.
fn irods_put(local: &Path, irods_path: &str) -> Result<()> {
    let mut cmd = Command::new("gocmd");
    cmd.args([
        "put",
        "-f",
        "--verify_checksum",
        "--thread_num_per_file",
        "1",
        local.to_string_lossy().as_ref(),
        irods_path,
    ]);
    debug!("Running {cmd:?}");
    let output = cmd.output()?;
    if !output.status.success() {
        bail!("{}", String::from_utf8_lossy(&output.stderr));
    }
    Ok(())
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;
    use chrono::Utc;

    const TOML: &str = r#"toml_version = 2
lead_contributor_orcid = "0000-0000-0000-0000"
trajectory_file_names = ["lam-00.xtc"]
structure_file_name = "lam-00.gro"
topology_file_name = "lam-00.tpr"
temperature_kelvin = 300
integration_timestep_fs = 1
sampling_frequency_ps = 1.0
software_name = "GROMACS"
software_version = "2025.2"
alias = "local-qipd-2o7k01/TI_lam-00"
forcefield = "AMBER99SB"
short_description = "new short"
description = "sd integrator"
"#;

    fn row() -> Simulation {
        Simulation {
            id: 5123,
            description: Some("v-rescale thermostat".into()),
            run_commands: None,
            water_type: None,
            water_density: None,
            duration: None,
            sampling_frequency: None,
            sampling_frequency_ps: Some(1.0),
            creation_date: Utc::now(),
            software_id: None,
            md_repo_ticket_id: None,
            is_placeholder: false,
            contributor_id: None,
            unique_file_hash_string: None,
            forcefield: Some("AMBER99SB".into()),
            forcefield_comments: None,
            temperature: Some(300),
            is_deprecated: false,
            protonation_method: None,
            integration_timestep_fs: Some(1.0),
            short_description: "old short".into(),
            pdb_id: None,
            is_public: false,
            alias: Some("local-qipd-2o7k01/TI_lam-00".into()),
            is_embargoed: false,
            is_coarse_grained: false,
            num_replicates: None,
            irods_ticket: None,
            is_agent_imported: true,
            superseding_simulation_id: None,
        }
    }

    /// The uploaded file, `TOML` with the old description.
    fn stored() -> Meta {
        meta(&TOML.replace("sd integrator", "v-rescale thermostat"))
    }

    fn meta(toml: &str) -> Meta {
        toml::from_str(toml).unwrap()
    }

    #[test]
    fn a_text_change_is_allowed_and_found() {
        assert!(refusals(&stored(), &meta(TOML)).unwrap().is_empty());
        assert_eq!(text_changes(&row(), &meta(TOML)), vec!["description"]);
    }

    #[test]
    fn the_same_value_written_differently_is_no_difference() {
        let new = meta(&TOML.replace(
            "integration_timestep_fs = 1\n",
            "integration_timestep_fs = 1.0\n",
        ));
        assert!(refusals(&stored(), &new).unwrap().is_empty());
    }

    #[test]
    fn another_simulations_file_is_refused() {
        // Another simulation with no alias and the same structure and
        // topology names still differs in its trajectories and IDs.
        let other = meta(
            &TOML
                .replace("lam-00.xtc", "md.xtc")
                .replace("forcefield = ", "pdb_id = \"1PEF\"\nforcefield = "),
        );
        assert_eq!(
            refusals(&stored(), &other).unwrap(),
            vec!["pdb_id", "trajectory_file_names"]
        );
    }

    #[test]
    fn a_missing_alias_is_refused() {
        let new = meta(&TOML.replace("alias = \"local-qipd-2o7k01/TI_lam-00\"\n", ""));
        assert_eq!(refusals(&stored(), &new).unwrap(), vec!["alias"]);
    }

    #[test]
    fn a_changed_alias_is_refused() {
        let new = meta(&TOML.replace("TI_lam-00\"", "TI_lam-05\""));
        assert_eq!(refusals(&stored(), &new).unwrap(), vec!["alias"]);
    }

    #[test]
    fn other_fields_are_refused() {
        let new = meta(
            &TOML
                .replace("2025.2", "2024.1")
                .replace("temperature_kelvin = 300", "temperature_kelvin = 310")
                .replace("forcefield = ", "uniprot_ids = [\"P69905\"]\nforcefield = "),
        );
        assert_eq!(
            refusals(&stored(), &new).unwrap(),
            vec!["software_version", "temperature_kelvin", "uniprot_ids"]
        );
    }

    #[test]
    fn a_changed_ligand_is_refused() {
        let with = |smiles: &str| {
            meta(&format!(
                "{TOML}\n[[ligands]]\nname = \"benzene\"\nsmiles = \"{smiles}\"\n"
            ))
        };
        assert!(
            refusals(&with("c1ccccc1"), &with("c1ccccc1"))
                .unwrap()
                .is_empty()
        );
        assert_eq!(
            refusals(&with("c1ccccc1"), &with("C1CCCCC1")).unwrap(),
            vec!["ligands"]
        );
    }

    #[test]
    fn the_short_description_is_in_the_mmcifs_and_refused() {
        let new = meta(&TOML.replace("new short", "another title"));
        assert_eq!(
            refusals(&stored(), &new).unwrap(),
            vec!["short_description"]
        );
    }

    #[test]
    fn adding_or_removing_the_frame_spacing_is_refused() {
        let new = meta(&TOML.replace("sampling_frequency_ps = 1.0\n", ""));
        assert_eq!(
            refusals(&stored(), &new).unwrap(),
            vec!["sampling_frequency_ps"]
        );
        assert_eq!(
            refusals(&new, &stored()).unwrap(),
            vec!["sampling_frequency_ps"]
        );
    }

    #[test]
    fn the_same_text_changes_nothing() {
        let new = meta(TOML);
        let mut r = row();
        r.description = new.description.clone();
        assert!(text_changes(&r, &new).is_empty());
    }
}
