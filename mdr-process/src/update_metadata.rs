//! Replace an existing simulation's metadata text without reprocessing it.
//!
//! A wrong sentence in a description used to cost a full `reprocess`: every
//! original file fetched from iRODS, the trajectories processed again, and
//! everything pushed back. Only two things hold the text: the simulation's row
//! and the `mdrepo-metadata.toml` uploaded beside its original files, which
//! `reprocess` reads back. This replaces those two and nothing else.
//!
//! Only fields that are text about the simulation, and its alias, may change.
//! The row's timestep, temperature and declared frame spacing must equal the
//! new file's, or the command refuses: a file that changes what processing
//! produced needs `reprocess`. The file must describe this simulation: by its
//! alias, or, where the row's alias is missing or in an older form, by the
//! structure and topology it names being among the simulation's uploaded
//! files, after which the alias is updated too.
//!
//! iRODS is touched once, by one `gocmd put` verified on the server, and only
//! when the md5 recorded for the uploaded file differs from the new one.

use crate::{ticket::dsn_for, types::UpdateMetadataArgs};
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
/// copies into the simulation's row verbatim, which no processed file depends
/// on, and the alias, once the uploaded files have identified the simulation.
pub const UPDATABLE: &[&str] = &[
    "description",
    "short_description",
    "run_commands",
    "forcefield",
    "forcefield_comments",
    "protonation_method",
    "alias",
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
    let mut refused = mismatches(&row, &new);
    // A row whose alias is not the file's -- none, from before the alias was
    // recorded, or an older agent's form of it ("lam-20" for
    // "local-qipd-.../TI_lam-20") -- is identified by its uploaded files
    // instead: the structure and topology the file names must be among them,
    // and an agent import names them after the system.
    if row.alias != new.alias {
        for name in [&new.structure_file_name, &new.topology_file_name] {
            if mdr_db::ops::find_uploaded_file_id(&mut conn, sim_id, name)?.is_none() {
                refused.push(format!("no uploaded file is named {name:?}"));
            }
        }
    }
    if !refused.is_empty() {
        bail!(
            "{mdrepo_id}: {} describes another simulation, or changes what only \
            `mdr-process reprocess` may change: {}",
            args.meta.display(),
            refused.join("; ")
        );
    }
    let file_id = mdr_db::ops::find_uploaded_file_id(&mut conn, sim_id, META_FILENAME)?
        .ok_or_else(|| anyhow!("{mdrepo_id} has no uploaded {META_FILENAME}"))?;
    let uploaded = mdr_db::ops::get_uploaded_file(&mut conn, file_id)?;

    // The row and the md5 the import recorded for the uploaded file say what
    // is there, without a round trip to iRODS: a file whose md5 already
    // matches is not uploaded again.
    let md5 = get_md5(&args.meta)?;
    let size = i64::try_from(fs::metadata(&args.meta)?.len())?;
    let file_current = uploaded.md5_hash.as_deref() == Some(md5.as_str());
    let changed = text_changes(&row, &new);
    if changed.is_empty() && file_current {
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
        let irods_path = format!(
            "/iplant/home/shared/mdrepo/{server}/release/{mdrepo_id}/original/{META_FILENAME}"
        );
        irods_put(&args.meta, &irods_path)?;
    }

    conn.transaction(|c| {
        mdr_db::ops::update_simulation(
            c,
            sim_id,
            SimulationUpdate {
                description: Some(new.description.clone()),
                short_description: Some(new.short_description.clone()),
                run_commands: Some(new.run_commands.clone()),
                forcefield: Some(new.forcefield.clone()),
                forcefield_comments: Some(new.forcefield_comments.clone()),
                protonation_method: Some(new.protonation_method.clone()),
                // Changed only once the uploaded files have shown this is the
                // simulation the file describes (above).
                alias: Some(new.alias.clone()),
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
/// Where a metadata file disagrees with a row on what decided its
/// processing. Which simulation the file describes is checked in
/// [`update_metadata`]: by the alias, or failing that by the uploaded files.
pub fn mismatches(row: &Simulation, meta: &Meta) -> Vec<String> {
    let mut out = vec![];
    if let Some(fs) = row.integration_timestep_fs
        && (fs - meta.integration_timestep_fs).abs() > 1e-9
    {
        out.push(format!(
            "integration_timestep_fs is {fs} here, {} in the file",
            meta.integration_timestep_fs
        ));
    }
    if row.temperature.map(i64::from) != meta.temperature_kelvin.map(i64::from) {
        out.push(format!(
            "temperature is {:?} here, {:?} in the file",
            row.temperature, meta.temperature_kelvin
        ));
    }
    if let (Some(a), Some(b)) = (row.sampling_frequency_ps, meta.sampling_frequency_ps)
        && (a - b).abs() > 1e-9
    {
        out.push(format!(
            "sampling_frequency_ps is {a} here, {b} in the file"
        ));
    }
    out
}

/// The [`UPDATABLE`] fields on which a metadata file and a row differ.
pub fn text_changes(row: &Simulation, meta: &Meta) -> Vec<&'static str> {
    let pairs: [(&'static str, Option<&str>, Option<&str>); 7] = [
        (
            "description",
            row.description.as_deref(),
            meta.description.as_deref(),
        ),
        (
            "short_description",
            Some(row.short_description.as_str()),
            Some(meta.short_description.as_str()),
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
        ("alias", row.alias.as_deref(), meta.alias.as_deref()),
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
            rmsd_values: None,
            rmsf_values: None,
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

    #[test]
    fn text_changes_are_found_and_nothing_else_refused() {
        let meta: Meta = toml::from_str(TOML).unwrap();
        assert!(mismatches(&row(), &meta).is_empty());
        assert_eq!(
            text_changes(&row(), &meta),
            vec!["description", "short_description"]
        );
    }

    #[test]
    fn another_simulation_or_a_processing_change_is_refused() {
        let meta: Meta = toml::from_str(TOML).unwrap();
        let mut r = row();
        r.integration_timestep_fs = Some(2.0);
        r.temperature = Some(310);
        assert_eq!(
            mismatches(&r, &meta).len(),
            2,
            "{:?}",
            mismatches(&r, &meta)
        );
    }

    #[test]
    fn the_alias_is_not_one_of_the_processing_fields() {
        let meta: Meta = toml::from_str(TOML).unwrap();
        let mut r = row();
        r.alias = None;
        assert!(mismatches(&r, &meta).is_empty());
        r.alias = Some("lam-00".into());
        assert!(mismatches(&r, &meta).is_empty());
        // It is updated, once the uploaded files identify the simulation.
        assert!(text_changes(&r, &meta).contains(&"alias"));
    }

    #[test]
    fn the_same_text_changes_nothing() {
        let meta: Meta = toml::from_str(TOML).unwrap();
        let mut r = row();
        r.description = meta.description.clone();
        r.short_description = meta.short_description.clone();
        assert!(text_changes(&r, &meta).is_empty());
    }
}
