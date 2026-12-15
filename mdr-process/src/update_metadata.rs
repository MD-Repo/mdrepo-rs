//! Replace an existing simulation's metadata text without reprocessing it.
//!
//! A wrong sentence in a description used to cost a full `reprocess`: every
//! original file fetched from iRODS, the trajectories processed again, and
//! everything pushed back. Only two things hold the text: the simulation's row
//! and the `mdrepo-metadata.toml` uploaded beside its original files, which
//! `reprocess` reads back. This replaces those two and nothing else.
//!
//! Only fields that are text about the simulation may change. Anything that
//! decides what processing produced -- a file name, the timestep, the
//! temperature, the ligands -- must equal what is there already, or the
//! command refuses and names the fields: those need `reprocess`.

use crate::{reprocess::irods_fetch, ticket::dsn_for, types::UpdateMetadataArgs};
use anyhow::{Result, anyhow, bail};
use diesel::Connection;
use dotenvy::dotenv;
use libmdrepo::{
    common::{get_md5, get_simulation_id},
    metadata::{Level, Meta, MetaCheckOptions},
};
use log::{debug, info};
use mdr_db::models::{SimulationUpdate, UploadedFileUpdate};
use serde_json::Value;
use std::{env, fs, path::Path, process::Command};

/// The metadata fields this command may change: prose and labels the import
/// copies into the simulation's row verbatim, which no processed file depends
/// on.
pub const UPDATABLE: &[&str] = &[
    "description",
    "short_description",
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
    if row.alias != new.alias {
        bail!(
            "{mdrepo_id} is {:?}, but {} describes {:?}",
            row.alias.unwrap_or_default(),
            args.meta.display(),
            new.alias.clone().unwrap_or_default()
        );
    }
    let file_id = mdr_db::ops::find_uploaded_file_id(&mut conn, sim_id, META_FILENAME)?
        .ok_or_else(|| anyhow!("{mdrepo_id} has no uploaded {META_FILENAME}"))?;

    // What is uploaded now, which the new file must agree with outside the
    // text fields.
    let irods_path = format!(
        "/iplant/home/shared/mdrepo/{server}/release/{mdrepo_id}/original/{META_FILENAME}"
    );
    let scratch = env::temp_dir().join(format!(
        "mdr-update-metadata-{mdrepo_id}-{}",
        std::process::id()
    ));
    fs::create_dir_all(&scratch)?;
    let result = (|| -> Result<()> {
        let current_path = scratch.join(META_FILENAME);
        irods_fetch(Path::new(&irods_path), &current_path)?;
        let current = Meta::from_file(&current_path)?;

        let fixed = fixed_differences(&current, &new)?;
        if !fixed.is_empty() {
            bail!(
                "{mdrepo_id}: {} changes {}, which only `mdr-process reprocess` may change",
                args.meta.display(),
                fixed.join(", ")
            );
        }
        let changed = text_differences(&current, &new)?;
        if changed.is_empty() {
            info!("{mdrepo_id}: the metadata is already as given; nothing to do");
            return Ok(());
        }
        info!("{mdrepo_id}: changes {}", changed.join(", "));
        if args.dry_run {
            info!("{mdrepo_id}: dry run, nothing written");
            return Ok(());
        }

        // The file first: a row updated beside a stale file would be undone
        // by the next reprocess, which reads the file. A file replaced beside
        // a stale row is put right by running this again.
        let md5 = get_md5(&args.meta)?;
        let size = i64::try_from(fs::metadata(&args.meta)?.len())?;
        irods_put(&args.meta, &irods_path)?;
        let check = scratch.join("uploaded.toml");
        irods_fetch(Path::new(&irods_path), &check)?;
        let landed = get_md5(&check)?;
        if landed != md5 {
            bail!(
                "{mdrepo_id}: {irods_path} has md5 {landed} after the upload, not {md5}"
            );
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
    })();
    if let Err(e) = fs::remove_dir_all(&scratch) {
        debug!(r#"Leaving "{}": {e}"#, scratch.display());
    }
    result
}

// --------------------------------------------------
/// The top-level fields outside [`UPDATABLE`] on which two metadata files
/// disagree, by TOML key.
pub fn fixed_differences(current: &Meta, new: &Meta) -> Result<Vec<String>> {
    differences(current, new, |k| !UPDATABLE.contains(&k))
}

/// The [`UPDATABLE`] fields on which two metadata files disagree.
pub fn text_differences(current: &Meta, new: &Meta) -> Result<Vec<String>> {
    differences(current, new, |k| UPDATABLE.contains(&k))
}

fn differences(
    current: &Meta,
    new: &Meta,
    keep: impl Fn(&str) -> bool,
) -> Result<Vec<String>> {
    let (Value::Object(a), Value::Object(b)) =
        (serde_json::to_value(current)?, serde_json::to_value(new)?)
    else {
        bail!("metadata did not serialize to an object");
    };
    let mut keys: Vec<&String> = a.keys().chain(b.keys()).filter(|k| keep(k)).collect();
    keys.sort();
    keys.dedup();
    Ok(keys
        .into_iter()
        .filter(|k| {
            a.get(*k).unwrap_or(&Value::Null) != b.get(*k).unwrap_or(&Value::Null)
        })
        .cloned()
        .collect())
}

// --------------------------------------------------
/// Upload one file over an existing iRODS object, one transfer thread, as
/// `irods_fetch` reads one (see its note on CyVerse's connection ceiling).
fn irods_put(local: &Path, irods_path: &str) -> Result<()> {
    let mut cmd = Command::new("gocmd");
    cmd.args([
        "put",
        "-f",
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

    fn meta(extra: &str) -> Meta {
        toml::from_str(&format!(
            r#"
toml_version = 2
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
{extra}
"#
        ))
        .unwrap()
    }

    #[test]
    fn text_changes_are_allowed() {
        let a =
            meta("short_description = \"old\"\ndescription = \"v-rescale thermostat\"");
        let b = meta("short_description = \"new\"\ndescription = \"sd integrator\"");
        assert!(fixed_differences(&a, &b).unwrap().is_empty());
        assert_eq!(
            text_differences(&a, &b).unwrap(),
            vec!["description", "short_description"]
        );
    }

    #[test]
    fn a_processing_field_is_refused() {
        let a = meta("short_description = \"x\"");
        let mut b = meta("short_description = \"x\"");
        b.integration_timestep_fs = 2.0;
        b.structure_file_name = "other.gro".to_string();
        assert_eq!(
            fixed_differences(&a, &b).unwrap(),
            vec!["integration_timestep_fs", "structure_file_name"]
        );
    }

    #[test]
    fn the_same_file_changes_nothing() {
        let a = meta("short_description = \"x\"\ndescription = \"y\"");
        let b = meta("short_description = \"x\"\ndescription = \"y\"");
        assert!(fixed_differences(&a, &b).unwrap().is_empty());
        assert!(text_differences(&a, &b).unwrap().is_empty());
    }
}
