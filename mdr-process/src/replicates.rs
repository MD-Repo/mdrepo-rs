//! `process --add-replicates-simulation-id`: an upload's trajectories become
//! more replicates of a simulation already in MDRepo (mdrepo-rs#145).
//!
//! By Travis's rule (mdrepo-agent#189) a deposit with the same topology and
//! parameters as an existing simulation is more replicates of it, not a new
//! entry. Without this, such an upload could only be refused, or replace the
//! simulation's replicates by a reprocess.
//!
//! It adds nothing new to processing. The simulation's originals are fetched
//! from iRODS (as `reprocess` does), the upload's trajectories are put beside
//! them, the metadata TOML's `trajectory_file_names` is extended, and the
//! simulation is reprocessed from that directory with its original files
//! replaced. So the tarballs, the example trajectory, the duration, RMSD/RMSF
//! and `md_replicate` all come from every replicate, as for a simulation that
//! arrived with all of them; and a later `reprocess` keeps them, since they
//! are in the TOML and `trajectories.tar` it fetches.
//!
//! Before any of that, which is where mutation starts, the upload is refused
//! when it:
//!
//! - is not valid metadata on its own;
//! - has a different timestep, sampling frequency or temperature (an entry
//!   holds one of each);
//! - has a trajectory byte-identical to one of the simulation's (that is the
//!   same run, not a replicate);
//! - has a different topology: its first trajectory is processed with its
//!   own structure and topology and with the simulation's, and the two must
//!   give the same atoms (name, residue name, chain, element, in order) and
//!   bonds. Skipped when its structure and topology files are the
//!   simulation's, byte for byte. #144's topology hash can replace this once
//!   it is stored.
//!
//! Everything else in the upload (its description, creators, additional
//! files) is not used: the simulation's metadata stands.

use crate::{
    mmcif_writer::MmcifAtoms,
    process::{self, CPPTRAJ_ENV},
    psf_elements, psf_writer, reprocess,
    ticket::dsn_for,
    types::{ProcessArgs, ProcessResult, ProcessTrajectoryArgs, ProcessedTrajectory},
    validate,
};
use anyhow::{Result, anyhow, bail};
use dotenvy::dotenv;
use libmdrepo::{
    common::get_md5,
    metadata::{Meta, MetaCheckOptions},
};
use log::{debug, info};
use std::{
    collections::HashSet,
    env, fs,
    path::{self, Path, PathBuf},
};
use which::which;

const META_FILENAME: &str = "mdrepo-metadata.toml";

// --------------------------------------------------
/// Add the trajectories of the upload in `args.input_dir` to simulation
/// `args.add_replicates_simulation_id` as replicates, then reprocess it
pub fn add_replicates(args: &ProcessArgs) -> Result<ProcessResult> {
    dotenv().ok();
    let simulation_id = args
        .add_replicates_simulation_id
        .ok_or_else(|| anyhow!("No simulation to add replicates to"))?;
    let mdrepo_id = format!("MDR{simulation_id:08}");
    info!("Adding replicates to {mdrepo_id}");

    let staged_dir = path::absolute(&args.input_dir)?;
    let script_dir = args.script_dir.clone().unwrap_or(PathBuf::from(
        env::var("SCRIPT_DIR").map_err(|e| anyhow!("SCRIPT_DIR: {e}"))?,
    ));
    let uv = which("uv").map_err(|e| anyhow!("Failed to find uv ({e})"))?;
    let work_dir = args.work_dir.clone().unwrap_or(PathBuf::from(
        env::var("MDREPO_WORK_DIR").map_err(|e| anyhow!("MDREPO_WORK_DIR: {e}"))?,
    ));

    // The upload must be valid on its own, as for any landing
    let staged_meta_path = staged_dir.join(META_FILENAME);
    if !staged_meta_path.is_file() {
        bail!(r#"Missing TOML metadata "{}""#, staged_meta_path.display());
    }
    let staged = validate::load_canonical_meta(&staged_meta_path, &script_dir, &uv)?;
    let errors = validate::validate_meta(
        &staged_dir,
        &staged,
        Some(MetaCheckOptions {
            allow_no_pdb_uniprot: args.no_id,
            agent_imported: args.agent_imported,
        }),
    )?;
    if !errors.is_empty() {
        bail!("Errors:\n{}", errors.join("\n"));
    }

    // Only a finished, current simulation takes replicates. Its own
    // is_agent_imported decides how its TOML is read on the reprocess (an
    // agent import's has no lead contributor), not this upload's.
    let agent_imported = {
        let env_key = dsn_for(&args.server);
        let url = env::var(env_key).map_err(|e| anyhow!("{env_key}: {e}"))?;
        let mut conn =
            mdr_db::connect(&url).map_err(|e| anyhow!("Failed to connect: {e}"))?;
        let sim = mdr_db::ops::get_simulation(&mut conn, simulation_id as i64)
            .map_err(|e| anyhow!("Invalid simulation ID {simulation_id}: {e}"))?;
        if sim.is_placeholder {
            bail!("{mdrepo_id} is a placeholder: its landing has not finished");
        }
        if sim.is_deprecated {
            bail!(
                "{mdrepo_id} is deprecated: add replicates to the one that replaces it"
            );
        }
        sim.is_agent_imported
    };

    let merge_dir = work_dir
        .join("add-replicates")
        .join(args.server.to_string())
        .join(&mdrepo_id);
    fs::create_dir_all(&merge_dir)?;
    // Always the TOML as it is in iRODS: a copy left by an earlier attempt
    // has that attempt's trajectories added to it
    let merge_meta_path = merge_dir.join(META_FILENAME);
    if merge_meta_path.exists() {
        fs::remove_file(&merge_meta_path)?;
    }
    let existing = reprocess::fetch_originals(&args.server, &mdrepo_id, &merge_dir)?;

    let differences = parameter_differences(&existing, &staged);
    if !differences.is_empty() {
        bail!(
            "The upload's parameters are not {mdrepo_id}'s:\n{}",
            differences.join("\n")
        );
    }

    let mut staged_names = staged.trajectory_file_names.clone();
    staged_names.sort();
    check_not_duplicates(&merge_dir, &existing, &staged_dir, &staged_names)?;

    let names = new_trajectory_names(&existing.trajectory_file_names, &staged_names);
    for (from, to) in staged_names.iter().zip(&names) {
        if from != to {
            info!(
                r#"Trajectory "{from}" is added as "{to}": {mdrepo_id} has a "{from}""#
            );
        }
        link_or_copy(&staged_dir.join(from), &merge_dir.join(to))?;
    }

    // The topology, unless the upload's structure and topology are the
    // simulation's, byte for byte
    let same_files = [
        (&staged.structure_file_name, &existing.structure_file_name),
        (&staged.topology_file_name, &existing.topology_file_name),
    ]
    .iter()
    .map(|(ours, theirs)| {
        Ok(get_md5(&staged_dir.join(ours))? == get_md5(&merge_dir.join(theirs))?)
    })
    .collect::<Result<Vec<bool>>>()?;
    if same_files.iter().all(|&same| same) {
        debug!("The upload's structure and topology files are {mdrepo_id}'s");
    } else {
        let check_dir = merge_dir.join("topology-check");
        if check_dir.is_dir() {
            fs::remove_dir_all(&check_dir)?;
        }
        let cpptraj = process::find_cpptraj(env::var_os(CPPTRAJ_ENV))?;
        let convert_python = process::find_convert_python(&uv, &script_dir)?;
        let one = |input_dir: &Path, meta: &Meta, trajectory: &str, out: &str| {
            process::process_trajectory(ProcessTrajectoryArgs {
                trajectory_num: 0,
                trajectory_file_name: trajectory,
                structure_file_name: &meta.structure_file_name,
                topology_file_name: &meta.topology_file_name,
                input_dir,
                processed_dir: &check_dir.join(out),
                script_dir: &script_dir,
                uv: &uv,
                convert_python: &convert_python,
                cpptraj: &cpptraj,
            })
        };
        // One trajectory read by both topologies: a difference is the
        // topologies', and the second shows the trajectory fits the
        // simulation's
        let ours = one(&staged_dir, &staged, &staged_names[0], "upload")?;
        let theirs = one(&merge_dir, &existing, &names[0], "simulation")?;
        if let Some(difference) =
            graph_difference(&topology_graph(&ours)?, &topology_graph(&theirs)?)
        {
            bail!("The upload's topology is not {mdrepo_id}'s: {difference}");
        }
        fs::remove_dir_all(&check_dir)?;
    }

    let mut all_names = existing.trajectory_file_names.clone();
    all_names.extend(names.iter().cloned());
    let text = fs::read_to_string(&merge_meta_path)?;
    fs::write(&merge_meta_path, with_trajectories(&text, &names)?)?;
    info!(
        "{mdrepo_id}: {} replicate(s), {} added",
        all_names.len(),
        names.len()
    );

    let result = process::process(&ProcessArgs {
        input_dir: merge_dir.clone(),
        script_dir: Some(script_dir),
        work_dir: Some(work_dir),
        out_dir: None,
        server: args.server.clone(),
        reprocess_simulation_id: Some(simulation_id),
        // If it had no PDB/UniProt IDs before, let it stand
        no_id: true,
        agent_imported,
        force: args.force,
        dry_run: args.dry_run,
        skip_output_checks: args.skip_output_checks,
        // trajectories.tar and the TOML change
        replace_original_files: true,
        blast_num_threads: args.blast_num_threads,
        transfer_threads: args.transfer_threads,
        // The simulation keeps the ticket it landed with
        ticket_id: None,
        add_replicates_simulation_id: None,
    })?;

    if !args.dry_run {
        debug!(r#"Removing "{}""#, merge_dir.display());
        fs::remove_dir_all(&merge_dir)?;
    }
    Ok(result)
}

// --------------------------------------------------
/// What the upload declares differently from the simulation, of what an
/// entry holds one of for all its replicates. The engine version and the
/// run length are not compared (an open question for Travis on #144).
pub fn parameter_differences(existing: &Meta, staged: &Meta) -> Vec<String> {
    let mut differences = vec![];
    if existing.integration_timestep_fs != staged.integration_timestep_fs {
        differences.push(format!(
            "integration_timestep_fs: {} here, {} in the upload",
            existing.integration_timestep_fs, staged.integration_timestep_fs
        ));
    }
    if existing.sampling_frequency_ps != staged.sampling_frequency_ps {
        differences.push(format!(
            "sampling_frequency_ps: {:?} here, {:?} in the upload",
            existing.sampling_frequency_ps, staged.sampling_frequency_ps
        ));
    }
    if existing.temperature_kelvin != staged.temperature_kelvin {
        differences.push(format!(
            "temperature_kelvin: {:?} here, {:?} in the upload",
            existing.temperature_kelvin, staged.temperature_kelvin
        ));
    }
    differences
}

// --------------------------------------------------
/// Refuse an upload trajectory byte-identical to one of the simulation's:
/// the same run deposited twice is not a replicate of itself
fn check_not_duplicates(
    merge_dir: &Path,
    existing: &Meta,
    staged_dir: &Path,
    staged_names: &[String],
) -> Result<()> {
    let mut theirs = vec![];
    for name in &existing.trajectory_file_names {
        theirs.push((get_md5(&merge_dir.join(name))?, name));
    }
    for name in staged_names {
        let md5 = get_md5(&staged_dir.join(name))?;
        if let Some((_, same)) = theirs.iter().find(|(m, _)| *m == md5) {
            bail!(
                r#"Trajectory "{name}" is the simulation's "{same}", byte for byte: \
                 the same run, not a replicate"#
            );
        }
    }
    Ok(())
}

// --------------------------------------------------
/// The names the upload's trajectories take in the simulation, in order. A
/// name the simulation (or an earlier upload trajectory) already has gets
/// `_2`, `_3`, ... before its extension: deposits of one setup often name
/// their trajectories alike (PNNL's are all `lam-NN.xtc`).
pub fn new_trajectory_names(existing: &[String], staged: &[String]) -> Vec<String> {
    let mut taken: HashSet<String> = existing.iter().cloned().collect();
    let mut names = vec![];
    for name in staged {
        let mut candidate = name.clone();
        let (stem, ext) = match name.split_once('.') {
            Some((stem, ext)) if !stem.is_empty() => (stem, format!(".{ext}")),
            _ => (name.as_str(), String::new()),
        };
        let mut n = 2;
        while taken.contains(&candidate) {
            candidate = format!("{stem}_{n}{ext}");
            n += 1;
        }
        taken.insert(candidate.clone());
        names.push(candidate);
    }
    names
}

// --------------------------------------------------
/// `text`, a metadata TOML, with `added` appended to its
/// `trajectory_file_names`. Everything else, comments and layout included,
/// is kept as it was.
pub fn with_trajectories(text: &str, added: &[String]) -> Result<String> {
    let mut doc: toml_edit::DocumentMut =
        text.parse().map_err(|e| anyhow!("{META_FILENAME}: {e}"))?;
    let names = doc
        .get_mut("trajectory_file_names")
        .and_then(|item| item.as_array_mut())
        .ok_or_else(|| anyhow!("{META_FILENAME}: no trajectory_file_names array"))?;
    // One name a line, indented as the last, when the array is written that
    // way (the prefix may also hold the comment after the name before it)
    let prefix = names
        .iter()
        .last()
        .and_then(|v| v.decor().prefix())
        .and_then(|p| p.as_str())
        .and_then(|p| p.rsplit_once('\n'))
        .map(|(_, indent)| format!("\n{indent}"));
    for name in added {
        let mut value = toml_edit::Value::from(name.as_str());
        if let Some(prefix) = &prefix {
            value.decor_mut().set_prefix(prefix.as_str());
        }
        names.push_formatted(value);
    }
    Ok(doc.to_string())
}

// --------------------------------------------------
/// Hard-link `from` to `to`, or copy it when they are on different file
/// systems. A `to` with other content (an earlier attempt's) is replaced.
fn link_or_copy(from: &Path, to: &Path) -> Result<()> {
    if to.exists() {
        if get_md5(from)? == get_md5(to)? {
            return Ok(());
        }
        fs::remove_file(to)?;
    }
    if fs::hard_link(from, to).is_err() {
        fs::copy(from, to).map_err(|e| {
            anyhow!(
                r#"Failed to copy "{}" to "{}": {e}"#,
                from.display(),
                to.display()
            )
        })?;
    }
    Ok(())
}

// --------------------------------------------------
/// A processed system as a graph: each atom of full.pdb (name, residue
/// name, chain, element, in order; not its coordinates or residue number),
/// and full.psf's bonds when there is a full.psf
#[derive(Debug, PartialEq)]
pub struct TopologyGraph {
    pub atoms: Vec<[String; 4]>,
    pub bonds: Option<Vec<(usize, usize)>>,
}

fn topology_graph(trajectory: &ProcessedTrajectory) -> Result<TopologyGraph> {
    // mdrepo-rs#141: with its pdbs set aside (they cannot hold the
    // coordinates), a replicate's atoms are the topology's table
    let atoms = if trajectory.pdbs_unpublished.is_some() {
        let dir = Path::new(&trajectory.directory_name);
        let (atoms, _) =
            MmcifAtoms::for_dir(dir, &trajectory.full_pdb, &trajectory.min_pdb)?;
        atoms
            .full
            .atoms
            .into_iter()
            .map(|a| [a.name, a.resname, a.chain, a.element])
            .collect()
    } else {
        let pdb = fs::read_to_string(&trajectory.full_pdb)?;
        psf_writer::read_pdb(&pdb)?
            .into_iter()
            .map(|a| [a.name, a.resname, a.segid, a.element])
            .collect()
    };
    let bonds = match &trajectory.full_psf {
        Some(psf) => {
            let text = fs::read_to_string(psf)?;
            let parsed = psf_elements::parse_psf(&text)
                .map_err(|e| anyhow!(r#""{}": {e}"#, psf.display()))?;
            let mut bonds: Vec<(usize, usize)> = parsed
                .bonds
                .into_iter()
                .map(|(a, b)| (a.min(b), a.max(b)))
                .collect();
            bonds.sort_unstable();
            Some(bonds)
        }
        None => None,
    };
    Ok(TopologyGraph { atoms, bonds })
}

/// How the upload's graph differs from the simulation's, or None
pub fn graph_difference(
    ours: &TopologyGraph,
    theirs: &TopologyGraph,
) -> Option<String> {
    if ours.atoms.len() != theirs.atoms.len() {
        return Some(format!(
            "{} atoms in the upload, {} in the simulation",
            ours.atoms.len(),
            theirs.atoms.len()
        ));
    }
    if let Some((i, (a, b))) = ours
        .atoms
        .iter()
        .zip(&theirs.atoms)
        .enumerate()
        .find(|(_, (a, b))| a != b)
    {
        return Some(format!(
            "atom {} is {} in the upload, {} in the simulation",
            i + 1,
            a.join(" "),
            b.join(" ")
        ));
    }
    match (&ours.bonds, &theirs.bonds) {
        (Some(a), Some(b)) if a != b => Some(format!(
            "{} bonds in the upload, {} in the simulation{}",
            a.len(),
            b.len(),
            if a.len() == b.len() {
                ", between other atoms"
            } else {
                ""
            }
        )),
        (Some(_), None) | (None, Some(_)) => {
            Some("only one of them could be given bonds (a .psf)".to_string())
        }
        _ => None,
    }
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    fn names(v: &[&str]) -> Vec<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn new_names_are_kept_when_free() {
        assert_eq!(
            new_trajectory_names(&names(&["a.xtc"]), &names(&["b.xtc", "c.nc"])),
            names(&["b.xtc", "c.nc"])
        );
    }

    #[test]
    fn a_taken_name_is_numbered_before_its_extension() {
        assert_eq!(
            new_trajectory_names(
                &names(&["lam-00.xtc", "lam-00_2.xtc"]),
                &names(&["lam-00.xtc"])
            ),
            names(&["lam-00_3.xtc"])
        );
    }

    #[test]
    fn upload_names_do_not_take_each_others() {
        assert_eq!(
            new_trajectory_names(&names(&["md"]), &names(&["md", "md_2"])),
            names(&["md_2", "md_2_2"])
        );
    }

    #[test]
    fn a_double_extension_stays_whole() {
        assert_eq!(
            new_trajectory_names(&names(&["run.dcd.gz"]), &names(&["run.dcd.gz"])),
            names(&["run_2.dcd.gz"])
        );
    }

    #[test]
    fn trajectories_are_appended_and_the_rest_kept() -> Result<()> {
        let text = "# Submitted 2026-12-01\n\
                    trajectory_file_names = [\n    \"a.xtc\", # first\n    \"b.xtc\",\n]\n\
                    structure_file_name = \"s.pdb\" # keep me\n";
        let out = with_trajectories(text, &names(&["c.xtc", "a_2.xtc"]))?;
        assert!(out.starts_with("# Submitted 2026-12-01\n"));
        assert!(out.contains("\"a.xtc\", # first"));
        assert!(
            out.contains("\n    \"b.xtc\",\n    \"c.xtc\",\n    \"a_2.xtc\",\n]"),
            "{out}"
        );
        assert!(out.contains("structure_file_name = \"s.pdb\" # keep me"));

        let doc: toml::Table = toml::from_str(&out)?;
        let got: Vec<&str> = doc["trajectory_file_names"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_str().unwrap())
            .collect();
        assert_eq!(got, ["a.xtc", "b.xtc", "c.xtc", "a_2.xtc"]);
        Ok(())
    }

    #[test]
    fn a_one_line_array_stays_one_line() -> Result<()> {
        let text = "trajectory_file_names = [\"a.xtc\", \"b.xtc\"]\nx = 1\n";
        assert_eq!(
            with_trajectories(text, &names(&["c.xtc"]))?,
            "trajectory_file_names = [\"a.xtc\", \"b.xtc\", \"c.xtc\"]\nx = 1\n"
        );
        Ok(())
    }

    #[test]
    fn a_toml_without_trajectories_is_refused() {
        assert!(with_trajectories("structure_file_name = \"s.pdb\"\n", &[]).is_err());
        assert!(with_trajectories("trajectory_file_names = \"a\"\n", &[]).is_err());
    }

    fn meta(timestep: f64, sampling: Option<f64>, temperature: Option<u32>) -> Meta {
        let mut text = format!(
            "trajectory_file_names = [\"a.xtc\"]\n\
             structure_file_name = \"s.pdb\"\n\
             topology_file_name = \"t.top\"\n\
             integration_timestep_fs = {timestep:?}\n\
             short_description = \"x\"\n"
        );
        if let Some(s) = sampling {
            text.push_str(&format!("sampling_frequency_ps = {s:?}\n"));
        }
        if let Some(t) = temperature {
            text.push_str(&format!("temperature_kelvin = {t}\n"));
        }
        toml::from_str(&text).expect("test metadata parses")
    }

    #[test]
    fn same_parameters_have_no_differences() {
        let a = meta(2.0, Some(10.0), Some(300));
        assert!(
            parameter_differences(&a, &meta(2.0, Some(10.0), Some(300))).is_empty()
        );
    }

    #[test]
    fn each_parameter_difference_is_named() {
        let a = meta(2.0, Some(10.0), Some(300));
        let d = parameter_differences(&a, &meta(1.0, None, Some(310)));
        assert_eq!(d.len(), 3, "{d:?}");
        assert!(d[0].starts_with("integration_timestep_fs"));
        assert!(d[1].starts_with("sampling_frequency_ps"));
        assert!(d[2].starts_with("temperature_kelvin"));
    }

    fn atom(name: &str) -> [String; 4] {
        [name, "ALA", "A", "C"].map(String::from)
    }

    #[test]
    fn the_same_graph_has_no_difference() {
        let g = || TopologyGraph {
            atoms: vec![atom("N"), atom("CA")],
            bonds: Some(vec![(0, 1)]),
        };
        assert_eq!(graph_difference(&g(), &g()), None);
    }

    #[test]
    fn graphs_differ_by_count_atom_and_bonds() {
        let g = |atoms: Vec<[String; 4]>, bonds| TopologyGraph { atoms, bonds };
        let base = g(vec![atom("N"), atom("CA")], Some(vec![(0, 1)]));

        let fewer = g(vec![atom("N")], Some(vec![]));
        assert!(graph_difference(&fewer, &base).unwrap().contains("1 atoms"));

        let renamed = g(vec![atom("N"), atom("CB")], Some(vec![(0, 1)]));
        assert!(
            graph_difference(&renamed, &base)
                .unwrap()
                .starts_with("atom 2")
        );

        let unbonded = g(vec![atom("N"), atom("CA")], Some(vec![]));
        assert!(
            graph_difference(&unbonded, &base)
                .unwrap()
                .contains("0 bonds")
        );

        let no_psf = g(vec![atom("N"), atom("CA")], None);
        assert!(
            graph_difference(&no_psf, &base)
                .unwrap()
                .contains("only one")
        );
        assert_eq!(graph_difference(&no_psf, &no_psf), None);
    }
}
