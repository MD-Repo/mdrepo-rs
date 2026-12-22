//! The RMSF backfill (#169): every RMSF value, with its residue, for
//! simulations imported before mdr-process 0.56.0.
//!
//! Before 0.56.0, `get_rmsd_rmsf.py` kept every `n // 1000`-th RMSF value of
//! a system with 2,000 or more measured atoms, and nothing recorded which
//! residue a value belonged to. This recomputes RMSD and RMSF the way an
//! import does now, from the same two files (the example trajectory's
//! processed `minimal.pdb` and `minimal.xtc`), and stores them with their
//! residues in `md_simulation_rmsd_rmsf`. Nothing else is read or written:
//! no other file, table or iRODS object.
//!
//! Input is a file of simulation IDs, one per line (`106496` or
//! `MDR00106496`; blank lines and `#` comments are skipped). Per
//! simulation, in the order given:
//!
//! 1. Its "Minimal PDB structure" and "Minimal trajectory" rows in
//!    md_processed_file name the files; a trajectory over `--max-bytes` is
//!    skipped (the largest is 15 GB; the median 3.4 MB).
//! 2. Both are fetched from `release/` in iRODS with gocmd, one transfer
//!    thread each, into `<work_dir>/MDR.../`.
//! 3. `get_rmsd_rmsf.py` runs on them (`process::get_rmsd_rmsf`, as an
//!    import calls it), writing `rmsd_rmsf.json` beside them.
//! 4. The new values are compared with the stored row (`compare`). They
//!    are written only when they agree with it: the same values, or the
//!    stored RMSF is the new one thinned the old way. Anything else means
//!    the files are not the ones the stored values came from, and is
//!    reported and left alone unless `--allow-changed`.
//!
//! `--dry-run` does all of that but writes no database. With
//! `--keep-files`, a later run over the same work folder reuses the
//! downloads and each simulation's `rmsd_rmsf.json` (a cached result, as
//! in `process`), so the real run after a dry run fetches and computes
//! nothing again.
//!
//! One simulation's failure is reported and the run goes on; the report
//! (`--out`) has a row for every input line.

use crate::{
    process,
    reprocess::irods_fetch,
    ticket::dsn_for,
    types::{BackfillRmsfArgs, RmsdRmsf, Server},
};
use anyhow::{Result, anyhow};
use libmdrepo::common::get_simulation_id;
use log::{info, warn};
use mdr_db::{models::SimulationRmsdRmsf, ops};
use std::{
    env,
    fs::{self, File},
    io::Write,
    path::{Path, PathBuf},
};
use which::which;

/// How far a recomputed value may be from the stored one (Å) and still be
/// the same: the stored values are full doubles, and the same files give
/// the same numbers to ~1e-6 Å; this allows for another MDAnalysis
/// version, not for another trajectory.
pub const TOLERANCE: f64 = 0.01;

/// The default `--max-bytes`: a minimal trajectory larger than this is
/// skipped (4 GiB)
pub const DEFAULT_MAX_BYTES: u64 = 4 * 1024 * 1024 * 1024;

const MINIMAL_PDB: &str = "Minimal PDB structure";
const MINIMAL_XTC: &str = "Minimal trajectory";

/// How the recomputed values stand against the stored ones
#[derive(Debug, Clone, PartialEq)]
pub enum Agreement {
    /// No stored row
    New,
    /// The same values (within `TOLERANCE`)
    Same,
    /// The stored RMSF is the new one thinned by the old `sample()`, and
    /// the RMSD is the same
    Unthinned { stride: usize },
    /// Neither: the reason
    Changed(String),
}

impl Agreement {
    pub fn label(&self) -> &'static str {
        match self {
            Agreement::New => "new",
            Agreement::Same => "same",
            Agreement::Unthinned { .. } => "unthinned",
            Agreement::Changed(_) => "changed",
        }
    }
}

// --------------------------------------------------
/// What the old `get_rmsd_rmsf.py` `sample()` kept of `vals`: every
/// `n // 1000`-th value when there are more than 1,000 (so only from
/// 2,000 up does it drop any)
pub fn thinned(vals: &[f64]) -> Vec<f64> {
    let n = vals.len();
    if n > 1000 {
        vals.iter().step_by(n / 1000).copied().collect()
    } else {
        vals.to_vec()
    }
}

// --------------------------------------------------
/// The largest difference between two lists of the same length, or `None`
/// when the lengths differ
pub fn max_diff(a: &[f64], b: &[f64]) -> Option<f64> {
    if a.len() != b.len() {
        return None;
    }
    Some(
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs())
            .fold(0.0, f64::max),
    )
}

// --------------------------------------------------
/// Compare recomputed RMSD and RMSF with the stored row
pub fn compare(old: Option<&SimulationRmsdRmsf>, new: &RmsdRmsf) -> Agreement {
    let Some(old) = old else {
        return Agreement::New;
    };
    match max_diff(&old.rmsd_values, &new.rmsd) {
        None => {
            return Agreement::Changed(format!(
                "RMSD: {} values stored, {} now",
                old.rmsd_values.len(),
                new.rmsd.len()
            ));
        }
        Some(d) if d > TOLERANCE => {
            return Agreement::Changed(format!("RMSD differs by up to {d:.3} Å"));
        }
        _ => {}
    }
    if let Some(d) = max_diff(&old.rmsf_values, &new.rmsf) {
        return if d <= TOLERANCE {
            Agreement::Same
        } else {
            Agreement::Changed(format!("RMSF differs by up to {d:.3} Å"))
        };
    }
    let n = new.rmsf.len();
    if n > 1000 {
        let stride = n / 1000;
        if let Some(d) = max_diff(&old.rmsf_values, &thinned(&new.rmsf)) {
            return if d <= TOLERANCE {
                Agreement::Unthinned { stride }
            } else {
                Agreement::Changed(format!(
                    "RMSF thinned by {stride} differs by up to {d:.3} Å"
                ))
            };
        }
    }
    Agreement::Changed(format!(
        "RMSF: {} values stored, {n} now",
        old.rmsf_values.len()
    ))
}

// --------------------------------------------------
/// Whether to write, given the agreement and `--allow-changed`
pub fn should_write(agreement: &Agreement, allow_changed: bool) -> bool {
    !matches!(agreement, Agreement::Changed(_)) || allow_changed
}

// --------------------------------------------------
/// The row to store: the new values, with their residues when they line up
pub fn new_row(simulation_id: i64, vals: &RmsdRmsf) -> SimulationRmsdRmsf {
    let residues = vals
        .rmsf_residues
        .as_ref()
        .filter(|r| r.fits(vals.rmsf.len()));
    SimulationRmsdRmsf {
        simulation_id,
        rmsd_values: vals.rmsd.clone(),
        rmsf_values: vals.rmsf.clone(),
        chain_labels: residues.map(|r| r.chains.clone()),
        residue_numbers: residues.map(|r| r.numbers.clone()),
        insertion_codes: residues.map(|r| r.insertion_codes.clone()),
        residue_names: residues.map(|r| r.names.clone()),
    }
}

// --------------------------------------------------
/// The simulation IDs in `text`, one per line; blank lines and `#`
/// comments skipped. A line that is not an ID is an error naming it.
pub fn parse_ids(text: &str) -> Result<Vec<i64>> {
    let mut ids = vec![];
    for (i, line) in text.lines().enumerate() {
        let line = line.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let id = get_simulation_id(line).map_err(|e| anyhow!("line {}: {e}", i + 1))?;
        ids.push(id as i64);
    }
    Ok(ids)
}

// --------------------------------------------------
/// Where a processed file is in iRODS: its `local_file_path`
/// (`MDR00106496/processed/minimal.xtc`) under the server's `release/`
pub fn irods_path(server: &Server, local_file_path: &str) -> PathBuf {
    PathBuf::from(format!(
        "/iplant/home/shared/mdrepo/{server}/release/{}",
        local_file_path.trim_start_matches('/')
    ))
}

/// One row of the report
#[derive(Debug, Default)]
struct Outcome {
    status: String,
    written: bool,
    old_rmsf: Option<usize>,
    new_rmsf: Option<usize>,
    residues: bool,
    xtc_bytes: Option<i64>,
    note: String,
}

// --------------------------------------------------
pub fn backfill_rmsf(args: &BackfillRmsfArgs) -> Result<()> {
    let work_dir = match &args.work_dir {
        Some(dir) => dir.clone(),
        None => PathBuf::from(
            env::var("MDREPO_WORK_DIR").map_err(|e| anyhow!("MDREPO_WORK_DIR: {e}"))?,
        )
        .join("backfill-rmsf"),
    };
    fs::create_dir_all(&work_dir)
        .map_err(|e| anyhow!("{}: {e}", work_dir.display()))?;
    let script_dir = match &args.script_dir {
        Some(dir) => dir.clone(),
        None => PathBuf::from(
            env::var("SCRIPT_DIR").map_err(|e| anyhow!("SCRIPT_DIR: {e}"))?,
        ),
    };
    let uv = which("uv").map_err(|e| anyhow!("Failed to find uv ({e})"))?;

    let text = fs::read_to_string(&args.input)
        .map_err(|e| anyhow!("{}: {e}", args.input.display()))?;
    let ids = parse_ids(&text)?;
    info!(
        "{} simulations{}",
        ids.len(),
        if args.dry_run { " (dry run)" } else { "" }
    );

    // Read even on a dry run: the comparison needs the stored row
    let key = dsn_for(&args.server);
    let url = env::var(key).map_err(|e| anyhow!("{key}: {e}"))?;
    let mut conn =
        mdr_db::connect(&url).map_err(|e| anyhow!("Failed to connect: {e}"))?;

    let mut out =
        File::create(&args.out).map_err(|e| anyhow!("{}: {e}", args.out.display()))?;
    writeln!(
        out,
        "simulation_id\tstatus\twritten\told_rmsf\tnew_rmsf\tresidues\t\
         minimal_xtc_bytes\tnote"
    )?;

    let mut counts: Vec<(String, usize)> = vec![];
    let mut written = 0;
    for &id in &ids {
        let outcome =
            match backfill_one(&mut conn, args, id, &work_dir, &script_dir, &uv) {
                Ok(outcome) => outcome,
                Err(e) => {
                    warn!("MDR{id:08}: {e}");
                    Outcome {
                        status: "failed".into(),
                        note: e.to_string().replace(['\t', '\n'], " "),
                        ..Default::default()
                    }
                }
            };
        let num = |n: Option<usize>| n.map(|n| n.to_string()).unwrap_or_default();
        writeln!(
            out,
            "{id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            outcome.status,
            outcome.written,
            num(outcome.old_rmsf),
            num(outcome.new_rmsf),
            outcome.residues,
            outcome.xtc_bytes.map(|n| n.to_string()).unwrap_or_default(),
            outcome.note,
        )?;
        out.flush()?;
        if outcome.written {
            written += 1;
        }
        match counts.iter_mut().find(|(s, _)| *s == outcome.status) {
            Some((_, n)) => *n += 1,
            None => counts.push((outcome.status, 1)),
        }
    }

    let summary: Vec<String> = counts.iter().map(|(s, n)| format!("{s} {n}")).collect();
    info!(
        "{} simulations: {}; {written} written{}",
        ids.len(),
        summary.join(", "),
        if args.dry_run { " (dry run: none)" } else { "" }
    );
    Ok(())
}

// --------------------------------------------------
fn backfill_one(
    conn: &mut diesel::PgConnection,
    args: &BackfillRmsfArgs,
    id: i64,
    work_dir: &Path,
    script_dir: &Path,
    uv: &Path,
) -> Result<Outcome> {
    let mdrepo_id = format!("MDR{id:08}");
    let pdb_row = ops::find_processed_file_by_type(conn, id, MINIMAL_PDB)?;
    let xtc_row = ops::find_processed_file_by_type(conn, id, MINIMAL_XTC)?;
    let (Some(pdb_row), Some(xtc_row)) = (pdb_row, xtc_row) else {
        return Ok(Outcome {
            status: "no files".into(),
            note: format!("no \"{MINIMAL_PDB}\" or \"{MINIMAL_XTC}\" row"),
            ..Default::default()
        });
    };
    let xtc_bytes = xtc_row.file_size_bytes;
    if xtc_bytes.is_some_and(|n| n as u64 > args.max_bytes) {
        return Ok(Outcome {
            status: "too large".into(),
            xtc_bytes,
            note: format!("over --max-bytes {}", args.max_bytes),
            ..Default::default()
        });
    }

    let dir = work_dir.join(&mdrepo_id);
    fs::create_dir_all(&dir)?;
    let min_pdb = dir.join("minimal.pdb");
    let min_xtc = dir.join("minimal.xtc");
    irods_fetch(
        &irods_path(&args.server, &pdb_row.local_file_path),
        &min_pdb,
    )?;
    irods_fetch(
        &irods_path(&args.server, &xtc_row.local_file_path),
        &min_xtc,
    )?;

    // As an import calls it; with only the minimal files here, the pdb is
    // read (there is no minimal.atoms.tsv to take instead)
    let vals =
        process::get_rmsd_rmsf(&min_pdb, &min_pdb, &min_xtc, &dir, script_dir, uv)?;
    let old = ops::get_simulation_rmsd_rmsf(conn, id)?;
    let agreement = compare(old.as_ref(), &vals);
    let row = new_row(id, &vals);
    let residues = row.residue_numbers.is_some();

    let write = !args.dry_run && should_write(&agreement, args.allow_changed);
    if write {
        ops::upsert_simulation_rmsd_rmsf(conn, &row)?;
    }
    if !args.keep_files {
        fs::remove_dir_all(&dir)?;
    }

    let mut note = match &agreement {
        Agreement::Unthinned { stride } => {
            format!("stored RMSF kept 1 in {stride} values")
        }
        Agreement::Changed(why) => why.clone(),
        _ => String::new(),
    };
    if !residues {
        if !note.is_empty() {
            note.push_str("; ");
        }
        note.push_str("no residues from get_rmsd_rmsf.py");
    }
    Ok(Outcome {
        status: agreement.label().into(),
        written: write,
        old_rmsf: old.as_ref().map(|o| o.rmsf_values.len()),
        new_rmsf: Some(vals.rmsf.len()),
        residues,
        xtc_bytes,
        note,
    })
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::RmsfResidues;

    fn stored(rmsd: Vec<f64>, rmsf: Vec<f64>) -> SimulationRmsdRmsf {
        SimulationRmsdRmsf {
            simulation_id: 1,
            rmsd_values: rmsd,
            rmsf_values: rmsf,
            chain_labels: None,
            residue_numbers: None,
            insertion_codes: None,
            residue_names: None,
        }
    }

    fn computed(rmsd: Vec<f64>, rmsf: Vec<f64>) -> RmsdRmsf {
        RmsdRmsf {
            rmsd,
            rmsf,
            rmsf_residues: None,
        }
    }

    fn ramp(n: usize) -> Vec<f64> {
        (0..n).map(|i| i as f64 * 0.001).collect()
    }

    #[test]
    fn thinned_matches_the_old_sample() {
        // Up to 1,000: untouched
        assert_eq!(thinned(&ramp(1000)).len(), 1000);
        // 1,001-1,999: stride 1, so nothing is dropped
        assert_eq!(thinned(&ramp(1999)), ramp(1999));
        // MDR00106496: 2,772 CAs -> stride 2 -> 1,386 values
        let t = thinned(&ramp(2772));
        assert_eq!(t.len(), 1386);
        assert_eq!(t[1], ramp(2772)[2]);
        // 3,500 -> stride 3 -> ceil(3500 / 3) = 1,167
        assert_eq!(thinned(&ramp(3500)).len(), 1167);
        assert!(thinned(&[]).is_empty());
    }

    #[test]
    fn max_diff_of_lists() {
        assert_eq!(max_diff(&[1.0, 2.0], &[1.0, 2.5]), Some(0.5));
        assert_eq!(max_diff(&[], &[]), Some(0.0));
        assert_eq!(max_diff(&[1.0], &[1.0, 2.0]), None);
    }

    #[test]
    fn no_stored_row_is_new() {
        assert_eq!(
            compare(None, &computed(vec![0.0], vec![1.0])),
            Agreement::New
        );
    }

    #[test]
    fn same_values_within_tolerance() {
        let old = stored(vec![0.0, 1.0], vec![0.5, 0.7]);
        let new = computed(vec![0.0, 1.000_001], vec![0.5, 0.705]);
        assert_eq!(compare(Some(&old), &new), Agreement::Same);
    }

    #[test]
    fn unthinned_when_the_stored_rmsf_is_the_new_one_thinned() {
        let new = computed(vec![0.0, 1.0], ramp(2772));
        let old = stored(vec![0.0, 1.0], thinned(&ramp(2772)));
        assert_eq!(
            compare(Some(&old), &new),
            Agreement::Unthinned { stride: 2 }
        );
    }

    #[test]
    fn changed_when_values_differ() {
        let old = stored(vec![0.0, 1.0], vec![0.5, 0.7]);
        let new = computed(vec![0.0, 1.0], vec![0.5, 0.9]);
        assert!(matches!(
            compare(Some(&old), &new),
            Agreement::Changed(why) if why.contains("RMSF differs")
        ));
    }

    #[test]
    fn changed_when_rmsd_differs_even_if_rmsf_agrees() {
        let old = stored(vec![0.0, 1.0], vec![0.5]);
        let new = computed(vec![0.0, 2.0], vec![0.5]);
        assert!(matches!(
            compare(Some(&old), &new),
            Agreement::Changed(why) if why.starts_with("RMSD differs")
        ));
        let new = computed(vec![0.0], vec![0.5]);
        assert!(matches!(
            compare(Some(&old), &new),
            Agreement::Changed(why) if why.starts_with("RMSD: 2 values stored, 1 now")
        ));
    }

    #[test]
    fn changed_when_counts_fit_no_thinning() {
        // Off by one (MDR00106952: 465 stored, 466 measured)
        let old = stored(vec![0.0], ramp(465));
        let new = computed(vec![0.0], ramp(466));
        assert!(matches!(
            compare(Some(&old), &new),
            Agreement::Changed(why) if why == "RMSF: 465 values stored, 466 now"
        ));
        // The right count for thinning, but other values
        let mut other = thinned(&ramp(2772));
        other[10] += 1.0;
        let old = stored(vec![0.0], other);
        let new = computed(vec![0.0], ramp(2772));
        assert!(matches!(
            compare(Some(&old), &new),
            Agreement::Changed(why) if why.starts_with("RMSF thinned by 2 differs")
        ));
    }

    #[test]
    fn writes_unless_changed() {
        assert!(should_write(&Agreement::New, false));
        assert!(should_write(&Agreement::Same, false));
        assert!(should_write(&Agreement::Unthinned { stride: 2 }, false));
        assert!(!should_write(&Agreement::Changed("x".into()), false));
        assert!(should_write(&Agreement::Changed("x".into()), true));
    }

    #[test]
    fn new_row_keeps_residues_that_fit() {
        let mut vals = computed(vec![0.0, 1.0], vec![0.5, 0.7]);
        vals.rmsf_residues = Some(RmsfResidues {
            chains: vec!["A".into(), "B".into()],
            numbers: vec![10, 1],
            insertion_codes: vec!["".into(), "".into()],
            names: vec!["ALA".into(), "LYS".into()],
        });
        let row = new_row(7, &vals);
        assert_eq!(row.simulation_id, 7);
        assert_eq!(row.rmsd_values, vec![0.0, 1.0]);
        assert_eq!(row.rmsf_values, vec![0.5, 0.7]);
        assert_eq!(
            row.chain_labels,
            Some(vec!["A".to_string(), "B".to_string()])
        );
        assert_eq!(row.residue_numbers, Some(vec![10, 1]));
        assert_eq!(
            row.residue_names,
            Some(vec!["ALA".to_string(), "LYS".to_string()])
        );
    }

    #[test]
    fn new_row_drops_residues_that_do_not_fit() {
        let mut vals = computed(vec![0.0], vec![0.5, 0.7]);
        vals.rmsf_residues = Some(RmsfResidues {
            chains: vec!["A".into()],
            numbers: vec![10],
            insertion_codes: vec!["".into()],
            names: vec!["ALA".into()],
        });
        let row = new_row(7, &vals);
        assert_eq!(row.rmsf_values, vec![0.5, 0.7]);
        assert!(row.chain_labels.is_none() && row.residue_numbers.is_none());
        assert!(row.insertion_codes.is_none() && row.residue_names.is_none());
    }

    #[test]
    fn ids_one_per_line() {
        let text = "# thinned first\n106496\nMDR00015425\n\n  1320  # one chain\n";
        assert_eq!(parse_ids(text).unwrap(), vec![106496, 15425, 1320]);
        assert!(parse_ids("").unwrap().is_empty());
        let err = parse_ids("1\nMDRx\n").unwrap_err().to_string();
        assert!(err.starts_with("line 2:"), "{err}");
    }

    #[test]
    fn irods_paths_under_release() {
        assert_eq!(
            irods_path(&Server::Production, "MDR00106496/processed/minimal.xtc"),
            PathBuf::from(
                "/iplant/home/shared/mdrepo/prod/release/MDR00106496/processed/minimal.xtc"
            )
        );
        assert_eq!(
            irods_path(&Server::Staging, "/MDR00000001/processed/minimal.pdb"),
            PathBuf::from(
                "/iplant/home/shared/mdrepo/staging/release/MDR00000001/processed/minimal.pdb"
            )
        );
    }
}
