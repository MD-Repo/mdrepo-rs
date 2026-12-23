use crate::{
    import::{self, ImportOpts},
    mmcif_writer, output_checks, psf_elements, psf_writer, reference, sequence,
    structure_check,
    ticket::dsn_for,
    types::{
        CheckedLigand, DoiAuthor, DoiPaper, Duration, Export, ExportSimulation,
        ImportChain, ImportJsonArgs, ImportResult, InferredLigand,
        InferredLigandStructure, InferredPeptide, MdFile, PdbEntry, PdbResponse,
        ProcessArgs, ProcessResult, ProcessTrajectoryArgs, ProcessedTarball,
        ProcessedTrajectory, ProcessedTrajectoryType, PushOutcome, ResolvedLigand,
        RmsdRmsf, RunImportArgs, Server, UniprotDb, UniprotEntry, UniprotResponse,
    },
    validate,
};
use anyhow::{Result, anyhow, bail};
use dotenvy::dotenv;
use libmdrepo::{
    common::{file_exists, get_md5, read_file},
    constants,
    metadata::{self, Meta, MetaCheckOptions},
};
use log::{debug, info, warn};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use sha1::{Digest, Sha1};
use sha2::Sha256;
use std::{
    collections::{HashMap, HashSet},
    env,
    fs::{self, File},
    io::{Read, Write},
    os::unix::process::CommandExt,
    path::{self, Path, PathBuf},
    process::{Child, Command, Output, Stdio},
    thread,
    time::{self, Instant},
};
use strum::IntoEnumIterator;
use which::which;

// ── BLAST parameters ──────────────────────────────────────────────────────────
const BLAST_EVALUE: &str = "1e-5";
const BLAST_MAX_TARGET_SEQS_SWISSPROT: &str = "20";
const BLAST_MAX_TARGET_SEQS_TREMBL: &str = "100";

// ── Unit conversions ──────────────────────────────────────────────────────────
const FS_PER_PS: f64 = 1000.0;
const PS_PER_NS: f64 = 1000.0;
const XTC_INFLATION_FACTOR: f64 = 1000.0;

// ── Conversion time limit (MDR-71) ────────────────────────────────────────────
/// Per trajectory, not per ticket: healthy tickets run 2h12m on average and up
/// to 7h26m, but one conversion of MDR00004397's 16 GB XTC took ~4 min
/// (full + minimal), so even a 40 GB trajectory should need well under an
/// hour. Ticket 2371's damaged frame spun cpptraj for 2h52m.
const CONVERT_TIMEOUT_SECS: u64 = 2 * 60 * 60;
const CONVERT_TIMEOUT_ENV: &str = "MDR_CONVERT_TIMEOUT_SECS";

// ── Helper-script time limit ──────────────────────────────────────────────────
/// For the per-trajectory Python helpers (thumbnail, RMSD/RMSF), which take
/// seconds. Without a limit, PLAS-20K 5nd5's rep_3 thumbnail hung on a busy
/// host (2026-10-27) and held its worker until the caller's 4 h timeout; the
/// same command on the same files then finished in 8 s.
const HELPER_TIMEOUT_SECS: u64 = 5 * 60;
const HELPER_TIMEOUT_ENV: &str = "MDR_HELPER_TIMEOUT_SECS";

// --------------------------------------------------
pub fn process(args: &ProcessArgs) -> Result<ProcessResult> {
    debug!("{args:?}");
    dotenv().ok();

    let start_time = Instant::now();
    let input_dir = path::absolute(&args.input_dir)?;

    // Resolve these early so canonicalization can run before validation
    let script_dir = args.script_dir.clone().unwrap_or(PathBuf::from(
        env::var("SCRIPT_DIR").map_err(|e| anyhow!("SCRIPT_DIR: {e}"))?,
    ));
    let uv = which("uv").map_err(|e| anyhow!("Failed to find uv ({e})"))?;
    let meta_path = input_dir.join("mdrepo-metadata.toml");

    if !meta_path.is_file() {
        bail!(r#"Missing TOML metadata "{}""#, meta_path.display());
    }

    // Read the metadata and canonicalize its ligand SMILES in memory: OpenBabel
    // normalises non-standard notation (e.g. [N+H3]) to the form the validator
    // accepts ([NH3+]) without the submitter's TOML ever being rewritten. This
    // `meta` is reused for validation and everything downstream, so the
    // validator and the database see identical canonical forms from one read.
    let meta = validate::load_canonical_meta(&meta_path, &script_dir, &uv)?;

    // Validate
    let meta_check_opts = Some(MetaCheckOptions {
        allow_no_pdb_uniprot: args.no_id,
        agent_imported: args.agent_imported,
    });

    // Check input files
    match validate::validate_meta(&input_dir, &meta, meta_check_opts) {
        Err(e) => bail!("{e}"),
        Ok(errors) => {
            if !errors.is_empty() {
                bail!("Errors:\n{}", errors.join("\n"))
            }
        }
    }

    let processed_dir = args
        .out_dir
        .clone()
        .map_or(input_dir.join("processed"), PathBuf::from);
    let work_dir = args.work_dir.clone().unwrap_or(PathBuf::from(
        env::var("MDREPO_WORK_DIR").map_err(|e| anyhow!("MDREPO_WORK_DIR: {e}"))?,
    ));
    let blast_dir = work_dir.join("blast");

    debug!(r#"Processed files will go to "{processed_dir:?}""#);
    if args.force && processed_dir.is_dir() {
        debug!("Removing processed directory");
        fs::remove_dir_all(&processed_dir)?;
    }

    let mut trajectory_file_names = meta.trajectory_file_names.clone();
    trajectory_file_names.sort();

    // Resolve the conversion script's interpreter and cpptraj once
    // (serially), so a host that lacks either fails before any work, and
    // per-trajectory work invokes the interpreter directly.
    let cpptraj = find_cpptraj(env::var_os(CPPTRAJ_ENV))?;
    let convert_python = find_convert_python(&uv, &script_dir)?;

    let trajectory_start = Instant::now();
    let mut processed_trajectories = trajectory_file_names
        .into_par_iter()
        .enumerate()
        .map(|(trajectory_num, trajectory_file_name)| {
            process_trajectory(ProcessTrajectoryArgs {
                trajectory_num,
                trajectory_file_name: &trajectory_file_name,
                structure_file_name: &meta.structure_file_name,
                topology_file_name: &meta.topology_file_name,
                input_dir: &input_dir,
                processed_dir: &processed_dir,
                script_dir: &script_dir,
                uv: &uv,
                convert_python: &convert_python,
                cpptraj: &cpptraj,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let trajectory_processing_elapsed = trajectory_start.elapsed();

    // Sort by size/trajectory name
    processed_trajectories.sort_by(|a, b| {
        a.full_xtc_size
            .cmp(&b.full_xtc_size)
            .then_with(|| a.trajectory_file_stem.cmp(&b.trajectory_file_stem))
    });

    let replicates: Vec<_> = processed_trajectories
        .iter()
        .map(|val| val.trajectory_file_name.to_string())
        .collect();

    // The processed trajectories are returned sorted by full xtc size and filename
    let example_trajectory = processed_trajectories
        .last()
        .ok_or_else(|| anyhow!("Unable to get last of processed trajectories"))?;

    let trajectory_tarballs =
        make_trajectory_tarballs(&processed_dir, &processed_trajectories)?;

    let import_json = &processed_dir.join("import.json");
    // Every replicate shares the topology, so its warnings come once each.
    let mut warnings: Vec<String> = vec![];
    for warning in processed_trajectories.iter().flat_map(|t| &t.warnings) {
        if !warnings.contains(warning) {
            warnings.push(warning.clone());
        }
    }
    // mdrepo-rs#141: only the example replicate's pdbs are published
    if let Some(why) = &example_trajectory.pdbs_unpublished {
        warnings.push(why.clone());
    }

    let (simulation, import_warnings, blast_elapsed) =
        make_import_json(ImportJsonArgs {
            meta,
            import_json,
            processed_dir: &processed_dir,
            meta_path: &meta_path,
            input_dir: &input_dir,
            script_dir: &script_dir,
            blast_dir: &blast_dir,
            uv: &uv,
            example_trajectory,
            all_trajectories: &processed_trajectories,
            trajectory_tarballs: &trajectory_tarballs,
            reprocess_simulation_id: args.reprocess_simulation_id,
            replicates: &replicates,
            replace_original_files: args.replace_original_files,
            blast_num_threads: args.blast_num_threads,
            agent_imported: args.agent_imported,
        })?;
    warnings.extend(import_warnings);

    // Before anything is written to the database or IRODS: a failure here
    // leaves nothing behind. Dry runs check too.
    if args.skip_output_checks {
        warnings.push("Output checks skipped (--skip-output-checks)".to_string());
    } else {
        for w in check_replicate_outputs(&input_dir, &processed_trajectories)? {
            if !warnings.contains(&w) {
                warnings.push(w);
            }
        }
    }

    let mut simulation_id: Option<u32> = None;
    let mut push_elapsed = None;
    if !args.dry_run {
        let (imported_id, import_warnings) = run_import(RunImportArgs {
            simulation: &simulation,
            server: &args.server,
            reprocess_simulation_id: args.reprocess_simulation_id,
            replace_original_files: args.replace_original_files,
            ticket_id: args.ticket_id,
        })?;
        simulation_id = Some(imported_id);
        warnings.extend(import_warnings);

        // The standard mmCIF pair names the accession, which the import
        // just made: written now, recorded, and pushed with the rest
        warnings.extend(add_import_mmcifs(
            &args.server,
            imported_id,
            example_trajectory,
            &processed_dir,
            import_json,
            &script_dir,
            &uv,
        )?);

        // The mmCIF pair exists only now. A failure here leaves the
        // simulation a placeholder with nothing pushed, as an incomplete
        // push does.
        if !args.skip_output_checks {
            let dir = Path::new(&example_trajectory.directory_name);
            let label = dir
                .file_name()
                .map_or(String::new(), |n| n.to_string_lossy().to_string());
            for w in require_outputs_pass(vec![check_folder(dir, None, &label)?])? {
                if !warnings.contains(&w) {
                    warnings.push(w);
                }
            }
        }

        let import_result = ImportResult {
            filename: import_json.to_string_lossy().to_string(),
            simulation_id: imported_id,
        };
        debug!("{import_result:?}");

        let push_start = Instant::now();
        let push_outcome = run_push(
            &uv,
            &script_dir,
            import_result,
            &input_dir,
            &args.server.to_string(),
            args.reprocess_simulation_id,
            &processed_dir,
            args.transfer_threads,
        )?;
        push_elapsed = Some(push_start.elapsed());
        debug!("{push_outcome:?}");

        // The push script no longer touches the DB. Flip is_placeholder here
        // from the verified outcome: complete clears it, incomplete leaves it
        // set. This runs on both paths so the row always reflects what is
        // actually on the remotes, and it is idempotent across reprocesses
        // (import re-sets is_placeholder=true at the start of every run).
        set_placeholder(&args.server, imported_id, !push_outcome.complete)?;

        if !push_outcome.complete {
            let unverified: Vec<String> = push_outcome
                .files
                .iter()
                .filter(|f| !f.verified)
                .map(|f| {
                    let why = if f.present { "md5 mismatch" } else { "missing" };
                    format!("{} [{}] {why}", f.dest, f.location)
                })
                .collect();

            let mut msg = format!(
                "Push incomplete for simulation {imported_id}: \
                 {} of {} file(s) unverified",
                unverified.len(),
                push_outcome.files.len(),
            );
            if !unverified.is_empty() {
                msg.push_str(&format!("\n{}", unverified.join("\n")));
            }
            if !push_outcome.errors.is_empty() {
                msg.push_str(&format!(
                    "\nUpload errors:\n{}",
                    push_outcome.errors.join("\n")
                ));
            }
            bail!(msg);
        }
    }

    debug!("Finished processing in {:?}", start_time.elapsed());

    Ok(ProcessResult {
        simulation_id,
        warnings,
        trajectory_processing_elapsed,
        blast_elapsed,
        push_elapsed,
    })
}

// --------------------------------------------------
/// InChIKey -> residue name for the ligands mol_id.py finds in `pdb`, by
/// its structure step only (`smiles-from-structure`: no name lookups, no
/// network). For the backfill's mmCIF; an import has them from
/// `get_inferred_ligands`.
pub fn ligand_resnames(
    pdb: &Path,
    script_dir: &Path,
    uv: &Path,
) -> Result<LigandResidues> {
    let mol_id = script_dir.join("mol_id.py");
    let out = Command::new(uv)
        .current_dir(script_dir)
        .args(["run", "-q"])
        .arg(&mol_id)
        .arg("smiles-from-structure")
        .arg(pdb)
        .arg("-v")
        .args(LigandTopology::args(
            LigandTopology::beside(pdb, &mol_id).as_ref(),
        ))
        .output()?;
    if !out.status.success() {
        bail!(
            "mol_id.py smiles-from-structure failed: {}",
            String::from_utf8_lossy(&out.stderr).trim()
        );
    }
    warn_topology_not_used(&String::from_utf8_lossy(&out.stderr));
    let found: Vec<InferredLigandStructure> = serde_json::from_slice(&out.stdout)?;
    Ok(LigandResidues::from_found(&found))
}

// --------------------------------------------------
/// The topology's word on a structure's atoms, for `mol_id.py`: the bonds of
/// the standard .psf and the hydrogens the structure lacks. Without them a
/// ligand's bonds come from one frame's distances, and where the structure
/// holds heavy atoms only (MISATO) its bond orders are a guess.
#[derive(Debug, Clone, PartialEq)]
pub struct LigandTopology {
    /// `--psf`
    pub psf: PathBuf,
    /// `--hydrogens`
    pub hydrogens: Option<PathBuf>,
}

impl LigandTopology {
    /// The one `standard_psfs` wrote beside `structure`: full.psf for
    /// full.pdb or full.mmcif, minimal.psf for the minimal ones. None when
    /// there is none, when its bonds are themselves guessed from distances
    /// (bonds.json), or when `mol_id` is from before `--psf`.
    pub fn beside(structure: &Path, mol_id: &Path) -> Option<Self> {
        let psf = structure.with_extension("psf");
        let summary: serde_json::Value = serde_json::from_str(
            &fs::read_to_string(structure.with_file_name("bonds.json")).ok()?,
        )
        .ok()?;
        let stated = summary["source"].as_str().is_some_and(|s| s != "guessed");
        if !psf.is_file() || !stated || !script_takes(mol_id, "--psf") {
            return None;
        }
        let hydrogens = structure.with_extension("hydrogens.tsv");
        Some(Self {
            psf,
            hydrogens: hydrogens.is_file().then_some(hydrogens),
        })
    }

    /// `mol_id.py`'s arguments for `topology`; none for None
    fn args(topology: Option<&Self>) -> Vec<String> {
        let Some(t) = topology else { return vec![] };
        let mut args = vec!["--psf".to_string(), t.psf.to_string_lossy().to_string()];
        if let Some(h) = &t.hydrogens {
            args.extend(["--hydrogens".to_string(), h.to_string_lossy().to_string()]);
        }
        args
    }

    fn sha256(&self) -> Result<String> {
        let mut hash = sha256_of_file(&self.psf)?;
        if let Some(h) = &self.hydrogens {
            hash = format!("{hash}+{}", sha256_of_file(h)?);
        }
        Ok(hash)
    }
}

/// Whether the Python `script` knows the option `flag`: the scripts are
/// deployed apart from this program, and argparse refuses one it does not
fn script_takes(script: &Path, flag: &str) -> bool {
    fs::read_to_string(script).is_ok_and(|text| text.contains(&format!("\"{flag}\"")))
}

/// Log what `mol_id.py` says when it sets the topology aside: a .psf of
/// other atoms than the structure's
fn warn_topology_not_used(stderr: &str) {
    for line in stderr.lines().filter(|l| l.contains("topology not used")) {
        warn!("{line}");
    }
}

// --------------------------------------------------
/// The ligand residues `mol_id.py` found in a structure, by InChIKey: each
/// one's residue name, and its SMILES as perceived from the coordinates. The
/// SMILES is what a ligand whose InChIKey matches none of them is compared
/// with by connectivity (`place_ligands`); `smiles_of` is absent from an
/// `mmcif-input.json` written before it, and then only the keys can place.
/// `skeleton_of` is there when a topology gave the bonds: the heavy atoms and
/// what is bonded to what, right even where the bond orders are not.
#[derive(Debug, Default, Clone, Deserialize, Serialize, PartialEq)]
pub struct LigandResidues {
    pub resname_of: HashMap<String, String>,
    #[serde(default)]
    pub smiles_of: HashMap<String, String>,
    #[serde(default, skip_serializing_if = "HashMap::is_empty")]
    pub skeleton_of: HashMap<String, String>,
}

impl LigandResidues {
    pub fn from_found<'a>(
        found: impl IntoIterator<Item = &'a InferredLigandStructure>,
    ) -> Self {
        let mut out = Self::default();
        for l in found {
            out.resname_of.insert(l.inchikey.clone(), l.resname.clone());
            out.smiles_of.insert(l.inchikey.clone(), l.smiles.clone());
            if let Some(skeleton) = &l.skeleton_smiles {
                out.skeleton_of.insert(l.inchikey.clone(), skeleton.clone());
            }
        }
        out
    }
}

// --------------------------------------------------
/// `mmcif-input.json` beside import.json: what the mmCIF needs from the
/// import that the database does not hold: the title, and the residue name
/// mol_id.py found for each ligand, by InChIKey. The UniProt references and
/// the ligands themselves are read from the database after the import
/// (`mmcif_input_from_db`): a polymer seen before is not looked up again,
/// so only the database has every chain's references.
#[derive(Debug, Default, Deserialize, Serialize)]
pub struct MmcifImportInput {
    pub title: String,
    #[serde(flatten)]
    pub residues: LigandResidues,
}

fn save_mmcif_input(
    processed_dir: &Path,
    title: &str,
    residues: &LigandResidues,
) -> Result<()> {
    let input = MmcifImportInput {
        title: title.to_string(),
        residues: residues.clone(),
    };
    fs::write(
        processed_dir.join(MMCIF_INPUT),
        serde_json::to_string_pretty(&input)?,
    )?;
    Ok(())
}

// --------------------------------------------------
/// The mmCIF's input for simulation `sim_id` from the database: UniProt
/// ranges per structure chain (md_chain -> md_polymer_uniprot ->
/// md_uniprot, in chain order, as the splitter numbers the chains), and
/// its ligands, placed on the residues `residues` describes (`place_ligands`).
/// For an import, after it; for the backfill (`standardize`), as stored.
/// Returns the input, the ligands left unplaced, those placed by
/// connectivity (name, residue), and every placed ligand's (md_ligand.id,
/// residue name), for its copy count.
pub fn mmcif_input_from_db(
    conn: &mut diesel::PgConnection,
    sim_id: i64,
    title: &str,
    residues: &LigandResidues,
    same_bonds: &mut dyn FnMut(&str, &str) -> Result<bool>,
) -> Result<(
    mmcif_writer::MmcifInput,
    Vec<String>,
    PlacedByConnectivity,
    PlacedIds,
)> {
    let mut references = vec![];
    for chain in mdr_db::ops::list_chains_for_simulation(conn, sim_id)?
        .into_iter()
        .filter(|c| c.source == "structure")
    {
        let mut refs = vec![];
        for pu in mdr_db::ops::list_polymer_uniprots(conn, chain.polymer_id)? {
            let uniprot = mdr_db::ops::get_uniprot(conn, pu.uniprot_id)?;
            refs.push(mmcif_writer::UniprotRef {
                accession: uniprot.uniprot_id,
                query_start: pu.query_start,
                query_end: pu.query_end,
                reference_start: pu.reference_start,
                reference_end: pu.reference_end,
            });
        }
        references.push(refs);
    }
    let (_, stored) =
        mdr_db::ops::list_ligands(conn, None, Some(sim_id), true, None, None)?;
    let stored = stored
        .into_iter()
        .map(|l| StoredLigand {
            id: l.id,
            name: l.name,
            smiles: l.smiles,
            inchikey: l.inchikey,
        })
        .collect();
    let placed = place_ligands(stored, residues, same_bonds);
    Ok((
        mmcif_writer::MmcifInput {
            entry_id: format!("MDR{sim_id:08}"),
            title: title.to_string(),
            references,
            ligands: placed.ligands,
        },
        placed.unplaced,
        placed.by_connectivity,
        placed.placed_ids,
    ))
}

// --------------------------------------------------
/// (ligand name, residue name) for each ligand `place_ligands` placed by
/// connectivity
pub type PlacedByConnectivity = Vec<(String, String)>;

/// (md_ligand.id, residue name) of each ligand `place_ligands` placed
pub type PlacedIds = Vec<(i64, String)>;

/// A stored ligand, as `place_ligands` needs it
#[derive(Debug, Clone, PartialEq)]
pub struct StoredLigand {
    /// md_ligand.id, so a count can be written back to the row
    pub id: i64,
    pub name: String,
    pub smiles: Option<String>,
    pub inchikey: Option<String>,
}

/// What `place_ligands` decided
#[derive(Debug, Default, PartialEq)]
pub struct Placement {
    pub ligands: Vec<mmcif_writer::LigandInfo>,
    /// Small molecules left without a residue, by name, for the warning
    pub unplaced: Vec<String>,
    pub by_connectivity: PlacedByConnectivity,
    pub placed_ids: PlacedIds,
}

// --------------------------------------------------
/// Put each stored ligand on a residue name, never by guess, since a wrong
/// SMILES in the file is worse than none:
///
/// 1. by its InChIKey;
/// 2. else by the key's first block;
/// 3. else by InChI connectivity (`same_bonds`, the /c layer: the same
///    heavy atoms joined by the same bonds), against the SMILES of each
///    residue found, when exactly one residue name matches. Hydrogens and
///    charge are ignored there, and the first block of an InChIKey includes
///    the hydrogen count: NADP and ATP stored neutral but simulated
///    protonated (14 of the 52 unplaced on staging, 2026-11-05) differ in it.
///    Travis's rule for "the same ligand" (10-02, `same_connectivity`;
///    applied here by Ken's decision of 2026-11-05). A residue's SMILES
///    can be misread and its bonds still known, from the topology, so its
///    skeleton (`LigandResidues::skeleton_of`) is compared where the SMILES
///    does not match: the same rule on better evidence.
///
/// The ligand keeps its own stored SMILES and InChIKey; placing decides
/// only which residue it is. A ligand with no InChIKey is not compared (its
/// SMILES could not be read: a data fix, not a placement); one with neither
/// key nor SMILES is not a small molecule and is skipped. A comparison that
/// fails counts as no match.
pub fn place_ligands(
    stored: Vec<StoredLigand>,
    residues: &LigandResidues,
    same_bonds: &mut dyn FnMut(&str, &str) -> Result<bool>,
) -> Placement {
    let by_block: HashMap<&str, &String> = residues
        .resname_of
        .iter()
        .map(|(k, r)| (k.split('-').next().unwrap_or(k.as_str()), r))
        .collect();
    // Sorted, so the same input always compares in the same order
    let mut found_smiles: Vec<(&String, &String)> = residues.smiles_of.iter().collect();
    found_smiles.sort();

    let mut out = Placement::default();
    for l in stored {
        let Some(key) = l.inchikey.clone() else {
            if l.smiles.is_some() {
                out.unplaced.push(l.name);
            }
            continue;
        };
        let mut resname = residues
            .resname_of
            .get(&key)
            .or_else(|| by_block.get(key.split('-').next().unwrap_or("")).copied())
            .cloned();

        if resname.is_none()
            && let Some(smiles) = &l.smiles
        {
            let mut names = std::collections::BTreeSet::new();
            for (found_key, found_smiles) in &found_smiles {
                let same = match (
                    same_bonds(smiles, found_smiles),
                    residues.skeleton_of.get(*found_key),
                ) {
                    (Ok(true), _) => Ok(true),
                    (_, Some(skeleton)) => same_bonds(smiles, skeleton),
                    (other, None) => other,
                };
                match same {
                    Ok(true) => {
                        if let Some(name) = residues.resname_of.get(*found_key) {
                            names.insert(name.clone());
                        }
                    }
                    Ok(false) => {}
                    Err(e) => warn!(
                        "mmCIF: comparing ligand {:?} with residue {found_key}: {e}",
                        l.name
                    ),
                }
            }
            if names.len() == 1 {
                let name = names.into_iter().next().unwrap_or_default();
                out.by_connectivity.push((l.name.clone(), name.clone()));
                resname = Some(name);
            } else if names.len() > 1 {
                debug!(
                    "mmCIF: ligand {:?} has the connectivity of residues {names:?}; \
                     not placed",
                    l.name
                );
            }
        }

        match resname {
            Some(resname) => {
                out.placed_ids.push((l.id, resname.clone()));
                out.ligands.push(mmcif_writer::LigandInfo {
                    resname,
                    name: l.name,
                    smiles: l.smiles,
                    inchikey: l.inchikey,
                })
            }
            None => out.unplaced.push(l.name),
        }
    }
    out
}

// --------------------------------------------------
/// Each placed ligand's copy count: the residues of the name it was placed
/// on, in the full structure. None when the structure holds none of them,
/// which placement should make impossible, so the row stays "not counted"
/// rather than getting a guess.
pub fn ligand_copies(
    placed_ids: &[(i64, String)],
    counts: &mmcif_writer::MmcifCounts,
) -> Vec<(i64, Option<i32>)> {
    placed_ids
        .iter()
        .map(|(id, resname)| {
            let copies = counts
                .residues_by_comp
                .get(resname)
                .and_then(|&n| i32::try_from(n).ok())
                .filter(|&n| n >= 1);
            (*id, copies)
        })
        .collect()
}

// --------------------------------------------------
const MMCIF_INPUT: &str = "mmcif-input.json";

// --------------------------------------------------
/// After the import: write full.mmcif and minimal.mmcif (MDR-110) beside
/// the example trajectory's pdbs, named by the new accession; record them
/// in md_processed_file ("Processed/Minimal mmCIF structure", md-repo-app
/// 0300); and add them to import.json so the push uploads and verifies
/// them with the rest. A failure to write them is a warning, as for the
/// psf; a failure to record them is an error, as for any import write.
fn add_import_mmcifs(
    server: &Server,
    sim_id: u32,
    example: &ProcessedTrajectory,
    processed_dir: &Path,
    import_json: &Path,
    script_dir: &Path,
    uv: &Path,
) -> Result<Vec<String>> {
    let saved: MmcifImportInput =
        match fs::read_to_string(processed_dir.join(MMCIF_INPUT)) {
            Ok(text) => serde_json::from_str(&text)?,
            Err(e) => return Ok(vec![format!("No mmCIF written: {MMCIF_INPUT}: {e}")]),
        };
    let env_key = dsn_for(server);
    let url = env::var(env_key).map_err(|e| anyhow!("{env_key}: {e}"))?;
    let mut conn =
        mdr_db::connect(&url).map_err(|e| anyhow!("Failed to connect: {e}"))?;
    let (input, unplaced, by_connectivity, placed_ids) = mmcif_input_from_db(
        &mut conn,
        i64::from(sim_id),
        &saved.title,
        &saved.residues,
        &mut |a, b| same_connectivity(a, b, script_dir, uv),
    )?;
    for name in &unplaced {
        debug!("mmCIF: ligand {name:?} not placed on a residue");
    }
    for (name, resname) in &by_connectivity {
        debug!("mmCIF: ligand {name:?} placed on {resname} by connectivity");
    }

    let dir = Path::new(&example.directory_name);
    let bonds = dir.join("bonds.tsv");
    let (full, min) = (dir.join("full.mmcif"), dir.join("minimal.mmcif"));
    // mdrepo-rs#141: the atoms from the topology's tables and the
    // trajectories when they are there and agree with the pdbs
    let written =
        mmcif_writer::MmcifAtoms::for_dir(dir, &example.full_pdb, &example.min_pdb)
            .and_then(|(atoms, why)| {
                match &why {
                    Some(why) => warn!("mmCIF from the pdbs: {why}"),
                    None => debug!("mmCIF from {:?}", atoms.source),
                }
                mmcif_writer::write_mmcif_pair(
                    &atoms,
                    bonds.is_file().then_some(bonds.as_path()),
                    &full,
                    &min,
                    &input,
                )
            });
    let full_counts = match written {
        Ok((full_counts, _)) => full_counts,
        Err(e) => {
            warn!("No mmCIF: {e}");
            return Ok(vec![format!("The standard mmCIF was not written: {e}")]);
        }
    };

    // Each placed ligand's copies, from the residues it was placed on
    // (mdrepo-rs#105). A ligand not placed stays null: not counted.
    for (ligand_id, copies) in ligand_copies(&placed_ids, &full_counts) {
        mdr_db::ops::set_ligand_num_copies(&mut conn, ligand_id, copies)?;
    }

    // mdrepo-rs#141: the thumbnail again, from the mmCIF the site shows.
    // Recorded again below (its md5 and size change) only when redrawn;
    // else the one from minimal.pdb stands, and only the log says so.
    let mut outputs = vec![
        ("Processed mmCIF structure", &full),
        ("Minimal mmCIF structure", &min),
    ];
    match thumbnail_from_mmcif(
        &example.thumbnail_png,
        &example.sampled_xtc,
        &min,
        script_dir,
        uv,
    ) {
        Ok(()) => {
            debug!("Thumbnail drawn again from {}", min.display());
            outputs.push(("Preview image", &example.thumbnail_png));
        }
        Err(e) => warn!("The thumbnail stays the one from minimal.pdb: {e}"),
    }

    let mut files = vec![];
    for (file_type, path) in outputs {
        let name = path
            .file_name()
            .ok_or_else(|| anyhow!("No filename for '{}'", path.display()))?
            .to_string_lossy()
            .to_string();
        let link = processed_dir.join(&name);
        if link.exists() || link.is_symlink() {
            fs::remove_file(&link)?;
        }
        std::os::unix::fs::symlink(path, &link)?;
        files.push(MdFile {
            name,
            file_type: file_type.to_string(),
            size: path.metadata()?.len(),
            md5_sum: get_md5(path)?,
            description: None,
            is_primary: None,
        });
    }

    // import.json first (the push's list), so a failure here leaves no rows
    // for files that will not be pushed
    let mut json: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(import_json)?)?;
    let list = json["simulation"]["processed_files"]
        .as_array_mut()
        .ok_or_else(|| {
            anyhow!("{}: no simulation.processed_files", import_json.display())
        })?;
    list.retain(|f| {
        !files
            .iter()
            .any(|n| f["name"].as_str() == Some(n.name.as_str()))
    });
    for f in &files {
        list.push(serde_json::to_value(f)?);
    }
    fs::write(import_json, serde_json::to_string_pretty(&json)?)?;

    import::add_processed_files(&mut conn, i64::from(sim_id), &files)?;
    Ok(vec![])
}

// --------------------------------------------------
/// Import the simulation into the database, returning its ID and the
/// warnings for polymers whose stored reference this simulation disagrees
/// with. Unlike the ticket feedback path, a DB failure here is fatal — the
/// import *is* the work.
fn run_import(args: RunImportArgs) -> Result<(u32, Vec<String>)> {
    let env_key = dsn_for(args.server);
    let url = env::var(env_key).map_err(|e| anyhow!("{env_key}: {e}"))?;
    let mut conn =
        mdr_db::connect(&url).map_err(|e| anyhow!("Failed to connect: {e}"))?;

    let warnings = import::reference_disagreements(&mut conn, args.simulation)?;

    let sim_id = import::import_simulation(
        &mut conn,
        args.simulation,
        &ImportOpts {
            reprocess_simulation_id: args.reprocess_simulation_id,
            replace_original_files: args.replace_original_files,
            ticket_id: args.ticket_id,
        },
    )?;

    let sim_id =
        u32::try_from(sim_id).map_err(|e| anyhow!("Simulation ID {sim_id}: {e}"))?;
    Ok((sim_id, warnings))
}

// --------------------------------------------------
fn run_push(
    uv: &Path,
    script_dir: &Path,
    import_result: ImportResult,
    input_dir: &Path,
    server: &str,
    reprocess_simulation_id: Option<u64>,
    processed_dir: &Path,
    transfer_threads: usize,
) -> Result<PushOutcome> {
    let push_script = script_dir.join("push_sim_files.py");
    let out_file = processed_dir.join("pushed.json");
    debug!(
        r#"Push files for "{}" -> simulation "{}""#,
        import_result.filename, import_result.simulation_id
    );

    let mut args = vec![
        "run".to_string(),
        push_script.to_string_lossy().to_string(),
        "--file".to_string(),
        import_result.filename,
        "--simulation-id".to_string(),
        import_result.simulation_id.to_string(),
        "--server".to_string(),
        server.to_string(),
        "--data-dir".to_string(),
        input_dir.to_string_lossy().to_string(),
        "--out-file".to_string(),
        out_file.to_string_lossy().to_string(),
        "--transfer-threads".to_string(),
        transfer_threads.to_string(),
    ];

    if reprocess_simulation_id.is_some() {
        args.push("--remove-processed-dir".to_string());
    }

    let mut cmd = Command::new(uv);
    cmd.current_dir(script_dir).args(&args);
    debug!("Running {cmd:?}");

    let output = cmd.output()?;
    if !output.status.success() {
        bail!(
            "Command failed ({}): {cmd:?}\n{}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
    }

    if !file_exists(&out_file) {
        let stdout = str::from_utf8(&output.stdout)?;
        bail!(r#"Failed to create "{}" ({stdout})"#, out_file.display());
    }

    serde_json::from_str(&read_file(&out_file)?)
        .map_err(|e| anyhow!(r#"Failed to parse "{}": {e}"#, out_file.display()))
}

// --------------------------------------------------
/// Set `is_placeholder` for a simulation from the verified push outcome. Opens
/// its own connection (mirroring `run_import`) and touches only this one column.
fn set_placeholder(server: &Server, sim_id: u32, is_placeholder: bool) -> Result<()> {
    let env_key = dsn_for(server);
    let url = env::var(env_key).map_err(|e| anyhow!("{env_key}: {e}"))?;
    let mut conn =
        mdr_db::connect(&url).map_err(|e| anyhow!("Failed to connect: {e}"))?;

    mdr_db::ops::update_simulation(
        &mut conn,
        i64::from(sim_id),
        mdr_db::models::SimulationUpdate {
            is_placeholder: Some(is_placeholder),
            ..Default::default()
        },
    )
    .map_err(|e| anyhow!("Failed to set is_placeholder for {sim_id}: {e}"))?;

    Ok(())
}

// --------------------------------------------------
/// An error unless a converted .pdb and .xtc hold the same number of atoms.
/// Every later step pairs the two by atom order.
fn same_atom_count(pdb: &Path, xtc: &Path) -> Result<()> {
    let name = |p: &Path| p.file_name().unwrap_or_default().display().to_string();
    let in_pdb = crate::output_checks::count_pdb_atoms(pdb)
        .map_err(|e| anyhow!("{}: {e}", name(pdb)))?;
    let in_xtc = crate::output_checks::count_xtc_atoms(xtc)
        .map_err(|e| anyhow!("{}: {e}", name(xtc)))?;
    if in_pdb == 0 || in_pdb != in_xtc {
        bail!(
            "The converted structure and trajectory do not match: {} has \
             {in_pdb} atoms and {} has {in_xtc}",
            name(pdb),
            name(xtc)
        );
    }
    Ok(())
}

// --------------------------------------------------
/// How many of a failed conversion's last stdout lines its error keeps
const STDOUT_TAIL: usize = 40;

// --------------------------------------------------
/// The error for a conversion that exited 0 without writing `missing`:
/// its stderr whole, then the last `STDOUT_TAIL` lines of its stdout
fn missing_outputs_error(
    missing: &[String],
    cmd: &str,
    stdout: &str,
    stderr: &str,
) -> String {
    format!(
        "Command succeeded but failed to create {}: {cmd}\nstderr:\n{}\nstdout:\n{}",
        missing.join(", "),
        stderr.trim_end(),
        last_lines(stdout, STDOUT_TAIL),
    )
}

// --------------------------------------------------
/// Where `set_aside_unfit_pdbs` says why the pdbs were set aside, so that a
/// run finding the outputs already converted knows it too
pub const PDBS_UNPUBLISHED: &str = "pdbs_unpublished.txt";

/// The name a set-aside pdb is kept under (not published, not read)
pub fn unpublished_name(pdb: &Path) -> PathBuf {
    let mut name = pdb.file_name().unwrap_or_default().to_os_string();
    name.push(".unpublished");
    pdb.with_file_name(name)
}

/// Whether both atom tables are in `dir`
pub fn has_atom_tables(dir: &Path) -> bool {
    ["full.atoms.tsv", "minimal.atoms.tsv"]
        .iter()
        .all(|f| dir.join(f).is_file())
}

// --------------------------------------------------
/// mdrepo-rs#141: full.pdb and minimal.pdb are published only when they hold
/// the converted coordinates. gmx prints a value too wide for a PDB field as
/// the wider number, so the columns run together and every later read takes
/// the wrong numbers with no error (cpptraj writes asterisks). When either
/// pdb does not fit (`structure_check::unfit_coordinates`), both are renamed
/// `<name>.unpublished` and the reason is kept in `PDBS_UNPUBLISHED`; every
/// step then takes the atoms from the topology's tables and the
/// trajectories, and the simulation gets no PDB files (Ken, 2026-12-21).
///
/// Returns the reason, for the submitter, or None when the pdbs are kept.
/// Without the tables (a GROMACS upload with no .tpr) the pdbs are the only
/// record of the atoms' names, so an unfit pdb stops processing.
pub fn set_aside_unfit_pdbs(
    dir: &Path,
    full_pdb: &Path,
    min_pdb: &Path,
) -> Result<Option<String>> {
    let marker = dir.join(PDBS_UNPUBLISHED);
    if marker.is_file() && !full_pdb.exists() && !min_pdb.exists() {
        return Ok(Some(fs::read_to_string(&marker)?.trim().to_string()));
    }
    let mut problems = vec![];
    for pdb in [full_pdb, min_pdb] {
        let name = pdb.file_name().unwrap_or_default().to_string_lossy();
        let text =
            fs::read_to_string(pdb).map_err(|e| anyhow!("{}: {e}", pdb.display()))?;
        if let Some(why) = structure_check::unfit_coordinates(&name, &text) {
            problems.push(why);
        }
    }
    if problems.is_empty() {
        if marker.is_file() {
            fs::remove_file(&marker)?;
        }
        return Ok(None);
    }
    if !has_atom_tables(dir) {
        bail!(
            "The converted coordinates do not fit the PDB format (-999.999 to \
             9999.999 A), and with no topology atom tables (a GROMACS upload \
             with no .tpr) the PDBs are the only record of the atoms' names, so \
             this simulation cannot be processed. Uploading a .tpr with it \
             would let it through. {}",
            problems.join(" ")
        );
    }
    let why = format!(
        "full.pdb and minimal.pdb were not published: the coordinates do not \
         fit the PDB format (-999.999 to 9999.999 A). The mmCIF files hold the \
         structure instead. {}",
        problems.join(" ")
    );
    for pdb in [full_pdb, min_pdb] {
        fs::rename(pdb, unpublished_name(pdb))?;
    }
    fs::write(&marker, format!("{why}\n"))?;
    warn!("{why}");
    Ok(Some(why))
}

// --------------------------------------------------
/// mdrepo-rs#141: the working mmCIF pair, written right after conversion
/// from the atoms `MmcifAtoms::for_dir` takes (the tables when they agree
/// with the pdbs or the pdbs are set aside; else the pdbs), with no
/// database input. The steps that need a structure file read it. The import
/// writes the published pair over it, with the entry id and the placed
/// ligands (`add_import_mmcifs`).
pub fn write_work_mmcifs(
    dir: &Path,
    full_pdb: &Path,
    min_pdb: &Path,
) -> Result<(PathBuf, PathBuf)> {
    let (full, min) = (dir.join("full.mmcif"), dir.join("minimal.mmcif"));
    let (atoms, why) = mmcif_writer::MmcifAtoms::for_dir(dir, full_pdb, min_pdb)?;
    match &why {
        Some(why) => debug!("Working mmCIF from the pdbs: {why}"),
        None => debug!("Working mmCIF from {:?}", atoms.source),
    }
    mmcif_writer::write_mmcif_pair(
        &atoms,
        None,
        &full,
        &min,
        &mmcif_writer::MmcifInput::default(),
    )?;
    Ok((full, min))
}

// --------------------------------------------------
/// The last `n` lines of `text`, after a note of how many came before when
/// any did; trailing blank lines are not counted
fn last_lines(text: &str, n: usize) -> String {
    let lines: Vec<&str> = text.trim_end().lines().collect();
    if lines.len() <= n {
        return lines.join("\n");
    }
    let skipped = lines.len() - n;
    format!(
        "[{skipped} earlier line{} not shown]\n{}",
        if skipped == 1 { "" } else { "s" },
        lines[skipped..].join("\n")
    )
}

// --------------------------------------------------
/// `structure` is minimal.mmcif (`format` Some("mmcif"), mdrepo-rs#141) or
/// minimal.pdb (None)
pub fn make_thumbnail(
    thumbnail: &Path,
    sampled_trajectory: &Path,
    structure: &Path,
    format: Option<&str>,
    script_dir: &Path,
    uv: &Path,
) -> Result<()> {
    if file_exists(thumbnail) {
        debug!("Thumbnail exists");
    } else {
        debug!("Creating thumbnail from {}", structure.display());
        render_preview(
            thumbnail,
            sampled_trajectory,
            structure,
            format,
            script_dir,
            uv,
        )?;
    }
    Ok(())
}

// --------------------------------------------------
/// `create_preview.py` on `structure` + `sampled_trajectory` into `out`.
/// `format` (`--format`) names the structure's format outright; None
/// leaves it to the script, which every simulation-processing reads as a
/// PDB before simulation-processing#99 and by its extension after.
fn render_preview(
    out: &Path,
    sampled_trajectory: &Path,
    structure: &Path,
    format: Option<&str>,
    script_dir: &Path,
    uv: &Path,
) -> Result<()> {
    let preview = script_dir.join("create_preview.py");
    let mut cmd = Command::new(uv);
    cmd.current_dir(script_dir).args([
        "run",
        preview.to_string_lossy().as_ref(),
        "--trajectory",
        sampled_trajectory.to_string_lossy().as_ref(),
        "--structure",
        structure.to_string_lossy().as_ref(),
        "--out-file",
        out.to_string_lossy().as_ref(),
    ]);
    if let Some(format) = format {
        cmd.args(["--format", format]);
    }
    run_helper(&mut cmd, "Creating the thumbnail")?;

    if !file_exists(out) {
        bail!(r#"Failed to create "{}""#, out.display());
    }
    Ok(())
}

// --------------------------------------------------
/// The temporary name a thumbnail is redrawn under (`thumbnail_from_mmcif`):
/// beside it, ending in .png, which create_preview.py's screenshot needs
const THUMBNAIL_REDRAW: &str = "thumbnail.mmcif.tmp.png";

// --------------------------------------------------
/// mdrepo-rs#141: draw `thumbnail` again from `min_mmcif`, the structure
/// the site's viewer loads, once the import has written it. Drawn first
/// under `THUMBNAIL_REDRAW` and renamed over `thumbnail` only when that
/// worked, so on any failure `thumbnail` -- drawn from minimal.pdb before
/// the import -- is left as it was, and the error says why.
///
/// `--format mmcif` is passed outright: a simulation-processing from before
/// it read mmCIF (before simulation-processing#99) refuses the argument
/// (argparse's exit 2) rather than reading the mmCIF as a PDB and drawing
/// nonsense.
pub fn thumbnail_from_mmcif(
    thumbnail: &Path,
    sampled_trajectory: &Path,
    min_mmcif: &Path,
    script_dir: &Path,
    uv: &Path,
) -> Result<()> {
    if !min_mmcif.is_file() {
        bail!(r#"No "{}""#, min_mmcif.display());
    }
    let tmp = thumbnail.with_file_name(THUMBNAIL_REDRAW);
    let _ = fs::remove_file(&tmp);
    let drawn = render_preview(
        &tmp,
        sampled_trajectory,
        min_mmcif,
        Some("mmcif"),
        script_dir,
        uv,
    )
    .and_then(|()| Ok(fs::rename(&tmp, thumbnail)?));
    if drawn.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    drawn
}

// --------------------------------------------------
/// Environment variable naming the cpptraj binary for the conversion script.
/// Unset or empty: the first `cpptraj` on PATH.
pub const CPPTRAJ_ENV: &str = "MDREPO_CPPTRAJ";

/// What cpptraj_gmx_traj_manipulation.py prints when its environment is
/// usable: the interpreter's own path, for invoking it directly afterwards.
const CONVERT_PYTHON_PROBE: &str = "import sys, parmed; print(sys.executable)";

/// Find the cpptraj the conversion script will run, and check that it runs.
///
/// Until 0.34.0 cpptraj came from the hand-built `simproc` conda env
/// (AmberTools 22, Python 3.7), found through `micromamba env list`. It is
/// now a standalone binary built from https://github.com/Amber-MD/cpptraj,
/// like gmx: `from_env` (the value of MDREPO_CPPTRAJ) if given, else
/// `cpptraj` on PATH. Resolved once, before any trajectory, so a host
/// without it fails at once with the fix in the message rather than once per
/// replicate.
pub fn find_cpptraj(from_env: Option<std::ffi::OsString>) -> Result<PathBuf> {
    let cpptraj = match from_env.filter(|v| !v.is_empty()) {
        Some(value) => {
            let path = PathBuf::from(value);
            if !path.is_file() {
                bail!(
                    "{CPPTRAJ_ENV} is {} but there is no file there",
                    path.display()
                );
            }
            path
        }
        None => which("cpptraj").map_err(|e| {
            anyhow!(
                "Failed to find cpptraj ({e}): build it from \
                https://github.com/Amber-MD/cpptraj and put it on PATH, \
                or set {CPPTRAJ_ENV} to the binary"
            )
        })?,
    };
    let output = Command::new(&cpptraj)
        .arg("--version")
        .output()
        .map_err(|e| anyhow!("Could not run cpptraj {}: {e}", cpptraj.display()))?;
    if !output.status.success() {
        bail!(
            "cpptraj {} --version failed ({}): {}",
            cpptraj.display(),
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        );
    }
    debug!(
        "Using {}: {}",
        cpptraj.display(),
        String::from_utf8_lossy(&output.stdout).trim()
    );
    Ok(cpptraj)
}

/// The interpreter of SCRIPT_DIR's uv environment, checked to import ParmEd.
///
/// The conversion script used to run under the `simproc` conda env; since
/// simulation-processing dropped pytraj it runs under the same uv environment
/// as every other script, which carries ParmEd 4.3.1. Asked once, here, and
/// then invoked directly per replicate: `uv run` per replicate would add its
/// sync check to every one of up to dozens of parallel conversions.
///
/// A host whose simulation-processing predates the change has no ParmEd in
/// that environment; this says so before any work starts.
pub fn find_convert_python(uv: &Path, script_dir: &Path) -> Result<PathBuf> {
    let output = Command::new(uv)
        .current_dir(script_dir)
        .args(["run", "--quiet", "python", "-c", CONVERT_PYTHON_PROBE])
        .output()
        .map_err(|e| anyhow!("Could not run {}: {e}", uv.display()))?;
    if !output.status.success() {
        bail!(
            "The uv environment in {} cannot run the conversion script \
            (it needs ParmEd: pull simulation-processing, then `uv sync`): {}",
            script_dir.display(),
            String::from_utf8_lossy(&output.stderr).trim()
        );
    }
    let stdout = String::from_utf8_lossy(&output.stdout);
    let python = stdout
        .lines()
        .rev()
        .map(str::trim)
        .find(|l| !l.is_empty())
        .map(PathBuf::from)
        .ok_or_else(|| anyhow!("uv run printed no interpreter path"))?;
    if !python.is_file() {
        bail!(
            "uv run named interpreter {}, which does not exist",
            python.display()
        );
    }
    debug!("Conversion script interpreter: {}", python.display());
    Ok(python)
}

/// PATH with `cpptraj`'s directory first, so the script's bare `cpptraj`
/// calls run the binary find_cpptraj chose.
pub fn path_with_cpptraj(
    cpptraj: &Path,
    path_var: Option<std::ffi::OsString>,
) -> Result<std::ffi::OsString> {
    let dir = cpptraj
        .parent()
        .filter(|d| !d.as_os_str().is_empty())
        .map(Path::to_path_buf)
        .unwrap_or_else(|| PathBuf::from("."));
    let dir = path::absolute(&dir)?;
    let rest = path_var.unwrap_or_default();
    Ok(env::join_paths(
        std::iter::once(dir).chain(env::split_paths(&rest)),
    )?)
}

// --------------------------------------------------
/// Run `screen_trajectory.py` over one trajectory and fail the job if it finds
/// a frame that is not data.
///
/// Factored out of the pre-conversion check so the SAME screen, with the same
/// criteria and the same failure text, can be pointed at a file we produced.
/// A second implementation would drift from the first, and the criteria are
/// the interesting part.
///
/// Run under `uv`. The screen needs MDAnalysis, which the old `simproc`
/// conda env (Python 3.7, retired in 0.34.0) never had. Wiring it to
/// simproc (as 8c6537a did) made every XTC, TRR and DCD fail with "No module
/// named 'MDAnalysis'" reported as a refusal of the data.
///
/// The script has to be beside the others in SCRIPT_DIR, so installing this
/// binary without pulling simulation-processing first fails every job on the
/// host. That is deliberate: a screen that is missing must not read as a
/// screen that passed.
fn screen_trajectory(
    script_dir: &Path,
    uv: &Path,
    trajectory_path: &Path,
    display_name: &str,
    refusal: &str,
) -> Result<()> {
    let screen = script_dir.join("screen_trajectory.py");
    if !screen.is_file() {
        bail!(r#"Missing "{}""#, screen.display());
    }

    let mut screen_cmd = Command::new(uv);
    screen_cmd.current_dir(script_dir).args([
        "run".to_string(),
        screen.to_string_lossy().to_string(),
        "--trajectory".into(),
        trajectory_path.to_string_lossy().to_string(),
    ]);

    debug!("Running {screen_cmd:?}");

    let screen_out = screen_cmd.output()?;
    if screen_out.status.success() {
        return Ok(());
    }

    // The script's own message names the file and the frames. Pass it through
    // as the failure rather than wrapping it in a command dump: this one goes
    // in front of a person deciding what to tell a submitter.
    let reason = String::from_utf8_lossy(&screen_out.stderr);
    let reason = reason.trim();

    // A signal rather than an exit code means reading the trajectory killed
    // the screener. That is a verdict, not a malfunction: the full.xtc of
    // ticket 2371 rep_1 raises SIGFPE at frame 5220 on any reader. Say so,
    // because "signal 8" on its own sends whoever reads it looking in the
    // wrong place.
    let killed = screen_out.status.code().is_none();

    bail!(
        "{} {}: {}",
        refusal,
        display_name,
        if killed {
            format!(
                "reading it killed the screener ({}), so the file is damaged \
                 in a way its own format's reader cannot survive{}",
                screen_out.status,
                if reason.is_empty() {
                    String::new()
                } else {
                    format!(": {reason}")
                }
            )
        } else if reason.is_empty() {
            format!("screen failed ({})", screen_out.status)
        } else {
            reason.to_string()
        }
    );
}

// --------------------------------------------------
pub fn process_trajectory(args: ProcessTrajectoryArgs) -> Result<ProcessedTrajectory> {
    let trajectory_dir = args
        .processed_dir
        .join(format!("rep_{}", args.trajectory_num + 1));

    if !trajectory_dir.is_dir() {
        fs::create_dir_all(&trajectory_dir)?;
    }

    // No .gro: the conversion may still write them, but nothing here reads or
    // publishes them. They were required until 0.66.0 because their absence
    // was the only sign of a submitted structure with the wrong atom count;
    // the conversion now stops on that itself (simulation-processing#106).
    let full_min_files = &["full.pdb", "full.xtc", "minimal.pdb", "minimal.xtc"]
        .map(|filename| trajectory_dir.join(filename));

    // Known only from the run that converted the trajectory: the arm below
    // that finds the outputs already present never reads the source. That
    // run leaves its verdict in `source_timing.json`, and without it (a
    // directory converted before 0.19.0) nothing may claim to know.
    let source_has_time_axis: Option<bool>;

    // Converted before: every output, or every one but the pdbs when they
    // were set aside (`set_aside_unfit_pdbs`)
    let set_aside = trajectory_dir.join(PDBS_UNPUBLISHED).is_file();
    if full_min_files.iter().all(|f| {
        file_exists(f) || (set_aside && f.extension().is_some_and(|e| e == "pdb"))
    }) {
        debug!(
            r#"Full/minimal files all exist for "{}""#,
            args.trajectory_file_name
        );
        source_has_time_axis = read_source_timing(&trajectory_dir);
        debug!("Source time axis (from the converting run): {source_has_time_axis:?}");
    } else {
        let mut trajectory_path = args.input_dir.join(args.trajectory_file_name);
        let trajectory_ext = trajectory_path.extension().ok_or_else(|| {
            anyhow!(
                r#"Failed to get file extension for "{}""#,
                args.trajectory_file_name
            )
        })?;

        if trajectory_ext == "mdc" {
            let mdcompress = which("mdcompress")
                .map_err(|e| anyhow!("Failed to find mdcompress ({e})"))?;
            let trajectory_stem = trajectory_path.file_stem().ok_or_else(|| {
                anyhow!(
                    r#"Failed to get file stem for "{}""#,
                    args.trajectory_file_name
                )
            })?;
            let xtc_path = args
                .input_dir
                .join(format!("{}.xtc", trajectory_stem.to_string_lossy()));
            let mut cmd = Command::new(mdcompress);
            cmd.arg("decompress")
                .arg("-i")
                .arg(&trajectory_path)
                .arg("-o")
                .arg(&xtc_path);

            debug!("Running {cmd:?}");

            let output = cmd.output()?;
            if !output.status.success() {
                bail!(
                    "Command failed ({}): {cmd:?}\n{}",
                    output.status,
                    String::from_utf8_lossy(&output.stderr)
                );
            }

            if !file_exists(&xtc_path) {
                bail!(
                    r#"Failed to decompress {} to {}"#,
                    trajectory_path.to_string_lossy(),
                    xtc_path.to_string_lossy(),
                );
            }
            trajectory_path = xtc_path;
        }

        debug!("Making full/minimal files");

        let cpp_traj = args.script_dir.join("cpptraj_gmx_traj_manipulation.py");
        if !cpp_traj.is_file() {
            bail!(r#"Missing "{}""#, cpp_traj.display());
        }

        // Screen the trajectory before cpptraj is asked to convert it. Two
        // submissions have carried frames that are not simulation data, and
        // conversion is the worst place to meet one: ticket 2371 spun cpptraj
        // for 2h52m on a single frame rather than failing, and was found by
        // hand. The RMSD/RMSF ceiling does not cover this -- it runs after
        // conversion, on the stripped selection, so damage confined to solvent
        // passes it while the full.xtc written alongside carries a frame that
        // crashes the XTC reader.
        //
        // Screening is by trajectory, not by ticket, so a bad replicate names
        // itself. The script covers NetCDF, XTC, TRR and DCD, which includes a
        // submitted `.mdc` because the branch above has already rewritten
        // `trajectory_path` to the decompressed XTC by this point.
        //
        // Run under `uv`. The screen needs MDAnalysis, which the old
        // `simproc` conda env (Python 3.7, retired in 0.34.0) never had.
        // Wiring it to simproc (as 8c6537a did) made every XTC, TRR and DCD
        // -- and so every `.mdc`, which becomes an XTC above -- fail with "No
        // module named 'MDAnalysis'" reported as a refusal of the data. Only
        // NetCDF passed, because that path uses scipy alone.
        //
        // The script has to be beside the others in SCRIPT_DIR, so installing
        // this binary without pulling simulation-processing first fails every
        // job on the host. That is deliberate: a screen that is missing must
        // not read as a screen that passed.
        screen_trajectory(
            args.script_dir,
            args.uv,
            &trajectory_path,
            args.trajectory_file_name,
            "Refusing to convert",
        )?;

        // The uv environment's interpreter, invoked directly (resolved once in
        // process()), with the chosen cpptraj's directory first on PATH: the
        // script calls a bare `cpptraj`. Until 0.34.0 both came from the
        // simproc conda env (its bin/ on PATH, and AMBERHOME).
        let new_path = path_with_cpptraj(args.cpptraj, env::var_os("PATH"))?;

        let coord = args.input_dir.join(args.structure_file_name);
        let top = args.input_dir.join(args.topology_file_name);
        let script_args = [
            cpp_traj.to_string_lossy().to_string(),
            "--traj".into(),
            trajectory_path.to_string_lossy().into(),
            "--coord".into(),
            coord.to_string_lossy().into(),
            "--top".into(),
            top.to_string_lossy().into(),
            "--outdir".into(),
            trajectory_dir.to_string_lossy().into(),
        ];

        let mut cmd = Command::new(args.convert_python);
        cmd.env("PATH", &new_path).args(&script_args);

        // Copy/paste to reproduce a single replicate by hand.
        debug!(
            "Running (reproduce with: PATH={:?}:\"$PATH\" {:?} {})",
            args.cpptraj.parent().unwrap_or(Path::new(".")),
            args.convert_python,
            script_args
                .iter()
                .map(|a| format!("{a:?}"))
                .collect::<Vec<_>>()
                .join(" ")
        );

        let limit = convert_timeout()?;
        let Some(output) = output_with_timeout(&mut cmd, limit)? else {
            bail!(
                "Converting {} did not finish within {}s and was killed \
                (set {CONVERT_TIMEOUT_ENV} to change the limit): {cmd:?}",
                args.trajectory_file_name,
                limit.as_secs()
            );
        };
        if !output.status.success() {
            bail!(
                "Command failed ({}): {cmd:?}\n{}",
                output.status,
                String::from_utf8_lossy(&output.stderr)
            );
        }

        let missing: Vec<_> = full_min_files
            .iter()
            .filter(|f| !file_exists(f))
            .map(|f| f.to_string_lossy().to_string())
            .collect();

        if !missing.is_empty() {
            // A missing full/minimal output is fatal: the steps below require
            // these files, and a partial result must never be recorded as a
            // success. The command exited 0 but produced nothing: the reason
            // is on stderr (its warnings) or at the end of stdout. stderr
            // comes first: stdout whole is cpptraj's every line, about 4,000
            // for MDR00022148, which buried the three that said why.
            bail!(missing_outputs_error(
                &missing,
                &format!("{cmd:?}"),
                &String::from_utf8_lossy(&output.stdout),
                &String::from_utf8_lossy(&output.stderr),
            ));
        }

        // The conversion compares these counts too, but not for a set that
        // has no .gro
        for prefix in ["full", "minimal"] {
            same_atom_count(
                &trajectory_dir.join(format!("{prefix}.pdb")),
                &trajectory_dir.join(format!("{prefix}.xtc")),
            )?;
        }

        // The wrapper reports what the SOURCE trajectory held, before this
        // conversion rewrote its timing. Read it here or not at all, and keep
        // it: a run that converts and then fails before duration.json is
        // written (BLAST, the RMSD ceiling, the import) is re-run with the
        // outputs present, and a time-less source that passed here was then
        // refused on the re-run, its fabricated 1 ps measured as real.
        source_has_time_axis =
            parse_time_axis_marker(&String::from_utf8_lossy(&output.stdout));
        debug!("Source time axis: {source_has_time_axis:?}");
        write_source_timing(&trajectory_dir, source_has_time_axis)?;
    }

    let full_pdb = trajectory_dir.join("full.pdb");
    let full_xtc = trajectory_dir.join("full.xtc");
    let min_pdb = trajectory_dir.join("minimal.pdb");
    let min_xtc = trajectory_dir.join("minimal.xtc");
    let sampled_xtc = trajectory_dir.join("sampled.xtc");
    let thumbnail_png = trajectory_dir.join("thumbnail.png");
    let full_xtc_size = fs::metadata(&full_xtc)?.len();

    // mdrepo-rs#141: pdbs that cannot hold the coordinates are set aside
    // before anything reads or rewrites them; the tables stand in for them
    let pdbs_unpublished = set_aside_unfit_pdbs(&trajectory_dir, &full_pdb, &min_pdb)?;

    // The elements and ion charges of both pdbs: from the topology's atom
    // tables when they agree with the pdbs (mdrepo-rs#141), for any engine.
    // Else, from a .psf: cpptraj takes a .psf atom's element from its mass,
    // which reads a repartitioned hydrogen as helium. Everything downstream
    // -- the working mmCIF (so the ligand inference), the sequence -- takes
    // its elements from these two files then.
    let top = args.input_dir.join(args.topology_file_name);
    let mut warnings = if pdbs_unpublished.is_some() {
        vec![]
    } else if elements_in(&trajectory_dir, &full_pdb, &min_pdb)?.is_some() {
        vec![]
    } else if psf_elements::is_psf(&top) {
        psf_elements::fix_psf_elements(&top, &[&full_pdb, &min_pdb])?
    } else {
        vec![]
    };

    // MDR-106: letter blank chain columns, before anything reads the chains
    // (the psf's segments, md_chain's labels); from the topology's atom
    // tables when they agree with the pdbs (mdrepo-rs#141). Set-aside pdbs
    // are not lettered: nothing reads them.
    // (Their note is the example replicate's, in `process`: only its pdbs
    // would have been published.)
    if pdbs_unpublished.is_none() {
        warnings.extend(label_chains_in(&trajectory_dir, &full_pdb, &min_pdb)?);
    }

    let is_coarse_grained = check_coarse_grained(&full_pdb, &min_pdb)?;

    // mdrepo-rs#141: the working mmCIF pair, after the chains are lettered,
    // for the steps that need a structure file. With the pdbs set aside it
    // is the only one, so it must be written.
    let min_mmcif = match write_work_mmcifs(&trajectory_dir, &full_pdb, &min_pdb) {
        Ok((_, min)) => Some(min),
        Err(e) if pdbs_unpublished.is_none() => {
            warn!("No working mmCIF; the steps read minimal.pdb: {e}");
            None
        }
        Err(e) => bail!("No working mmCIF, and the pdbs were set aside: {e}"),
    };

    // The standard .psf pair, after the element fix above (its masses come
    // from the elements). Not yet a published file: a failure is a warning.
    let (full_psf, min_psf) = if is_coarse_grained {
        (None, None)
    } else {
        match standard_psfs(
            args.input_dir,
            args.script_dir,
            args.uv,
            &trajectory_dir,
            &full_pdb,
            &min_pdb,
        ) {
            Ok((psfs, notes)) => {
                warnings.extend(notes);
                (Some(psfs.0), Some(psfs.1))
            }
            Err(e) => {
                warn!("No standard .psf: {e}");
                warnings.push(format!("The standard .psf was not written: {e}"));
                (None, None)
            }
        }
    };

    sample_trajectory(&min_xtc, &min_pdb, &sampled_xtc, args.script_dir, args.uv)?;

    // SCREEN WHAT WE JUST WROTE. sampled.xtc is the only file this pipeline
    // produces by reading one of its OWN outputs back rather than converting
    // the source, and that path has demonstrably failed: bundles 1m0o and
    // 4bzs killed sample_trajectory.py with SIGFPE reading minimal.xtc.
    //
    // The pre-conversion screen cannot cover this. It reads the SOURCE, and a
    // fault introduced after conversion is invisible to it. Nor does the
    // sampler cover it: on a trajectory over 1,000 frames it reads 100 and
    // never touches anything at index 1,000 or beyond.
    //
    // It is cheap. Measured on MDR00004397: 0.7s for sampled.xtc against 22s
    // for its minimal.xtc and 217s for its full.xtc. Those two are cpptraj
    // output from an already-screened source, and the MDR00099629 control --
    // 111,312 frame-screenings from a proven-clean source -- found cpptraj
    // introduced no damage, so they are not screened here. This one is.
    screen_trajectory(
        args.script_dir,
        args.uv,
        &sampled_xtc,
        "sampled.xtc",
        "Refusing to publish",
    )?;

    // From the working mmCIF; from minimal.pdb when it is published and the
    // mmCIF could not be drawn (a simulation-processing before #99)
    let drawn = match &min_mmcif {
        Some(mmcif) => make_thumbnail(
            &thumbnail_png,
            &sampled_xtc,
            mmcif,
            Some("mmcif"),
            args.script_dir,
            args.uv,
        ),
        None => Err(anyhow!("no working mmCIF")),
    };
    if let Err(e) = drawn {
        if pdbs_unpublished.is_some() {
            return Err(e);
        }
        warn!("Thumbnail from minimal.pdb: {e}");
        make_thumbnail(
            &thumbnail_png,
            &sampled_xtc,
            &min_pdb,
            None,
            args.script_dir,
            args.uv,
        )?;
    }

    let trajectory_file_stem = Path::new(&args.trajectory_file_name)
        .file_stem()
        .ok_or_else(|| {
            anyhow!(
                r#"Failed to extract file_stem from "{}""#,
                args.trajectory_file_name
            )
        })?
        .to_string_lossy()
        .to_string();

    Ok(ProcessedTrajectory {
        full_pdb,
        full_psf,
        min_psf,
        full_xtc,
        min_pdb,
        min_mmcif,
        min_xtc,
        sampled_xtc,
        thumbnail_png,
        full_xtc_size,
        trajectory_file_name: args.trajectory_file_name.to_string(),
        trajectory_file_stem,
        directory_name: trajectory_dir.to_string_lossy().to_string(),
        is_coarse_grained,
        source_has_time_axis,
        pdbs_unpublished,
        warnings,
    })
}

// --------------------------------------------------
/// Each atom's chain ID in full.pdb and in minimal.pdb (' ' for blank)
type ChainIds = (Vec<char>, Vec<char>);

/// The chain IDs for full.pdb and minimal.pdb from the topology's atom
/// tables in `dir` (mdrepo-rs#141), one per atom (' ' for blank): each
/// table's chains lettered by the chain rule (`MmcifAtoms::from_tables`).
/// `Ok(None)` when there are no tables; `Err(why)` when they are there but
/// cannot be used: unreadable, the pdbs unreadable, not agreeing with the
/// pdbs (`mmcif_writer::agree`), or with chains that the rule left as
/// read or that differ between full and minimal.
fn table_chain_ids(
    dir: &Path,
    full_pdb: &Path,
    min_pdb: &Path,
) -> Result<Option<ChainIds>, String> {
    use mmcif_writer::{MmcifAtoms, agree};
    use sequence::Lettering;

    if !["full.atoms.tsv", "minimal.atoms.tsv"]
        .iter()
        .all(|f| dir.join(f).is_file())
    {
        return Ok(None);
    }
    let tables = MmcifAtoms::from_tables(dir)
        .map_err(|e| format!("the atom tables could not be read: {e}"))?;
    let pdbs = MmcifAtoms::from_pdbs(full_pdb, min_pdb)
        .map_err(|e| format!("the pdbs could not be read: {e}"))?;
    agree(&tables.full, &pdbs.full).map_err(|e| format!("full: {e}"))?;
    agree(&tables.min, &pdbs.min).map_err(|e| format!("minimal: {e}"))?;
    for s in [&tables.full, &tables.min] {
        match sequence::chain_letters(s) {
            Lettering::Kept | Lettering::NoChains => {}
            Lettering::TooManyChains(n) => {
                return Err(format!("the tables have {n} chains"));
            }
            Lettering::Done { .. } => {
                return Err("the tables' chains differ between full and minimal".into());
            }
        }
    }
    let key = |s: &crate::atoms::Structure| -> Vec<(String, Vec<String>)> {
        sequence::chains_of(s)
            .into_iter()
            .map(|c| (c.label, c.residues))
            .collect()
    };
    if key(&tables.full) != key(&tables.min) {
        return Err("the tables' chains differ between full and minimal".into());
    }
    // A chain's atoms take the table's ID; any other atom (ligand, ion,
    // water) keeps the pdb's unless that is now a chain's, as in the chain
    // rule: gmx writes a ligand as chain B, which the .tpr does not state
    let ids = |table: &crate::atoms::Structure, pdb: &crate::atoms::Structure| {
        let first = |c: &str| c.chars().next().unwrap_or(' ');
        let letters: Vec<char> = sequence::chains_of(table)
            .iter()
            .map(|c| first(&c.label))
            .collect();
        table
            .atoms
            .iter()
            .zip(&pdb.atoms)
            .zip(sequence::atoms_in_chains(table))
            .map(|((t, p), in_chain)| {
                let own = first(&p.chain);
                if in_chain || own == ' ' || letters.contains(&own) {
                    first(&t.chain)
                } else {
                    own
                }
            })
            .collect::<Vec<char>>()
    };
    Ok(Some((
        ids(&tables.full, &pdbs.full),
        ids(&tables.min, &pdbs.min),
    )))
}

/// MDR-106 + mdrepo-rs#141: give `full_pdb` and `min_pdb` their chain IDs.
/// When the topology's atom tables in `dir` agree with them
/// (`table_chain_ids`), each atom takes the table's ID: the topology's
/// chains by the chain rule, so a .tpr's pdb2gmx chain B stays B where gmx
/// wrote it blank (Ken, 2026-12-15), and the mmCIF and md_chain, read from
/// the tables, agree with the pdbs. Else `label_chains`, from the pdbs.
/// Write the topology's elements and ion charges (columns 77-80) into
/// full.pdb and minimal.pdb from the atom tables in `dir`, when
/// `MmcifAtoms::for_dir` takes them (they agree with the pdbs: the same
/// atoms in the same order). An atom the table gives no element (a virtual
/// site, or a table whose elements could not be settled) keeps the pdb's
/// columns. Returns the number of lines changed in each, or None when the
/// tables were not taken and nothing was written.
pub fn elements_in(
    dir: &Path,
    full_pdb: &Path,
    min_pdb: &Path,
) -> Result<Option<(usize, usize)>> {
    let atoms = match mmcif_writer::MmcifAtoms::for_dir(dir, full_pdb, min_pdb) {
        Ok((atoms, None)) if atoms.source == mmcif_writer::AtomSource::Table => atoms,
        Ok((_, Some(why))) => {
            debug!("Elements not from the atom tables: {why}");
            return Ok(None);
        }
        _ => return Ok(None),
    };
    let columns = |s: &crate::atoms::Structure| -> Vec<Option<(String, i32)>> {
        s.atoms
            .iter()
            .map(|a| {
                (!a.element.is_empty())
                    .then(|| (a.element.clone(), a.charge.unwrap_or(0)))
            })
            .collect()
    };
    // Both are worked out before either is written, so a pdb that cannot
    // take its table's columns leaves both as they were
    let mut fixed = vec![];
    for (pdb, s) in [(full_pdb, &atoms.full), (min_pdb, &atoms.min)] {
        let (text, n) =
            psf_elements::set_columns(&fs::read_to_string(pdb)?, &columns(s))
                .map_err(|e| anyhow!("{}: {e}", pdb.display()))?;
        fixed.push((pdb, text, n));
    }
    for (pdb, text, n) in &fixed {
        if *n > 0 {
            let tmp = pdb.with_extension("pdb.elements");
            fs::write(&tmp, text)?;
            fs::rename(&tmp, pdb)?;
        }
        debug!(
            "Elements of {} from the atom tables ({n} lines changed)",
            pdb.display()
        );
    }
    Ok(Some((fixed[0].2, fixed[1].2)))
}

// --------------------------------------------------
pub fn label_chains_in(
    dir: &Path,
    full_pdb: &Path,
    min_pdb: &Path,
) -> Result<Vec<String>> {
    let (full_ids, min_ids) = match table_chain_ids(dir, full_pdb, min_pdb) {
        Ok(Some(ids)) => ids,
        Ok(None) => return label_chains(full_pdb, min_pdb),
        Err(why) => {
            info!("Chain IDs from the pdbs: {why}");
            return label_chains(full_pdb, min_pdb);
        }
    };
    let full_text = fs::read_to_string(full_pdb)?;
    let min_text = fs::read_to_string(min_pdb)?;
    let full_new = sequence::set_chain_ids(&full_text, &full_ids)?;
    let min_new = sequence::set_chain_ids(&min_text, &min_ids)?;
    for (path, old, new) in [
        (full_pdb, full_text, full_new),
        (min_pdb, min_text, min_new),
    ] {
        if new != old {
            let tmp = path.with_extension("pdb.chains");
            fs::write(&tmp, new)?;
            fs::rename(&tmp, path)?;
        }
    }
    debug!(
        r#"Chain IDs of "{}" and "{}" set from the atom tables"#,
        full_pdb.display(),
        min_pdb.display()
    );
    Ok(vec![])
}

// --------------------------------------------------
/// MDR-106: give `full_pdb` and `min_pdb` their chain IDs by the one rule,
/// `sequence::assign_chain_ids`. Both files are written or neither: their
/// chains must read back the same (minimal.pdb drops solvent and ions,
/// never a chain residue), or the viewer's chains and md_chain's (read from
/// full.pdb) would differ. Returns a warning for the submitter when the
/// files are left as they were written.
pub fn label_chains(full_pdb: &Path, min_pdb: &Path) -> Result<Vec<String>> {
    use sequence::Labeled;

    let left = |why: String| {
        let msg = format!(
            "The chain IDs of full.pdb and minimal.pdb were left as written: {why}"
        );
        warn!("{msg}");
        vec![msg]
    };
    // The text to write, None to leave the file as it is
    let decide = |path: &Path| -> Result<Result<(String, Option<String>), String>> {
        let text = fs::read_to_string(path)?;
        let name = path.file_name().unwrap_or_default().to_string_lossy();
        Ok(match sequence::assign_chain_ids(&text)? {
            Labeled::Kept | Labeled::NoChains => Ok((text, None)),
            Labeled::Done { text: new, .. } => Ok((text, Some(new))),
            Labeled::TooManyChains(n) => Err(format!(
                "{name} has {n} chains, more than the {} letters available",
                sequence::CHAIN_LETTERS.len()
            )),
            Labeled::SeveralModels => Err(format!("{name} has more than one MODEL")),
        })
    };
    let (full_old, full_new) = match decide(full_pdb)? {
        Ok(d) => d,
        Err(why) => return Ok(left(why)),
    };
    let (min_old, min_new) = match decide(min_pdb)? {
        Ok(d) => d,
        Err(why) => return Ok(left(why)),
    };
    if full_new.is_none() && min_new.is_none() {
        return Ok(vec![]);
    }

    let key = |text: &str| -> Result<Vec<(String, Vec<String>)>> {
        Ok(sequence::chains_from_text(text)?
            .into_iter()
            .map(|c| (c.label, c.residues))
            .collect())
    };
    let full_final = full_new.as_deref().unwrap_or(&full_old);
    let min_final = min_new.as_deref().unwrap_or(&min_old);
    let (full_chains, min_chains) = (key(full_final)?, key(min_final)?);
    if full_chains != min_chains {
        return Ok(left(format!(
            "full.pdb has {} chains and minimal.pdb {}, or their IDs or residues differ",
            full_chains.len(),
            min_chains.len()
        )));
    }

    for (path, text) in [(full_pdb, full_new), (min_pdb, min_new)] {
        if let Some(text) = text {
            let tmp = path.with_extension("pdb.chains");
            fs::write(&tmp, text)?;
            fs::rename(&tmp, path)?;
        }
    }
    debug!(
        r#"Chain IDs of "{}" and "{}" set ({} chains)"#,
        full_pdb.display(),
        min_pdb.display(),
        full_chains.len()
    );
    Ok(vec![])
}

// --------------------------------------------------
/// MDR-106 + the psf backfill (PLAN-2026-11-03-chain-ids-psf-backfill.md):
/// bring one existing simulation's published files up to what an import
/// writes today, into `out_dir`. `input_dir` holds its full.pdb and
/// minimal.pdb, the upload topology to take bonds from (any of
/// `BOND_SOURCE_EXTS`; none means guessed bonds), and optionally
/// sampled.xtc for the thumbnail. Nothing in `input_dir` changes.
///
/// The same steps as `process_trajectory`, in the same order: the chain-ID
/// rule (`label_chains`), the coarse-grained check, the standard psf pair
/// (`standard_psfs`). A thumbnail is rendered (`make_thumbnail`) only where
/// the chain IDs changed on a structure of 2+ chains (Ken, 2026-11-03,
/// decision 4) and sampled.xtc is there. `out_dir` keeps only what
/// changed or is new, plus `report.json`; the report is also returned.
pub fn standardize(
    input_dir: &Path,
    out_dir: &Path,
    script_dir: &Path,
    uv: &Path,
    mmcif_from: Option<(&Server, i64)>,
) -> Result<serde_json::Value> {
    // The helpers run from script_dir, so every path they get is absolute
    fs::create_dir_all(out_dir)?;
    let input_dir = &fs::canonicalize(input_dir)?;
    let out_dir = &fs::canonicalize(out_dir)?;
    let (in_full, in_min) = (input_dir.join("full.pdb"), input_dir.join("minimal.pdb"));
    let (full_pdb, min_pdb) = (out_dir.join("full.pdb"), out_dir.join("minimal.pdb"));
    fs::copy(&in_full, &full_pdb)?;
    fs::copy(&in_min, &min_pdb)?;

    let mut warnings = label_chains(&full_pdb, &min_pdb)?;
    let full_changed = fs::read(&full_pdb)? != fs::read(&in_full)?;
    let min_changed = fs::read(&min_pdb)? != fs::read(&in_min)?;
    let chains: Vec<String> = sequence::chains_from_pdb(&full_pdb)?
        .into_iter()
        .map(|c| c.label)
        .collect();

    let is_coarse_grained = check_coarse_grained(&full_pdb, &min_pdb)?;
    let psf = if is_coarse_grained {
        serde_json::json!({"status": "skipped", "why": "coarse-grained"})
    } else {
        match standard_psfs(input_dir, script_dir, uv, out_dir, &full_pdb, &min_pdb) {
            Ok((_, notes)) => {
                warnings.extend(notes);
                let bonds: serde_json::Value = serde_json::from_str(
                    &fs::read_to_string(out_dir.join("bonds.json"))?,
                )?;
                serde_json::json!({
                    "status": "written",
                    "source": bonds["source"],
                    "source_file": bonds["source_file"],
                    "num_bonds": bonds["num_bonds"],
                })
            }
            Err(e) => {
                warn!("No standard .psf: {e}");
                serde_json::json!({"status": "failed", "why": e.to_string()})
            }
        }
    };
    // The mmCIF pair (MDR-110), when a simulation is named: its references
    // and ligands from the database, its links from the psf's bonds
    let mmcif = match mmcif_from {
        None => serde_json::json!({"status": "not asked"}),
        Some((server, sim_id)) => {
            match standardize_mmcif(
                server, sim_id, out_dir, &full_pdb, &min_pdb, script_dir, uv,
            ) {
                Ok((counts, unplaced, by_connectivity, refs, residues_from)) => {
                    if residues_from == "full" {
                        warnings.push(
                            "mmCIF: minimal.pdb holds no ligand; ligand residue names taken from full.pdb"
                                .to_string(),
                        );
                    }
                    for name in &unplaced {
                        warnings.push(format!(
                            "mmCIF: ligand {name:?} matches no residue by InChIKey or connectivity; written without its identity"
                        ));
                    }
                    serde_json::json!({
                        "status": "written",
                        "entities": counts.num_entities,
                        "links": counts.num_links,
                        "references": refs,
                        "ligands_unplaced": unplaced.len(),
                        "ligand_residues_from": residues_from,
                        "ligands_by_connectivity": by_connectivity
                            .iter()
                            .map(|(name, resname)| serde_json::json!({"ligand": name, "residue": resname}))
                            .collect::<Vec<_>>(),
                    })
                }
                Err(e) => {
                    warn!("No mmCIF: {e}");
                    serde_json::json!({"status": "failed", "why": e.to_string()})
                }
            }
        }
    };

    // These are rebuilt on any rerun and can be large; bonds.json stays
    for name in ["bonds.tsv", "full.hydrogens.tsv", "minimal.hydrogens.tsv"] {
        let _ = fs::remove_file(out_dir.join(name));
    }

    let sampled = input_dir.join("sampled.xtc");
    let thumbnail = out_dir.join("thumbnail.png");
    let thumb = if !(full_changed || min_changed) || chains.len() < 2 {
        "not needed".to_string()
    } else if !sampled.is_file() {
        "needed, no sampled.xtc".to_string()
    } else {
        let _ = fs::remove_file(&thumbnail);
        match make_thumbnail(&thumbnail, &sampled, &min_pdb, None, script_dir, uv) {
            Ok(()) => "rendered".to_string(),
            Err(e) => format!("failed: {e}"),
        }
    };

    // Keep only what changed or is new
    if !full_changed {
        fs::remove_file(&full_pdb)?;
    }
    if !min_changed {
        fs::remove_file(&min_pdb)?;
    }

    let mut files = serde_json::Map::new();
    for name in [
        "full.pdb",
        "minimal.pdb",
        "full.psf",
        "minimal.psf",
        "full.mmcif",
        "minimal.mmcif",
        "thumbnail.png",
    ] {
        let path = out_dir.join(name);
        if path.is_file() {
            files.insert(
                name.to_string(),
                serde_json::json!({
                    "size": fs::metadata(&path)?.len(),
                    "md5": get_md5(&path)?,
                }),
            );
        }
    }
    let report = serde_json::json!({
        "mdr_process": crate::types::VERSION,
        "chains": chains,
        "pdb_changed": {"full": full_changed, "minimal": min_changed},
        "coarse_grained": is_coarse_grained,
        "psf": psf,
        "mmcif": mmcif,
        "thumbnail": thumb,
        "files": files,
        "warnings": warnings,
    });
    fs::write(
        out_dir.join("report.json"),
        serde_json::to_string_pretty(&report)?,
    )?;
    Ok(report)
}

// --------------------------------------------------
/// `standardize`'s mmCIF pair for simulation `sim_id`: the final pdbs in
/// `out_dir`, its title, references and ligands from the database
/// (`mmcif_input_from_db`), each ligand's residue name from mol_id.py's
/// structure step, the links from `out_dir/bonds.tsv`. Returns the full
/// file's counts, the ligands left unplaced, those placed by connectivity
/// (name, residue), the number of UniProt ranges, and where the ligands'
/// residue names came from ([`ligand_residues_min_or_full`]).
fn standardize_mmcif(
    server: &Server,
    sim_id: i64,
    out_dir: &Path,
    full_pdb: &Path,
    min_pdb: &Path,
    script_dir: &Path,
    uv: &Path,
) -> Result<(
    mmcif_writer::MmcifCounts,
    Vec<String>,
    PlacedByConnectivity,
    usize,
    &'static str,
)> {
    let env_key = dsn_for(server);
    let url = env::var(env_key).map_err(|e| anyhow!("{env_key}: {e}"))?;
    let mut conn =
        mdr_db::connect(&url).map_err(|e| anyhow!("Failed to connect: {e}"))?;
    let title = mdr_db::ops::get_simulation(&mut conn, sim_id)?.short_description;
    let (_, stored) =
        mdr_db::ops::list_ligands(&mut conn, None, Some(sim_id), true, None, None)?;
    // mol_id.py finding no ligand in minimal.pdb (MISATO's MOL was stripped
    // from minimal 2025-10-14..2026-04-29; MDR00020024, MDR-109) falls back
    // to full.pdb; finding none in either costs the ligands' identities,
    // not the file
    let (residues, residues_from) = if stored.iter().any(|l| l.smiles.is_some()) {
        ligand_residues_min_or_full(min_pdb, full_pdb, &mut |pdb| {
            ligand_resnames(pdb, script_dir, uv)
        })
    } else {
        (LigandResidues::default(), "not needed")
    };
    let (input, unplaced, by_connectivity, _) =
        mmcif_input_from_db(&mut conn, sim_id, &title, &residues, &mut |a, b| {
            same_connectivity(a, b, script_dir, uv)
        })?;
    let refs = input.references.iter().map(Vec::len).sum();
    let bonds = out_dir.join("bonds.tsv");
    let (full, _) = mmcif_writer::write_mmcifs(
        full_pdb,
        min_pdb,
        bonds.is_file().then_some(bonds.as_path()),
        &out_dir.join("full.mmcif"),
        &out_dir.join("minimal.mmcif"),
        &input,
    )?;
    Ok((full, unplaced, by_connectivity, refs, residues_from))
}

// --------------------------------------------------
/// The ligands' residue names from `min_pdb`, or from `full_pdb` when
/// `min_pdb` yields none (or cannot be read), and which one: "minimal",
/// "full", or "none" when neither has a ligand. minimal.pdb is tried
/// first: it is smaller (no solvent) and is what imports have always used.
/// `find` is [`ligand_resnames`] outside tests.
pub fn ligand_residues_min_or_full(
    min_pdb: &Path,
    full_pdb: &Path,
    find: &mut dyn FnMut(&Path) -> Result<LigandResidues>,
) -> (LigandResidues, &'static str) {
    let mut tried = |pdb: &Path, label: &str| match find(pdb) {
        Ok(r) if !r.resname_of.is_empty() => Some(r),
        Ok(_) => {
            debug!("mmCIF: no ligand residue in {label}");
            None
        }
        Err(e) => {
            warn!("mmCIF: no ligand residue names from {label}: {e}");
            None
        }
    };
    if let Some(r) = tried(min_pdb, "minimal.pdb") {
        return (r, "minimal");
    }
    if let Some(r) = tried(full_pdb, "full.pdb") {
        warn!("mmCIF: minimal.pdb holds no ligand; residue names from full.pdb");
        return (r, "full");
    }
    (LigandResidues::default(), "none")
}

// --------------------------------------------------
/// Extensions of the uploaded files that may carry bonds; extract_bonds.py
/// ranks them
const BOND_SOURCE_EXTS: &[&str] = &["tpr", "psf", "prmtop", "parm7", "top"];

/// Where `extract_bonds.py` takes the atoms it finds bonds for
#[derive(Debug, Clone, Copy, PartialEq)]
enum BondAtoms<'a> {
    /// full.pdb (`--pdb`)
    Pdb(&'a Path),
    /// full.atoms.tsv and frame 1 of full.xtc (`--atoms`, `--xtc`;
    /// simulation-processing#88)
    Tables { atoms: &'a Path, xtc: &'a Path },
}

/// `uv`'s arguments to run `extract_bonds.py` on `atoms`, writing `out`
/// and `summary`, and `hydrogens` when asked, with the upload's bond `sources`
fn extract_bonds_args(
    script: &Path,
    atoms: BondAtoms,
    out: &Path,
    summary: &Path,
    hydrogens: Option<&Path>,
    sources: &[PathBuf],
) -> Vec<String> {
    let s = |p: &Path| p.to_string_lossy().to_string();
    let mut args = vec!["run".to_string(), s(script)];
    match atoms {
        BondAtoms::Pdb(pdb) => args.extend(["--pdb".to_string(), s(pdb)]),
        BondAtoms::Tables { atoms, xtc } => {
            args.extend(["--atoms".to_string(), s(atoms), "--xtc".to_string(), s(xtc)])
        }
    }
    args.extend([
        "--out".to_string(),
        s(out),
        "--summary".to_string(),
        s(summary),
    ]);
    if let Some(hydrogens) = hydrogens {
        args.extend(["--hydrogens".to_string(), s(hydrogens)]);
    }
    args.push("--topology".to_string());
    args.extend(sources.iter().map(|p| s(p)));
    args
}

/// Write `full.psf` and `minimal.psf` in `trajectory_dir`: bonds from
/// simulation-processing `extract_bonds.py` (the upload's best topology
/// mapped onto the atoms, or a distance guess), the file from
/// `psf_writer`. The atoms of both come from the topology's atom tables
/// when `MmcifAtoms::for_dir` takes them (mdrepo-rs#141), else from the
/// pdbs. An `extract_bonds.py` that refuses the tables (one from before
/// simulation-processing#88) is run again on full.pdb: the same atoms in
/// the same order, since the tables agree with it. Beside the psfs go
/// full.hydrogens.tsv and minimal.hydrogens.tsv, the hydrogens the topology
/// has and the structure lacks (`LigandTopology`); not published.
/// Returns the two paths and any warnings for the submitter.
fn standard_psfs(
    input_dir: &Path,
    script_dir: &Path,
    uv: &Path,
    trajectory_dir: &Path,
    full_pdb: &Path,
    min_pdb: &Path,
) -> Result<((PathBuf, PathBuf), Vec<String>)> {
    let script = script_dir.join("extract_bonds.py");
    if !script.is_file() {
        bail!(r#"Missing "{}""#, script.display());
    }

    let mut sources: Vec<PathBuf> = fs::read_dir(input_dir)?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| {
            p.is_file()
                && p.extension().is_some_and(|e| {
                    BOND_SOURCE_EXTS
                        .contains(&e.to_string_lossy().to_lowercase().as_str())
                })
        })
        .collect();
    sources.sort();

    // mdrepo-rs#141: the atoms from the topology's tables when they are
    // there and agree with the pdbs, as the mmCIF pair takes them
    let tables =
        match mmcif_writer::MmcifAtoms::for_dir(trajectory_dir, full_pdb, min_pdb) {
            Ok((atoms, None)) if atoms.source == mmcif_writer::AtomSource::Table => {
                Some(atoms)
            }
            Ok((_, Some(why))) => {
                warn!("Standard .psf from the pdbs: {why}");
                None
            }
            _ => None,
        };

    let bonds_tsv = trajectory_dir.join("bonds.tsv");
    let bonds_json = trajectory_dir.join("bonds.json");
    // An earlier run's must not stand for this one's
    let hydrogens = trajectory_dir.join(psf_writer::FULL_HYDROGENS);
    for stale in [&hydrogens, &trajectory_dir.join("minimal.hydrogens.tsv")] {
        if stale.exists() {
            fs::remove_file(stale)?;
        }
    }
    let hydrogens = script_takes(&script, "--hydrogens").then_some(hydrogens);
    let run = |atoms: BondAtoms| -> Result<()> {
        let mut cmd = Command::new(uv);
        cmd.current_dir(script_dir).args(extract_bonds_args(
            &script,
            atoms,
            &bonds_tsv,
            &bonds_json,
            hydrogens.as_deref(),
            &sources,
        ));
        debug!("Running {cmd:?}");
        let out = cmd.output()?;
        if !out.status.success() {
            bail!(
                "extract_bonds.py failed: {}",
                String::from_utf8_lossy(&out.stderr).trim()
            );
        }
        Ok(())
    };
    if tables.is_some() {
        let (atoms, xtc) = (
            trajectory_dir.join("full.atoms.tsv"),
            trajectory_dir.join("full.xtc"),
        );
        if let Err(e) = run(BondAtoms::Tables {
            atoms: &atoms,
            xtc: &xtc,
        }) {
            warn!("Bonds from full.pdb: from the atom tables, {e}");
            run(BondAtoms::Pdb(full_pdb))?;
        }
    } else {
        run(BondAtoms::Pdb(full_pdb))?;
    }

    let summary: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&bonds_json)?)?;
    let source = summary["source"].as_str().unwrap_or("unknown");
    let title = match summary["source_file"].as_str() {
        Some(file) => format!("Bonds from {file} ({source})"),
        None => format!(
            "Bonds guessed from {}'s distances",
            if summary["atoms_from"]
                .as_str()
                .is_some_and(|a| a.contains(".xtc"))
            {
                "full.xtc"
            } else {
                "full.pdb"
            }
        ),
    };
    debug!("Bonds: {title}; {summary}");

    let full_psf = trajectory_dir.join("full.psf");
    let min_psf = trajectory_dir.join("minimal.psf");
    let (full, min) = match &tables {
        Some(atoms) => {
            debug!("Standard .psf from the atom tables");
            psf_writer::write_psfs_from_tables(
                atoms, &bonds_tsv, &full_psf, &min_psf, &title,
            )?
        }
        None => psf_writer::write_psfs(
            full_pdb, min_pdb, &bonds_tsv, &full_psf, &min_psf, &title,
        )?,
    };
    debug!("full.psf {full:?}, minimal.psf {min:?}");

    // For the submitter, only what says the bonds may be wrong: the topology
    // and the distances disagree, or a bond is implausibly long. Which
    // source was skipped, and why, is for the log.
    let mut notes = vec![];
    for w in summary["warnings"].as_array().into_iter().flatten() {
        let w = w.as_str().unwrap_or_default();
        if w.contains("disagree") || w.contains("longer than") {
            notes.push(format!("Standard .psf: {w}"));
        } else {
            debug!("extract_bonds: {w}");
        }
    }
    // (full.long_bonds counts without the periodic image, so it would also
    // count a molecule split across the box; extract_bonds.py's count, in
    // the warnings above, is the one that means something.)
    Ok(((full_psf, min_psf), notes))
}

// --------------------------------------------------
/// Whether the minimal system is coarse-grained: as many protein atoms as
/// protein residues. From minimal.atoms.tsv when `MmcifAtoms::for_dir` takes
/// the tables (mdrepo-rs#141 part 3), else from minimal.pdb. Either way a
/// coarse-grained pair gets its bead names fixed in the pdbs.
pub fn check_coarse_grained(full_pdb: &Path, min_pdb: &Path) -> Result<bool> {
    let dir = min_pdb.parent().unwrap_or(Path::new("."));
    let is_coarse_grained =
        match mmcif_writer::MmcifAtoms::for_dir(dir, full_pdb, min_pdb) {
            Ok((atoms, None)) if atoms.source == mmcif_writer::AtomSource::Table => {
                debug!("Coarse-grained check from the atom tables");
                coarse_grained(&atoms.min)
            }
            _ => {
                let structure = pdbrust::parse_pdb_file(min_pdb)
                    .map_err(|err| anyhow!("{}: {err}", min_pdb.display()))?;
                let protein = structure.select("protein")?;
                let total_atoms = protein.get_num_atoms();
                let unique_residues: HashSet<_> = protein
                    .atoms
                    .iter()
                    .map(|a| (a.chain_id.clone(), a.residue_seq, a.ins_code))
                    .collect();
                total_atoms == unique_residues.len()
            }
        };
    debug!(
        "Checking if coarse-grained ({})",
        if is_coarse_grained { "Yes" } else { "No" }
    );

    if is_coarse_grained {
        for path in [min_pdb, full_pdb] {
            fix_alpha_carbon_name(path)?;
        }
    }

    Ok(is_coarse_grained)
}

// --------------------------------------------------
/// [`check_coarse_grained`]'s rule on table atoms: the protein atoms (by
/// pdbrust's own residue list, as its "protein" selection) number as many
/// as their residues (chain, number, insertion code). No protein at all
/// counts as coarse-grained, as it does on the pdb.
fn coarse_grained(s: &crate::atoms::Structure) -> bool {
    let protein: Vec<_> = s
        .atoms
        .iter()
        .filter(|a| pdbrust::classify::is_standard_amino_acid(&a.resname))
        .collect();
    let residues: HashSet<_> = protein
        .iter()
        .map(|a| (&a.chain, a.resnum, &a.icode))
        .collect();
    protein.len() == residues.len()
}

// --------------------------------------------------
fn fix_alpha_carbon_name(path: &Path) -> Result<()> {
    let structure = pdbrust::parse_pdb_file(path)
        .map_err(|err| anyhow!("{}: {err}", path.display()))?;
    let protein = structure.select("protein")?;
    let total_atoms = protein.get_num_atoms();
    let protein_serials: HashSet<i32> = protein
        .atoms
        .iter()
        .filter_map(|a| (a.name == "A").then_some(a.serial))
        .collect();

    if protein_serials.len() == total_atoms {
        debug!(
            r#"All proteins in "{}" are named "A," changing to "CA""#,
            path.display()
        );

        // Edit the atom-name columns in the text rather than serialising the
        // parsed structure back out.
        //
        // pdbrust writes only the records it models, and says nothing about
        // the ones it does not. A parse/write round trip through 0.7.1 drops
        // CRYST1 -- the unit cell, which is the only place a PDB records the
        // periodic box -- and drops TER, and rewrites "END   " as "END".
        // Verified against a released file carrying a real triclinic box:
        // 3,953 atoms in, 3,953 out, CRYST1 gone, no warning.
        //
        // Nothing has actually been lost yet, because the only simulations
        // this runs on are coarse-grained, and the ones we have are vacuum
        // runs that cpptraj wrote no CRYST1 for. The first coarse-grained
        // submission that carries a box would have lost it silently.
        //
        // Editing the text cannot lose a record it does not understand. It
        // also needs no special case for the MODEL/ENDMDL copies `trjconv`
        // emits: the parser lists those atoms twice, but the file holds each
        // line once, so renaming by line renames each exactly once.
        let text = fs::read_to_string(path)?;
        let mut fixed = String::with_capacity(text.len());
        for chunk in text.split_inclusive('\n') {
            let content = chunk.trim_end_matches(['\n', '\r']);
            match rename_bead_to_ca(content, &protein_serials) {
                Some(renamed) => fixed.push_str(&renamed),
                None => fixed.push_str(content),
            }
            fixed.push_str(&chunk[content.len()..]);
        }

        // Backup original and then overwrite
        let stem = path.file_stem().unwrap_or_default();
        let backup =
            path.with_file_name(format!("{}_orig.pdb", stem.to_string_lossy()));
        fs::rename(path, backup)?;
        fs::write(path, fixed)?;
    }

    Ok(())
}

// --------------------------------------------------
/// Rewrite one PDB line's atom name as `" CA "`, or return `None` to leave the
/// line alone.
///
/// Columns 13-16 hold the atom name and columns 7-11 the serial, both
/// 1-indexed and fixed-width. A line is left untouched unless it is an
/// ATOM/HETATM record, plain ASCII, long enough to hold a name, and carries a
/// serial we were asked to rename. Everything outside columns 13-16 is copied
/// through byte for byte.
fn rename_bead_to_ca(line: &str, serials: &HashSet<i32>) -> Option<String> {
    if !(line.starts_with("ATOM") || line.starts_with("HETATM")) {
        return None;
    }

    if !line.is_ascii() || line.len() < 16 {
        return None;
    }

    let serial: i32 = line.get(6..11)?.trim().parse().ok()?;
    if !serials.contains(&serial) {
        return None;
    }

    let mut out = String::with_capacity(line.len());
    out.push_str(&line[..12]);
    out.push_str(" CA ");
    out.push_str(&line[16..]);

    Some(out)
}

// --------------------------------------------------
pub fn get_rmsd_rmsf(
    full_pdb: &Path,
    min_pdb: &Path,
    min_xtc: &Path,
    out_dir: &Path,
    script_dir: &Path,
    uv: &Path,
) -> Result<RmsdRmsf> {
    let out_file = out_dir.join("rmsd_rmsf.json");

    if file_exists(&out_file) {
        debug!("RMSD/RMSF file exists");
    } else {
        debug!("Creating RMSD/RMSF file");
        let script = script_dir.join("get_rmsd_rmsf.py");
        let base = || {
            let mut cmd = Command::new(uv);
            cmd.current_dir(script_dir).args([
                "run",
                script.to_string_lossy().as_ref(),
                "--out-file",
                out_file.to_string_lossy().as_ref(),
                "--trajectory",
                min_xtc.to_string_lossy().as_ref(),
            ]);
            cmd
        };
        let pdb = min_pdb.to_string_lossy();
        // The atom names and residues from the atom table when the
        // tables are taken (#141 part 3); the same values, checked on 338
        // real simulations, without reading the pdb
        match rmsf_table(full_pdb, min_pdb)? {
            Some(table) => {
                debug!("RMSD/RMSF from the atom table");
                run_helper_new_or_old(
                    base,
                    &["--atoms", table.to_string_lossy().as_ref()],
                    &["--structure", pdb.as_ref()],
                    "Computing RMSD/RMSF",
                    true,
                )?;
            }
            None => {
                let mut cmd = base();
                cmd.args(["--structure", pdb.as_ref()]);
                run_helper(&mut cmd, "Computing RMSD/RMSF")?;
            }
        }

        if !file_exists(&out_file) {
            bail!(r#"Failed to create "{}""#, out_file.display());
        }
    }

    let contents = fs::read_to_string(&out_file)?;
    let mut vals: RmsdRmsf = serde_json::from_str(&contents)?;

    // Residues that do not line up with the values would tie chart points
    // to the wrong residues. The RMSF itself is still good, so keep it and
    // store no residues rather than fail the simulation.
    if let Some(res) = &vals.rmsf_residues
        && !res.fits(vals.rmsf.len())
    {
        warn!(
            "RMSF residues in \"{}\" do not match its {} values; \
            storing no residues",
            out_file.display(),
            vals.rmsf.len()
        );
        vals.rmsf_residues = None;
    }

    Ok(vals)
}

// --------------------------------------------------
/// Check every processed trajectory, and return the example's values.
///
/// The ceiling inside `get_rmsd_rmsf.py` is a corruption detector, not a
/// scientific bound, so it has to see every replicate. It used to run on the
/// example trajectory alone, which left the rest of a multi-trajectory
/// simulation unmeasured: ticket 2369 published six replicates on the
/// strength of one of them, and the next submission from the same exporter
/// carried a garbage unit cell in four of its six. A submitter's exporter
/// does not damage every replicate, so measuring one and publishing six is
/// not a sample -- it is a coin toss.
///
/// Each trajectory's `rmsd_rmsf.json` is written beside its own
/// `minimal.xtc`, in the `rep_N` directory `process_trajectory` made for it.
/// One shared file in `processed_dir` could not work: `get_rmsd_rmsf` treats
/// an existing file as a cached result, so the first replicate's numbers
/// would be returned for all of them and the other replicates would never
/// run at all.
///
/// Only the example's values reach the import payload, exactly as before.
/// What the others contribute is the refusal: any replicate over the ceiling
/// fails the whole simulation, which is what a single-trajectory submission
/// has always done.
///
/// Deliberately serial. The measurement is seconds against a job of tens of
/// minutes, and running them in order keeps the failing replicate's name
/// attached to the error that stops the job.
pub fn get_all_rmsd_rmsf(
    example_trajectory: &ProcessedTrajectory,
    all_trajectories: &[ProcessedTrajectory],
    script_dir: &Path,
    uv: &Path,
) -> Result<RmsdRmsf> {
    let mut example_vals: Option<RmsdRmsf> = None;

    for trajectory in all_trajectories {
        // Every file in ProcessedTrajectory is built by joining onto the
        // trajectory's own directory, so this is that directory.
        let out_dir = trajectory.min_xtc.parent().ok_or_else(|| {
            anyhow!(
                r#"No parent directory for "{}""#,
                trajectory.min_xtc.display()
            )
        })?;

        debug!(
            "Checking RMSD/RMSF for \"{}\"",
            trajectory.trajectory_file_name
        );

        let vals = get_rmsd_rmsf(
            &trajectory.full_pdb,
            &trajectory.min_pdb,
            &trajectory.min_xtc,
            out_dir,
            script_dir,
            uv,
        )
        .map_err(|e| {
            anyhow!(
                r#"RMSD/RMSF check failed for trajectory "{}": {e}"#,
                trajectory.trajectory_file_name
            )
        })?;

        if trajectory.trajectory_file_name == example_trajectory.trajectory_file_name {
            example_vals = Some(vals);
        }
    }

    example_vals.ok_or_else(|| {
        anyhow!(
            r#"Example trajectory "{}" is not among the processed trajectories"#,
            example_trajectory.trajectory_file_name
        )
    })
}

// --------------------------------------------------
/// A UniProt BLAST database under `blast_dir`, and how many targets to keep
pub fn blast_db(blast_dir: &Path, uniprot_db: &UniprotDb) -> (PathBuf, &'static str) {
    match uniprot_db {
        UniprotDb::Swissprot => (
            blast_dir.join("swissprot").join("swissprot"),
            BLAST_MAX_TARGET_SEQS_SWISSPROT,
        ),
        UniprotDb::Trembl => (
            blast_dir.join("trembl").join("trembl"),
            BLAST_MAX_TARGET_SEQS_TREMBL,
        ),
    }
}

// --------------------------------------------------
/// Run blastp (blastp-fast, e-value `BLAST_EVALUE`) and write `out` in the
/// tabular `outfmt` given
pub fn run_blastp(
    query: &Path,
    blast_db: &Path,
    max_target_seqs: &str,
    outfmt: &str,
    out: &Path,
    num_threads: usize,
) -> Result<()> {
    let blastp = which("blastp").map_err(|e| anyhow!("Failed to find blastp ({e})"))?;

    let mut cmd = Command::new(&blastp);
    // blastp takes -num_threads as a string arg; render it once here.
    let num_threads = num_threads.to_string();
    cmd.args([
        "-query",
        query.to_string_lossy().as_ref(),
        "-db",
        blast_db.to_string_lossy().as_ref(),
        "-out",
        out.to_string_lossy().as_ref(),
        "-outfmt",
        outfmt,
        "-evalue",
        BLAST_EVALUE,
        "-num_threads",
        num_threads.as_str(),
        "-max_target_seqs",
        max_target_seqs,
        "-task",
        "blastp-fast",
        "-comp_based_stats",
        "0",
    ]);
    debug!("Running {cmd:?}");

    let output = cmd.output()?;

    debug!("{}", str::from_utf8(&output.stdout)?);

    if !output.status.success() {
        bail!(
            "Command failed ({}): {cmd:?}\n{}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
    }
    Ok(())
}

// --------------------------------------------------
/// `blastp` of each sequence in `query` against each in `subject`, with no
/// database: the check of a polymer against its declared candidates. Not
/// `blastp-fast`, since a comparison this small is cheap, and no SEG
/// (blastp's default, given anyway).
pub fn run_blastp_subject(
    query: &Path,
    subject: &Path,
    max_target_seqs: &str,
    outfmt: &str,
    out: &Path,
) -> Result<()> {
    let blastp = which("blastp").map_err(|e| anyhow!("Failed to find blastp ({e})"))?;
    let mut cmd = Command::new(&blastp);
    cmd.args([
        "-query",
        query.to_string_lossy().as_ref(),
        "-subject",
        subject.to_string_lossy().as_ref(),
        "-out",
        out.to_string_lossy().as_ref(),
        "-outfmt",
        outfmt,
        "-evalue",
        BLAST_EVALUE,
        "-max_target_seqs",
        max_target_seqs,
        "-task",
        "blastp",
        "-comp_based_stats",
        "0",
        "-seg",
        "no",
    ]);
    debug!("Running {cmd:?}");

    let output = cmd.output()?;
    if !output.status.success() {
        bail!(
            "Command failed ({}): {cmd:?}\n{}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
    }
    Ok(())
}

// --------------------------------------------------
/// Write `sequence.fa`, one record per protein chain. See `sequence.rs` for how
/// chains are found. The file is empty when the structure has polymer chains
/// but no protein (DNA or RNA only), and BLAST is then skipped.
pub fn get_sequence(
    chains: &[sequence::Chain],
    processed_dir: &Path,
) -> Result<PathBuf> {
    let sequence_file = processed_dir.join("sequence.fa");

    // Always written: it is what the chains read this run say, and a file
    // left by an earlier run (an older splitter) would be searched instead
    debug!("Writing sequence file");
    fs::write(&sequence_file, sequence::fasta_from_chains(chains))
        .map_err(|e| anyhow!("{}: {e}", sequence_file.display()))?;

    Ok(sequence_file)
}

// --------------------------------------------------
/// The import's chains: the splitter's, plus one `declared` chain for each
/// ligand declared by sequence that matches a blob residue rather than a
/// chain, all numbered in file order. Also returns, by the ligand's index in
/// the TOML, the `chain_order` each sequence ligand points at.
///
/// A sequence ligand is matched (design doc, "The TOML: a ligand declared by
/// sequence") to:
///   1. a chain the splitter found with the same residues (87701's peptide);
///   2. else a molecule outside every chain whose heavy atoms are what the
///      sequence needs (DDD's `LIG`): see `sequence::find_blobs`;
///   3. else nothing, and the import is refused naming the sequence.
pub fn place_chains(
    structure_chains: &[sequence::Chain],
    ligands: Option<&Vec<metadata::Ligand>>,
    full_pdb: &Path,
) -> Result<(Vec<ImportChain>, HashMap<usize, u32>)> {
    place_sequence_ligands(
        structure_chains,
        ligands.map_or(&[], |l| l.as_slice()),
        true,
        full_pdb,
    )
}

/// `place_chains` for a list of sequence ligands. With `required` false (the
/// peptides `mol_id.py` inferred, `inferred_peptide_ligand`) a ligand that
/// cannot be placed is left out of the returned map rather than refusing the
/// import; the caller says so. One matcher for both, so a declared and an
/// inferred peptide agree on caps and on a chain taken once.
fn place_sequence_ligands(
    structure_chains: &[sequence::Chain],
    ligands: &[metadata::Ligand],
    required: bool,
    full_pdb: &Path,
) -> Result<(Vec<ImportChain>, HashMap<usize, u32>)> {
    // (first atom, chain, the ligand it is for)
    let mut placed: Vec<(usize, ImportChain, Option<usize>)> = structure_chains
        .iter()
        .map(|c| {
            let chain = ImportChain {
                chain_order: 0,
                chain_label: c.label.clone(),
                source: "structure".to_string(),
                polymer_type: c.polymer_type.to_string(),
                sequence: c.sequence.clone(),
                residues: c.residues.clone(),
                first_residue: Some(c.first_residue),
                last_residue: Some(c.last_residue),
                n_terminal_cap: c.n_terminal_cap.clone(),
                c_terminal_cap: c.c_terminal_cap.clone(),
                breaks: c.breaks.clone(),
                reference: None,
            };
            (c.first_atom, chain, None)
        })
        .collect();

    let mut structure: Option<crate::atoms::Structure> = None;
    let mut used_blobs: HashSet<usize> = HashSet::new();
    'ligands: for (num, ligand) in ligands.iter().enumerate() {
        let (Some(seq), Some(seq_type)) = (&ligand.sequence, ligand.sequence_type)
        else {
            continue;
        };
        // A ligand that cannot be placed: refused when declared, else passed
        // over for the caller to report
        macro_rules! unplaced {
            ($e:expr) => {{
                let e = anyhow!(r#"ligands[{}] "{}": {}"#, num + 1, ligand.name, $e);
                if required {
                    return Err(e);
                }
                debug!("Not placed: {e}");
                continue 'ligands;
            }};
        }
        let declared = match declared_chain(seq, seq_type) {
            Ok(declared) => declared,
            Err(e) => unplaced!(e),
        };

        // 1. A chain the splitter found
        if let Some(slot) = placed.iter_mut().find(|(_, c, owner)| {
            owner.is_none()
                && c.source == "structure"
                && c.polymer_type == declared.polymer_type
                && c.residues == declared.residues
        }) {
            debug!(
                r#"Ligand "{}" is chain {}"#,
                ligand.name, slot.1.chain_label
            );
            slot.2 = Some(num);
            continue;
        }

        // 2. A blob residue of the right composition: one formula for a
        // peptide; for DNA/RNA, with and without the 5' phosphate
        let candidates = match if seq_type == metadata::SequenceType::Protein {
            sequence::expected_peptide_formula(
                &declared.residues,
                declared.n_terminal_cap.as_deref(),
                declared.c_terminal_cap.as_deref(),
            )
            .map(|f| vec![f])
        } else {
            sequence::expected_nucleic_formulas(&declared.residues)
        } {
            Ok(candidates) => candidates,
            Err(e) => unplaced!(e),
        };
        if structure.is_none() {
            structure = Some(full_structure(full_pdb)?);
        }
        let mut found = None;
        for expected in &candidates {
            let blobs = match &structure {
                Some(atoms) => sequence::find_blobs_of(atoms, expected),
                None => vec![],
            };
            if let Some(blob) =
                blobs.iter().find(|b| !used_blobs.contains(&b.first_atom))
            {
                found = Some((blob.clone(), expected.clone(), blobs.len()));
                break;
            }
        }
        let Some((blob, expected, n_blobs)) = found else {
            unplaced!(format!(
                "no chain in the structure has the sequence {seq}, and no other molecule has its heavy atoms ({})",
                candidates
                    .iter()
                    .map(sequence::formula_text)
                    .collect::<Vec<_>>()
                    .join(" or ")
            ))
        };
        if n_blobs > 1 {
            debug!(
                r#"Ligand "{}": {n_blobs} molecules match; using the first unused"#,
                ligand.name
            );
        }
        debug!(
            r#"Ligand "{}" is residue {} ({}), by composition"#,
            ligand.name,
            blob.name,
            sequence::formula_text(&expected)
        );
        used_blobs.insert(blob.first_atom);
        let chain = ImportChain {
            chain_label: blob.chain_label.clone(),
            ..declared
        };
        placed.push((blob.first_atom, chain, Some(num)));
    }

    placed.sort_by_key(|(first_atom, _, _)| *first_atom);
    let mut ligand_chain = HashMap::new();
    let chains = placed
        .into_iter()
        .enumerate()
        .map(|(i, (_, mut chain, owner))| {
            chain.chain_order = i as u32 + 1;
            if let Some(num) = owner {
                ligand_chain.insert(num, chain.chain_order);
            }
            chain
        })
        .collect();
    Ok((chains, ligand_chain))
}

/// A `declared` chain from a TOML sequence: caps at either end split off,
/// one-letter codes turned into component codes
fn declared_chain(seq: &str, seq_type: metadata::SequenceType) -> Result<ImportChain> {
    use metadata::{SequenceItem, SequenceType};
    let items = metadata::parse_sequence(seq)
        .ok_or_else(|| anyhow!("invalid sequence {seq}"))?;
    let last = items.len() - 1;
    let mut n_cap = None;
    let mut c_cap = None;
    let mut residues = vec![];
    let mut letters = String::new();
    for (i, item) in items.iter().enumerate() {
        match (item, seq_type) {
            (SequenceItem::Code(code), SequenceType::Protein)
                if i == 0 && last > 0 && ["ACE", "FOR"].contains(&code.as_str()) =>
            {
                n_cap = Some(code.clone());
            }
            (SequenceItem::Code(code), SequenceType::Protein)
                if i == last
                    && last > 0
                    && ["NME", "NH2", "NHE", "NMA", "CT3"].contains(&code.as_str()) =>
            {
                c_cap = Some(code.clone());
            }
            (SequenceItem::Code(code), SequenceType::Protein) => {
                let code = sequence::canonical(code);
                letters.push(sequence::one_letter(&code).unwrap_or('X'));
                residues.push(code);
            }
            (SequenceItem::Letter(l), SequenceType::Protein) => {
                let code = sequence::amino_acid_code(*l)
                    .ok_or_else(|| anyhow!("{l} is not a standard amino acid; write the residue as its component code in parentheses"))?;
                letters.push(*l);
                residues.push(code.to_string());
            }
            (SequenceItem::Letter(l), SequenceType::Dna) => {
                letters.push(*l);
                residues.push(format!("D{l}"));
            }
            (SequenceItem::Letter(l), SequenceType::Rna) => {
                letters.push(*l);
                residues.push(l.to_string());
            }
            (SequenceItem::Code(code), _) => {
                letters.push('X');
                residues.push(code.clone());
            }
        }
    }
    if residues.is_empty() {
        bail!("the sequence {seq} has caps but no residues");
    }
    Ok(ImportChain {
        chain_order: 0,
        chain_label: String::new(),
        source: "declared".to_string(),
        polymer_type: seq_type.to_string(),
        sequence: letters,
        residues,
        first_residue: None,
        last_residue: None,
        n_terminal_cap: n_cap,
        c_terminal_cap: c_cap,
        breaks: vec![],
        reference: None,
    })
}

// --------------------------------------------------
pub fn sample_trajectory(
    min_xtc: &Path,
    min_pdb: &Path,
    out_file: &Path,
    script_dir: &Path,
    uv: &Path,
) -> Result<()> {
    if file_exists(out_file) {
        debug!("Sampled trajectory exists");
    } else {
        debug!("Creating sampled trajectory");
        let sampler = script_dir.join("sample_trajectory.py");
        let base = || {
            let mut cmd = Command::new(uv);
            cmd.current_dir(script_dir).args([
                "run",
                sampler.to_string_lossy().as_ref(),
                "--trajectory",
                min_xtc.to_string_lossy().as_ref(),
                "--outfile",
                out_file.to_string_lossy().as_ref(),
            ]);
            cmd
        };
        // No structure: the xtc holds every coordinate the sample is made
        // of (#141 part 3; byte-identical on 338 real simulations). An
        // older script requires --structure, so it gets minimal.pdb.
        run_helper_new_or_old(
            base,
            &[],
            &["--structure", min_pdb.to_string_lossy().as_ref()],
            "Sampling the trajectory",
            false,
        )?;

        if !file_exists(out_file) {
            bail!(r#"Failed to create "{}""#, out_file.display());
        }
    }

    Ok(())
}

// --------------------------------------------------
pub fn make_trajectory_tarballs(
    processed_dir: &Path,
    processed_trajectories: &[ProcessedTrajectory],
) -> Result<Vec<ProcessedTarball>> {
    let mut tarballs = vec![];
    if processed_trajectories.len() > 1 {
        for trajectory_type in ProcessedTrajectoryType::iter() {
            let trajectory_type_lc = trajectory_type.to_string().to_lowercase();
            let tarball_name = format!("{trajectory_type_lc}.tar");
            let tarball_path = processed_dir.join(&tarball_name);
            if tarball_path.is_file() {
                fs::remove_file(&tarball_path)?;
            }

            let tar_dir = processed_dir.join(&trajectory_type_lc);
            if tar_dir.is_dir() {
                fs::remove_dir_all(&tar_dir)?;
            }
            fs::create_dir_all(&tar_dir)?;

            for processed in processed_trajectories {
                let trajectory = match trajectory_type {
                    ProcessedTrajectoryType::Full => processed.full_xtc.clone(),
                    ProcessedTrajectoryType::Minimal => processed.min_xtc.clone(),
                    ProcessedTrajectoryType::Sampled => processed.sampled_xtc.clone(),
                };
                std::os::unix::fs::symlink(
                    trajectory,
                    tar_dir.join(format!("{}.xtc", processed.trajectory_file_stem)),
                )?;
            }

            let mut cmd = Command::new("tar");
            cmd.current_dir(processed_dir).args([
                "--dereference", // follow symlinks
                "-cf",           // create file
                &tarball_name,
                &trajectory_type_lc,
            ]);

            debug!("Running {cmd:?}");

            let output = cmd.output()?;
            if !output.status.success() {
                bail!(
                    "Command failed ({}): {cmd:?}\n{}",
                    output.status,
                    String::from_utf8_lossy(&output.stderr)
                );
            }
            fs::remove_dir_all(&tar_dir)?;

            tarballs.push(ProcessedTarball {
                path: tarball_path,
                file_type: format!("{trajectory_type} Trajectories (All)"),
            });
        }
    }

    Ok(tarballs)
}

// --------------------------------------------------
/// The polymer chains of a processed trajectory, for sequence.fasta,
/// md_chain and the ligands' chains: from the topology's atom tables when
/// `MmcifAtoms::for_dir` takes them (they agree with the pdbs, whose chain
/// IDs `label_chains_in` set from them), as the mmCIF is (mdrepo-rs#141);
/// else from full.pdb. The tables keep residue numbers past 9,999, which
/// full.pdb wraps.
fn structure_chains(
    dir: &Path,
    full_pdb: &Path,
    min_pdb: &Path,
) -> Result<Vec<sequence::Chain>> {
    if let Ok((atoms, None)) = mmcif_writer::MmcifAtoms::for_dir(dir, full_pdb, min_pdb)
        && atoms.source == mmcif_writer::AtomSource::Table
    {
        debug!("Chains from the atom tables");
        return Ok(sequence::chains_of(&atoms.full));
    }
    sequence::chains_from_pdb(full_pdb)
}

// --------------------------------------------------
/// The structure `mol_id.py` finds the ligands in: the working minimal.mmcif
/// (mdrepo-rs#141; mol_id.py reads an mmCIF from simulation-processing#104,
/// with gemmi). minimal.pdb only when this run could not write the mmCIF,
/// which `process_trajectory` has warned of.
fn ligand_structure(example: &ProcessedTrajectory) -> &Path {
    example.min_mmcif.as_deref().unwrap_or(&example.min_pdb)
}

// --------------------------------------------------
/// The full system's atoms: from the topology's tables when
/// `MmcifAtoms::for_dir` takes them (they agree with the pdbs, or the pdbs
/// were set aside: mdrepo-rs#141), else from `full_pdb`
fn full_structure(full_pdb: &Path) -> Result<crate::atoms::Structure> {
    let dir = full_pdb.parent().unwrap_or(Path::new("."));
    let min_pdb = dir.join("minimal.pdb");
    if let Ok((atoms, None)) =
        mmcif_writer::MmcifAtoms::for_dir(dir, full_pdb, &min_pdb)
        && atoms.source == mmcif_writer::AtomSource::Table
    {
        return Ok(atoms.full);
    }
    crate::atoms::read_pdb(&read_file(full_pdb)?)
        .map_err(|e| anyhow!("{}: {e}", full_pdb.display()))
}

// --------------------------------------------------
/// Build the simulation payload, write it to `import.json`, and return it along
/// with the warnings collected on the way.
pub fn make_import_json(
    args: ImportJsonArgs,
) -> Result<(ExportSimulation, Vec<String>, std::time::Duration)> {
    let structure_hash =
        get_file_hash(&args.input_dir.join(&args.meta.structure_file_name))?;

    let full_pdb = &args.example_trajectory.full_pdb;
    let example = args.example_trajectory;
    let structure_chains = structure_chains(
        Path::new(&example.directory_name),
        &example.full_pdb,
        &example.min_pdb,
    )?;
    if structure_chains.is_empty() {
        bail!(
            r#"Failed to find a protein, DNA or RNA chain in structure "{}""#,
            full_pdb.display()
        );
    }
    get_sequence(&structure_chains, args.processed_dir)?;

    let rmsd_rmsf = get_all_rmsd_rmsf(
        args.example_trajectory,
        args.all_trajectories,
        args.script_dir,
        args.uv,
    )?;

    let duration = get_duration(
        args.all_trajectories,
        &args.example_trajectory.full_xtc,
        args.meta.integration_timestep_fs,
        args.meta.sampling_frequency_ps,
        args.processed_dir,
    )?;

    // Inferred ligands are only compared with declared structures, so when
    // every declared ligand is a sequence there is nothing to compare, and
    // RDKit is spared the peptide (it timed out on 154 of DDD's 733).
    let all_sequences =
        args.meta.ligands.as_ref().is_some_and(|l| {
            !l.is_empty() && l.iter().all(metadata::Ligand::is_sequence)
        });
    let (inferred_ligands, inferred_peptides, ligand_notes) = if all_sequences {
        debug!("Every declared ligand is a sequence; not inferring ligands");
        (vec![], vec![], vec![])
    } else {
        get_inferred_ligands(
            ligand_structure(args.example_trajectory),
            args.processed_dir,
            args.script_dir,
            args.uv,
        )?
    };

    let (mut chains, ligand_chains, peptides) = place_ligand_chains(
        &structure_chains,
        args.meta.ligands.as_ref(),
        &inferred_peptides,
        full_pdb,
    )?;

    let file_md5s = get_file_md5s(&args.meta, args.input_dir);
    let unique_file_hash_string = unique_file_hash(&file_md5s);

    let blast_start = Instant::now();
    let declared_uniprot_ids: Vec<String> =
        args.meta.uniprot_ids.clone().unwrap_or_default();
    let mut reference_warnings = reference::lookup_chains(
        &mut chains,
        args.meta.pdb_id.as_deref(),
        &declared_uniprot_ids,
        args.blast_dir,
        args.processed_dir,
        args.blast_num_threads,
    )?;
    reference_warnings.extend(reference::declared_not_referenced(
        &declared_uniprot_ids,
        &chains,
    ));
    let blast_elapsed = blast_start.elapsed();

    // For the mmCIF (written after the import, MDR-110): which residue name
    // each inferred ligand is, by InChIKey
    let residues =
        LigandResidues::from_found(inferred_ligands.iter().map(|l| &l.structure));

    let (ligands, ligand_warnings) = resolve_ligands(
        args.meta.ligands.as_ref(),
        inferred_ligands,
        &peptides,
        &ligand_chains,
        args.script_dir,
        args.uv,
    )?;

    let mut warnings = reference_warnings;
    warnings.extend(ligand_notes);
    warnings.extend(ligand_warnings);

    let mut pdb = None;
    if let Some(pdb_id) = &args.meta.pdb_id {
        match get_pdb_entry(pdb_id) {
            Ok((entry, note)) => {
                pdb = Some(entry);
                warnings.extend(note);
            }
            Err(e) => warnings.push(e.to_string()),
        }
    }

    let original_files =
        if args.reprocess_simulation_id.is_none() || args.replace_original_files {
            collect_original_files(
                &args.meta,
                args.meta_path,
                args.input_dir,
                args.example_trajectory,
            )?
        } else {
            vec![]
        };

    let processed_files = collect_processed_files(
        args.processed_dir,
        args.example_trajectory,
        args.trajectory_tarballs,
    )?;

    save_mmcif_input(args.processed_dir, &args.meta.short_description, &residues)?;

    let mut papers: Vec<metadata::Paper> = args.meta.papers.unwrap_or_default();
    if let Some(dois) = &args.meta.dois {
        for doi in dois {
            match get_doi(doi) {
                Ok(paper) => papers.push(paper),
                Err(e) => debug!("{e}"),
            }
        }
    }

    let (water_type, water_density) = match args.meta.water {
        Some(water) => (Some(water.model), Some(water.density_kg_m3)),
        _ => (None, None),
    };

    // An agent import is filed under mdrepo_admin whatever its TOML says
    // (Ken, 2026-11-05); anyone else's needs the ORCID, which Meta::findings
    // has already required
    let lead_contributor_orcid = if args.agent_imported {
        crate::import::ADMIN_ORCID.to_string()
    } else {
        args.meta
            .lead_contributor_orcid
            .clone()
            .ok_or_else(|| anyhow!("lead_contributor_orcid: required"))?
    };

    let simulation = ExportSimulation {
        simulation_id: args.reprocess_simulation_id,
        lead_contributor_orcid,
        unique_file_hash_string,
        alias: args.meta.alias,
        description: args.meta.description,
        short_description: args.meta.short_description,
        run_commands: args.meta.run_commands,
        software_name: args.meta.software_name,
        software_version: args.meta.software_version,
        pdb,
        duration: duration.totaltime_ns,
        sampling_frequency: duration.sampling_frequency_ns,
        sampling_frequency_ps: args.meta.sampling_frequency_ps,
        integration_timestep_fs: args.meta.integration_timestep_fs,
        external_links: args.meta.external_links.unwrap_or_default(),
        collections: args.meta.collections.unwrap_or_default(),
        forcefield: args.meta.forcefield,
        forcefield_comments: args.meta.forcefield_comments,
        protonation_method: args.meta.protonation_method,
        rmsd_values: rmsd_rmsf.rmsd,
        rmsf_values: rmsd_rmsf.rmsf,
        rmsf_residues: rmsd_rmsf.rmsf_residues,
        temperature_kelvin: args.meta.temperature_kelvin,
        num_replicates: args.meta.trajectory_file_names.len() as u32,
        is_agent_imported: args.agent_imported.then_some(true),
        water_type,
        water_density,
        structure_hash,
        creators: args.meta.creators.unwrap_or_default(),
        original_files,
        processed_files,
        ligands,
        chains,
        solutes: args.meta.solutes.unwrap_or_default(),
        papers,
        is_embargoed: args.meta.is_embargoed,
        is_coarse_grained: Some(args.example_trajectory.is_coarse_grained),
        replicates: args.replicates.to_vec(),
    };

    if !warnings.is_empty() {
        let num_warnings = warnings.len();
        debug!(
            "{num_warnings} warning{}",
            if num_warnings == 1 { "" } else { "s" }
        );
        for (i, warning) in warnings.iter().enumerate() {
            debug!("{}: {warning}", i + 1);
        }
    }

    let export = Export { simulation };

    debug!(r#"Writing JSON to "{}""#, args.import_json.display());
    let file = File::create(args.import_json)?;
    writeln!(&file, "{}", &serde_json::to_string_pretty(&export)?)?;

    Ok((export.simulation, warnings, blast_elapsed))
}

// --------------------------------------------------
/// Turn the declared (or, failing that, the inferred) ligands into what gets
/// stored, filling in whichever notation the submitter did not supply.
///
/// WHETHER THE SUBMITTER DECLARED ANYTHING IS KNOWN ONLY HERE. This function
/// picks between the two branches below, and after it returns, a declared
/// ligand and an inferred one are the same shape. `md_ligand.declared_identity`
/// therefore has to be decided in this function and carried forward, not
/// recomputed downstream from the resolved values -- an inferred ligand is
/// synthesised with a SMILES `mol_id.py` perceived from coordinates, so asking
/// the resolved struct what was declared answers "smiles" when the submitter
/// declared nothing. That is what simulations 98331 and 98332 recorded on
/// 2026-09-09, on the first six rows the column ever held.
///
/// A DECLARED STRUCTURE IS VERIFIED ON ITS HEAVY ATOMS AND THEIR BONDS
/// (Travis, 2026-11-12: "we should be bending over backwards to accept the
/// supplied formula"). `same_connectivity` is the InChI /c layer and the
/// same heavy-atom formula: /c alone names no element, so benzene verified
/// against pyridine and a fluoro- against a chloro-analogue (review F4). A
/// different element anywhere is "Unable to verify". Hydrogens are not part
/// of it, and a hydrogen difference of any kind (protonation, or a redox or
/// saturation state) verifies in silence: only a heavy-atom mismatch is
/// worth a warning (team, 2026-11-19, on #107).
///
/// AN INFERRED PEPTIDE is a ligand by sequence (`inferred_peptide_ligand`),
/// placed on a chain by `place_sequence_ligands` as a declared one is;
/// `ligand_chains` holds, by position in `peptides`, those it placed. It is
/// recorded only when nothing was declared, like every inferred ligand. A
/// declared SMILES is never compared with one: it has no SMILES.
///
/// `ligand_chains` is by position in whichever list was placed: the declared
/// ligands when there are any, else `peptides`.
fn resolve_ligands(
    given_ligands: Option<&Vec<metadata::Ligand>>,
    inferred_ligands: Vec<InferredLigand>,
    peptides: &[metadata::Ligand],
    ligand_chains: &HashMap<usize, u32>,
    script_dir: &Path,
    uv: &Path,
) -> Result<(Vec<ResolvedLigand>, Vec<String>)> {
    let mut ligands: Vec<metadata::Ligand> = vec![];
    // The chain each of `ligands` points at, for a ligand by sequence
    let mut chain_orders: Vec<Option<u32>> = vec![];
    let mut warnings = vec![];
    let declared = given_ligands.is_some();

    if let Some(given_ligands) = given_ligands {
        ligands = given_ligands.clone();
        chain_orders = (0..ligands.len())
            .map(|num| ligand_chains.get(&num).copied())
            .collect();

        if !inferred_ligands.is_empty() {
            for (ligand_num, given_ligand) in given_ligands.iter().enumerate() {
                // A sequence was matched to a chain in place_chains
                if given_ligand.is_sequence() {
                    continue;
                }
                let mut matched = false;
                for inferred in &inferred_ligands {
                    let check = check_ligand(given_ligand, inferred, script_dir, uv)?;
                    if verified(&check) {
                        matched = true;
                        break;
                    }
                }
                if !matched {
                    warnings.push(format!(
                        "Unable to verify ligand [{ligand_num}] ({}){}",
                        given_ligand.identity(),
                        peptide_aside(peptides)
                    ));
                }
            }
        } else {
            warnings.extend(unverifiable_ligands(given_ligands, peptides));
        }
    } else {
        for ligand in inferred_ligands {
            let name = ligand
                .name
                .best_name
                .unwrap_or(ligand.name.iupac_name.unwrap_or("NA".to_string()));
            ligands.push(metadata::Ligand {
                name,
                // mol_id.py reports a SMILES and an InChIKey but no InChI, so
                // there is nothing to put here; resolution derives it.
                smiles: Some(ligand.structure.smiles),
                inchi: None,
                sequence: None,
                sequence_type: None,
            });
            chain_orders.push(None);
        }
        for (num, peptide) in peptides.iter().enumerate() {
            let Some(&chain_order) = ligand_chains.get(&num) else {
                warnings.push(format!(
                    "A peptide ligand ({}) was found in the structure but is \
                     none of its chains, so it was not recorded",
                    peptide.name
                ));
                continue;
            };
            ligands.push(peptide.clone());
            chain_orders.push(Some(chain_order));
        }
    }

    // Read BEFORE resolving, and only meaningful for a declared ligand. Once
    // the resolver has run every ligand carries both notations and
    // `declared_identity()` would answer "both" for all of them.
    let declared_identity: Vec<Option<String>> = ligands
        .iter()
        .map(|l| {
            declared
                .then(|| l.declared_identity().map(str::to_string))
                .flatten()
        })
        .collect();

    // Only structures go to the resolver, which answers by position for the
    // list it is given; a sequence has no structure to resolve, and takes its
    // chain from place_chains instead.
    let structures: Vec<metadata::Ligand> = ligands
        .iter()
        .filter(|l| !l.is_sequence())
        .cloned()
        .collect();
    let mut resolved =
        validate::resolve_ligand_identity(&structures, script_dir, uv)?.into_iter();

    let out = ligands
        .into_iter()
        .zip(chain_orders)
        .zip(declared_identity)
        .map(|((given, chain_order), declared_identity)| {
            if given.is_sequence() {
                let chain_order = chain_order.ok_or_else(|| {
                    anyhow!(r#"Ligand "{}" was not matched to a chain"#, given.name)
                })?;
                return Ok(ResolvedLigand {
                    name: given.name,
                    smiles: None,
                    chain_order: Some(chain_order),
                    inchi: None,
                    inchikey: None,
                    declared_identity,
                    identity_software: None,
                });
            }
            let identity = resolved.next().ok_or_else(|| {
                anyhow!("No resolved identity for \"{}\"", given.name)
            })?;
            Ok(ResolvedLigand {
                name: given.name,
                smiles: Some(identity.smiles),
                chain_order: None,
                inchi: identity.inchi,
                inchikey: identity.inchikey,
                declared_identity,
                identity_software: identity.identity_software,
            })
        })
        .collect::<Result<Vec<_>>>()?;

    Ok((out, warnings))
}

// --------------------------------------------------
fn collect_original_files(
    meta: &Meta,
    meta_path: &Path,
    input_dir: &Path,
    example_trajectory: &ProcessedTrajectory,
) -> Result<Vec<MdFile>> {
    let mut files = vec![];

    files.push(MdFile {
        name: meta_path
            .file_name()
            .ok_or_else(|| anyhow!("No filename for '{}'", meta_path.display()))?
            .to_string_lossy()
            .to_string(),
        file_type: "Metadata".to_string(),
        size: meta_path.metadata()?.len(),
        md5_sum: get_md5(meta_path)?,
        description: None,
        is_primary: None,
    });

    for (file_type, filename) in &[
        ("Structure", &meta.structure_file_name),
        ("Topology", &meta.topology_file_name),
    ] {
        let local_path = input_dir.join(filename);
        files.push(MdFile {
            name: filename.to_string(),
            file_type: file_type.to_string(),
            size: local_path.metadata()?.len(),
            md5_sum: get_md5(&local_path)?,
            description: None,
            is_primary: Some(true),
        });
    }

    for filename in &meta.trajectory_file_names {
        if *filename == example_trajectory.trajectory_file_name {
            let local_path = input_dir.join(filename);
            files.push(MdFile {
                name: filename.to_string(),
                file_type: "Trajectory".to_string(),
                size: local_path.metadata()?.len(),
                md5_sum: get_md5(&local_path)?,
                description: None,
                is_primary: Some(true),
            });
        }
    }

    if meta.trajectory_file_names.len() > 1 {
        let tar_name = "trajectories.tar";
        let local_path = input_dir.join(tar_name);
        if local_path.is_file() {
            fs::remove_file(&local_path)?;
        }
        for (i, filename) in meta.trajectory_file_names.iter().enumerate() {
            let mut cmd = Command::new("tar");
            let flag = if i == 0 { "-cf" } else { "-rf" };
            cmd.current_dir(input_dir).args([flag, tar_name, filename]);
            debug!("Running {cmd:?}");
            let output = cmd.output()?;
            if !output.status.success() {
                bail!(
                    "Command failed ({}): {cmd:?}\n{}",
                    output.status,
                    String::from_utf8_lossy(&output.stderr)
                );
            }
        }
        files.push(MdFile {
            name: tar_name.to_string(),
            file_type: "Trajectories (All)".to_string(),
            size: local_path.metadata()?.len(),
            md5_sum: get_md5(&local_path)?,
            description: None,
            is_primary: None,
        });
    }

    if let Some(addl_files) = &meta.additional_files {
        for file in addl_files {
            let path = input_dir.join(&file.file_name);
            let md5_sum = get_md5(&path)?;
            if !files.iter().any(|f| f.md5_sum == md5_sum) {
                // The declared type is free text; store a known one.
                let (file_type, description) = file.stored_type_and_description();
                files.push(MdFile {
                    name: file.file_name.to_string(),
                    file_type: file_type.to_string(),
                    size: path.metadata()?.len(),
                    md5_sum,
                    description,
                    is_primary: None,
                });
            }
        }
    }

    Ok(files)
}

// --------------------------------------------------
fn collect_processed_files(
    processed_dir: &Path,
    example_trajectory: &ProcessedTrajectory,
    trajectory_tarballs: &[ProcessedTarball],
) -> Result<Vec<MdFile>> {
    let mut files = vec![];

    // The .pdb is a "PDB structure" (md-repo-app migration 0301; was
    // "Processed/Minimal structure"). "topology" is the standard .psf, when
    // it was written (not for coarse-grained systems). full.gro and
    // minimal.gro are not published: the mmCIF has the coordinates and box,
    // the .psf the bonds. They stay in the replicate's directory.
    let mut outputs: Vec<(&str, &PathBuf)> = vec![
        ("Processed PDB structure", &example_trajectory.full_pdb),
        ("Processed trajectory", &example_trajectory.full_xtc),
        ("Minimal PDB structure", &example_trajectory.min_pdb),
        ("Minimal trajectory", &example_trajectory.min_xtc),
        (
            "Sampled minimal trajectory",
            &example_trajectory.sampled_xtc,
        ),
        ("Preview image", &example_trajectory.thumbnail_png),
    ];
    if let (Some(full_psf), Some(min_psf)) =
        (&example_trajectory.full_psf, &example_trajectory.min_psf)
    {
        outputs.push(("Processed topology", full_psf));
        outputs.push(("Minimal topology", min_psf));
    }
    // mdrepo-rs#141: pdbs that cannot hold the coordinates are not published
    // (not listed, so no md_processed_file row, no iRODS copy, no media copy)
    if example_trajectory.pdbs_unpublished.is_some() {
        outputs.retain(|(_, path)| {
            *path != &example_trajectory.full_pdb
                && *path != &example_trajectory.min_pdb
        });
    }

    for (file_type, path) in &outputs {
        let filename = path
            .file_name()
            .ok_or_else(|| anyhow!("No filename for '{}'", path.display()))?
            .to_string_lossy()
            .to_string();

        let symlink = processed_dir.join(&filename);
        if symlink.exists() {
            fs::remove_file(&symlink)?;
        }
        std::os::unix::fs::symlink(path, &symlink)?;

        files.push(MdFile {
            name: filename,
            file_type: file_type.to_string(),
            size: path.metadata()?.len(),
            md5_sum: get_md5(path)?,
            description: None,
            is_primary: None,
        });
    }

    for tarball in trajectory_tarballs {
        files.push(MdFile {
            name: tarball
                .path
                .file_name()
                .ok_or_else(|| anyhow!("No filename for '{}'", tarball.path.display()))?
                .to_string_lossy()
                .to_string(),
            file_type: tarball.file_type.clone(),
            size: tarball.path.metadata()?.len(),
            md5_sum: get_md5(&tarball.path)?,
            description: None,
            is_primary: None,
        });
    }

    Ok(files)
}

// --------------------------------------------------
/// The chains, which ligand is which chain, and the inferred peptides as
/// ligands. The declared sequence ligands are placed on chains, or with
/// nothing declared the peptides mol_id.py found; only a declared one that
/// cannot be placed refuses the import. The peptides are returned either way:
/// with ligands declared they are not placed, but `resolve_ligands` names
/// them when a declared SMILES has nothing else to be compared with.
fn place_ligand_chains(
    structure_chains: &[sequence::Chain],
    declared: Option<&Vec<metadata::Ligand>>,
    inferred_peptides: &[InferredPeptide],
    full_pdb: &Path,
) -> Result<(Vec<ImportChain>, HashMap<usize, u32>, Vec<metadata::Ligand>)> {
    let peptides = inferred_peptide_ligands(inferred_peptides);
    let (chains, ligand_chains) = match declared {
        Some(declared) => place_chains(structure_chains, Some(declared), full_pdb)?,
        None => place_sequence_ligands(structure_chains, &peptides, false, full_pdb)?,
    };
    Ok((chains, ligand_chains, peptides))
}

// --------------------------------------------------
/// Whether `compare_smiles.py` verified a declared structure: an exact
/// match, the same heavy atoms and bonds, or the same InChI. Two empty
/// InChIs are not the same InChI: both toolkits failed, and that says nothing
/// about the molecules (OpenBabel's fallback can give "" for each).
fn verified(check: &CheckedLigand) -> bool {
    check.exact_match
        || check.same_connectivity
        || check.same_connectivity_and_stereo
        || same_nonempty_inchi(check)
}

fn same_nonempty_inchi(check: &CheckedLigand) -> bool {
    check.same_inchi && !check.inchi1.is_empty() && !check.inchi2.is_empty()
}

// --------------------------------------------------
/// The peptides `mol_id.py` inferred, as ligands declared by sequence, so
/// that `place_sequence_ligands` places them the way it places a declared
/// one. The sequence is the residue names as component codes,
/// `(ACE)(DAL)(SAR)(DAL)(MLE)(NME)`, caps included: `declared_chain` splits
/// those off by name. Two with the same residues are one ligand, as two
/// copies of a small molecule are, and would otherwise share a name.
pub fn inferred_peptide_ligands(peptides: &[InferredPeptide]) -> Vec<metadata::Ligand> {
    let mut seen = HashSet::new();
    peptides
        .iter()
        .filter(|p| seen.insert(&p.resnames))
        .map(|p| metadata::Ligand {
            name: peptide_name(p),
            smiles: None,
            inchi: None,
            sequence: Some(
                p.resnames
                    .iter()
                    .map(|r| format!("({})", r.trim().to_uppercase()))
                    .collect(),
            ),
            sequence_type: Some(metadata::SequenceType::Protein),
        })
        .collect()
}

/// A name for an inferred peptide ligand: all its residue names, caps
/// included, `ACE-DAL-SAR-DAL-MLE-NME`. `md_ligand.name` is a text column, so
/// a long peptide keeps its full name
fn peptide_name(peptide: &InferredPeptide) -> String {
    peptide.resnames.join("-")
}

/// What to add to "Unable to verify ligand [n]" when the structure has a
/// peptide ligand, which a declared SMILES is never compared with
fn peptide_aside(peptides: &[metadata::Ligand]) -> String {
    if peptides.is_empty() {
        return String::new();
    }
    let names: Vec<&str> = peptides.iter().map(|p| p.name.as_str()).collect();
    format!(
        ": the structure has a peptide ligand ({}), which is read by its \
         sequence and has no SMILES to compare with; a peptide ligand is \
         declared by sequence",
        names.join(", ")
    )
}

// --------------------------------------------------
pub fn check_ligand(
    ligand: &metadata::Ligand,
    inferred_ligand: &InferredLigand,
    script_dir: &Path,
    uv: &Path,
) -> Result<CheckedLigand> {
    // Comparison is SMILES-to-SMILES because the inference produces a SMILES.
    //
    // A `None` here means the submitter declared only an `inchi`. Nothing
    // derives the missing notation -- see the note in import.rs's
    // upsert_ligand -- so this refuses rather than comparing nothing.
    let smiles = ligand.smiles.as_deref().ok_or_else(|| {
        anyhow!(
            r#"Ligand "{}" has no SMILES to compare; it was not resolved"#,
            ligand.name
        )
    })?;

    compare_smiles(smiles, &inferred_ligand.structure.smiles, script_dir, uv)
}

// --------------------------------------------------
/// `compare_smiles.py` on two SMILES: exact match, same connectivity, same
/// InChI, and so on (`CheckedLigand`)
pub fn compare_smiles(
    smiles1: &str,
    smiles2: &str,
    script_dir: &Path,
    uv: &Path,
) -> Result<CheckedLigand> {
    let script = script_dir.join("compare_smiles.py");
    let mut cmd = Command::new(uv);
    cmd.current_dir(script_dir).args([
        "run",
        script.to_string_lossy().as_ref(),
        smiles1,
        smiles2,
    ]);
    debug!("Running {cmd:?}");

    let output = cmd.output()?;
    if !output.status.success() {
        bail!(
            "Command failed ({}): {cmd:?}\n{}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
    }

    let stdout = str::from_utf8(&output.stdout)?;
    let checked: CheckedLigand = serde_json::from_str(stdout)?;
    // A compare_smiles.py from before review F4 says nothing of heavy atoms,
    // and its `same_connectivity` is the /c layer alone: benzene is pyridine
    // by it. Nothing here can tell that from the result, so say it, once
    if checked.same_heavy_atoms.is_none() {
        static SAID: std::sync::Once = std::sync::Once::new();
        SAID.call_once(|| {
            warn!(
                "{} reports no same_heavy_atoms: it predates the heavy-atom \
                 check, so a declared ligand is verified on the InChI /c \
                 layer alone and a different element can pass",
                script.display()
            )
        });
    }
    Ok(checked)
}

// --------------------------------------------------
/// Whether two SMILES have the same InChI connectivity (the /c layer and the
/// heavy-atom formula: the same heavy atoms joined by the same bonds,
/// hydrogens and charge aside), by `compare_smiles.py`, the same test
/// `resolve_ligands` uses; or the same skeleton, which is that test for a
/// SMILES InChI cannot take
pub fn same_connectivity(
    smiles1: &str,
    smiles2: &str,
    script_dir: &Path,
    uv: &Path,
) -> Result<bool> {
    let checked = compare_smiles(smiles1, smiles2, script_dir, uv)?;
    Ok(checked.same_connectivity || checked.same_skeleton == Some(true))
}

// --------------------------------------------------
/// A warning for each declared structure when `mol_id.py` found no ligand in
/// the structure, so there is nothing to check it against. That used to pass
/// in silence, and is how a ligand dropped as a chain residue would have gone
/// unnoticed. A sequence is matched to a chain instead, and is not checked.
///
/// When the structure's only ligand is a peptide, that is said instead: a
/// ligand was found, but one a SMILES is not compared with.
fn unverifiable_ligands(
    given: &[metadata::Ligand],
    peptides: &[metadata::Ligand],
) -> Vec<String> {
    given
        .iter()
        .enumerate()
        .filter(|(_, l)| !l.is_sequence())
        .map(|(num, l)| {
            let why = if peptides.is_empty() {
                ": no ligand was found in the structure".to_string()
            } else {
                peptide_aside(peptides)
            };
            format!("Unable to verify ligand [{num}] ({}){why}", l.identity())
        })
        .collect()
}

// --------------------------------------------------
/// What `inferred_ligands.json` was computed from, kept beside it in
/// `inferred_ligands.inputs.json`. The file was reused on its existence
/// alone, so a reprocess without `--force` kept an inference from before
/// any fix to `mol_id.py` (review F12).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct InferredLigandInputs {
    /// SHA-256 of the `mol_id.py` that ran
    pub mol_id_sha256: String,
    /// SHA-256 of the structure it read. None when the file was seeded on
    /// purpose from another structure (`bulk_process_local.py`'s
    /// element-corrected copy): a change to `mol_id.py` still invalidates
    /// it, a change to the structure does not
    pub structure_sha256: Option<String>,
    /// SHA-256 of the topology files it was given beside the structure
    /// (`LigandTopology`); None without them, and in a file from before them
    #[serde(default)]
    pub topology_sha256: Option<String>,
}

pub const INFERRED_LIGAND_INPUTS_FILE: &str = "inferred_ligands.inputs.json";

impl InferredLigandInputs {
    pub fn current(mol_id: &Path, structure: &Path) -> Result<Self> {
        Ok(InferredLigandInputs {
            mol_id_sha256: sha256_of_file(mol_id)?,
            structure_sha256: Some(sha256_of_file(structure)?),
            topology_sha256: LigandTopology::beside(structure, mol_id)
                .map(|t| t.sha256())
                .transpose()?,
        })
    }

    /// Whether a result computed from these inputs stands for `current`
    pub fn covers(&self, current: &InferredLigandInputs) -> bool {
        self.mol_id_sha256 == current.mol_id_sha256
            && self.structure_sha256.as_ref().is_none_or(|hash| {
                Some(hash) == current.structure_sha256.as_ref()
                    && self.topology_sha256 == current.topology_sha256
            })
    }

    fn read(path: &Path) -> Option<Self> {
        serde_json::from_str(&fs::read_to_string(path).ok()?).ok()
    }

    fn write(&self, path: &Path) -> Result<()> {
        fs::write(path, serde_json::to_string_pretty(self)?)
            .map_err(|e| anyhow!("{}: {e}", path.display()))
    }
}

// --------------------------------------------------
/// The ligands `mol_id.py` infers from `structure` (small molecules, then
/// peptide ligands), and what it said about them
/// for the submitter: a residue passed over as part of a polymer chain, a
/// ligand recorded as released from one. Both are kept in `processed_dir`, so
/// a rerun that finds them reports the same notes; they are reused only for
/// the same `mol_id.py` and the same structure (`InferredLigandInputs`).
pub fn get_inferred_ligands(
    structure: &Path,
    processed_dir: &Path,
    script_dir: &Path,
    uv: &Path,
) -> Result<(Vec<InferredLigand>, Vec<InferredPeptide>, Vec<String>)> {
    let out_file = processed_dir.join("inferred_ligands.json");
    let notes_file = processed_dir.join("ligand_notes.json");
    let inputs_file = processed_dir.join(INFERRED_LIGAND_INPUTS_FILE);
    let mol_tools = script_dir.join("mol_id.py");
    let inputs = InferredLigandInputs::current(&mol_tools, structure)?;
    let reusable = file_exists(&out_file)
        && InferredLigandInputs::read(&inputs_file).is_some_and(|i| i.covers(&inputs));
    if reusable {
        debug!("Inferred ligands file exists for this mol_id.py and structure");
    } else {
        debug!("Creating inferred ligands file");
        if file_exists(&out_file) {
            fs::remove_file(&out_file)?;
        }
        inputs.write(&inputs_file)?;
        let mut cmd = Command::new(uv);
        cmd.current_dir(script_dir).args([
            "run",
            mol_tools.to_string_lossy().as_ref(),
            "both",
            structure.to_string_lossy().as_ref(),
            "--outfile",
            out_file.to_string_lossy().as_ref(),
        ]);
        cmd.args(LigandTopology::args(
            LigandTopology::beside(structure, &mol_tools).as_ref(),
        ));

        debug!("Running {cmd:?}");

        let output = cmd.output()?;

        debug!("{}", str::from_utf8(&output.stdout)?);

        let stderr = String::from_utf8_lossy(&output.stderr);
        warn_topology_not_used(&stderr);
        fs::write(
            &notes_file,
            serde_json::to_string_pretty(&parse_mol_id_notes(&stderr))?,
        )?;

        // The script throws an exception when no ligands are found
        // But the simulation may just be in APO form, so report and move on
        if !output.status.success() {
            debug!("{stderr}");
        }
    }

    // A processed directory from before mol_id.py had notes has none.
    let notes: Vec<String> = if file_exists(&notes_file) {
        serde_json::from_str(&fs::read_to_string(&notes_file)?)?
    } else {
        vec![]
    };

    if file_exists(&out_file) {
        let contents = fs::read_to_string(&out_file)?;
        let (ligands, peptides) = parse_inferred_ligands(&contents)?;
        Ok((ligands, peptides, notes))
    } else {
        Ok((vec![], vec![], notes))
    }
}

// --------------------------------------------------
/// `inferred_ligands.json` as its small molecules (`{structure, name}`) and
/// its peptide ligands (`{peptide}`). The shape is told by the `peptide` key
/// and then read as that shape, so a malformed entry names its position and
/// serde's own complaint, not "did not match any variant".
fn parse_inferred_ligands(
    contents: &str,
) -> Result<(Vec<InferredLigand>, Vec<InferredPeptide>)> {
    let entries: Vec<serde_json::Value> = serde_json::from_str(contents)
        .map_err(|e| anyhow!("inferred_ligands.json: {e}"))?;
    let mut ligands = vec![];
    let mut peptides = vec![];
    for (num, mut entry) in entries.into_iter().enumerate() {
        let read = match entry.get_mut("peptide").map(serde_json::Value::take) {
            Some(peptide) => serde_json::from_value(peptide)
                .map(|p| peptides.push(p))
                .map_err(|e| ("peptide", e)),
            None => serde_json::from_value(entry)
                .map(|l| ligands.push(l))
                .map_err(|e| ("ligand", e)),
        };
        read.map_err(|(shape, e)| {
            anyhow!("inferred_ligands.json: entry {num} ({shape}): {e}")
        })?;
    }
    Ok((ligands, peptides))
}

// --------------------------------------------------
/// `mol_id.py`'s notes for the submitter, one `[mdrepo] note=` line each on
/// its stderr. A version of it that writes none gives none.
fn parse_mol_id_notes(stderr: &str) -> Vec<String> {
    const MARKER: &str = "[mdrepo] note=";
    stderr
        .lines()
        .filter_map(|line| line.trim().strip_prefix(MARKER))
        .map(|note| note.trim().to_string())
        .filter(|note| !note.is_empty())
        .collect()
}

// --------------------------------------------------
/// What the converting run learned about the source trajectory, kept in
/// `rep_N/source_timing.json` for the runs that find the outputs present
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct SourceTiming {
    /// The wrapper's `source_has_time_axis` marker: `null` for unknown
    source_has_time_axis: Option<bool>,
}

const SOURCE_TIMING_FILE: &str = "source_timing.json";

fn write_source_timing(
    trajectory_dir: &Path,
    has_time_axis: Option<bool>,
) -> Result<()> {
    let path = trajectory_dir.join(SOURCE_TIMING_FILE);
    let timing = SourceTiming {
        source_has_time_axis: has_time_axis,
    };
    fs::write(&path, serde_json::to_string_pretty(&timing)?)
        .map_err(|e| anyhow!("{}: {e}", path.display()))
}

/// The converting run's verdict, or None when there is none to read
fn read_source_timing(trajectory_dir: &Path) -> Option<bool> {
    let path = trajectory_dir.join(SOURCE_TIMING_FILE);
    let text = fs::read_to_string(&path).ok()?;
    match serde_json::from_str::<SourceTiming>(&text) {
        Ok(timing) => timing.source_has_time_axis,
        Err(e) => {
            debug!("{}: {e}; the source time axis is unknown", path.display());
            None
        }
    }
}

// --------------------------------------------------
/// Whether `results`, left by an earlier run, were made from `query_text`:
/// the query file written beside them then is byte-identical. Results were
/// reused on their existence alone, and read by FASTA ID (`p0`, chain `A`),
/// so after any change to the chains (a new splitter, a backfill's dry run
/// against a different input) another chain's hits were attached to this
/// one at 100% with no warning (review H3).
pub fn same_query(results: &Path, query: &Path, query_text: &str) -> bool {
    file_exists(results)
        && fs::read_to_string(query)
            .map(|text| text == query_text)
            .unwrap_or(false)
}

/// The SHA-256 of a file, as hex
pub fn sha256_of_file(path: &Path) -> Result<String> {
    let bytes = fs::read(path).map_err(|e| anyhow!("{}: {e}", path.display()))?;
    Ok(sha256_hex(&bytes))
}

/// The lower-case hex SHA-256 of `bytes`: the one place the stored hashes
/// are made (`unique_file_hash`, `import::residues_hash`, `sha256_of_file`;
/// pinned to `sha256sum` by `sha256_strings_match_sha256sum`). sha2 0.11's
/// digest no longer formats with `{:x}`, so each byte is written here.
pub fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

// --------------------------------------------------
/// Read the wrapper's `[mdrepo] source_has_time_axis=` line
///
/// Returns None when the marker is absent or unrecognised, which is the same
/// thing the wrapper means by "unknown": we could not establish that the
/// source lacked a time axis, so nothing downstream may act as though we had.
fn parse_time_axis_marker(stdout: &str) -> Option<bool> {
    const MARKER: &str = "[mdrepo] source_has_time_axis=";
    stdout
        .lines()
        .rev()
        .find_map(|line| line.trim().strip_prefix(MARKER))
        .and_then(|value| match value.trim() {
            "true" => Some(true),
            "false" => Some(false),
            _ => None,
        })
}

// --------------------------------------------------
pub fn get_duration(
    trajectories: &[ProcessedTrajectory],
    example_full_xtc: &Path,
    integration_timestep_fs: f64,
    declared_sampling_ps: Option<f64>,
    processed_dir: &Path,
) -> Result<Duration> {
    let out_file = processed_dir.join("duration.json");

    if file_exists(&out_file) {
        debug!("Duration file exists");
    } else {
        debug!("Creating duration file");

        // totaltime_ns is the SUM of every trajectory's duration in the bundle:
        // each entry is a set of dissociation replicas of differing length, so
        // the total simulated time is the sum, not just the representative
        // trajectory. sampling_frequency is a per-frame spacing (not additive),
        // so it is taken from the representative (example) trajectory.
        let mut total_duration_ps = 0.0;
        let mut sampling_frequency_ns = 0.0_f32;
        for traj in trajectories {
            // The second element is measure_trajectory's own sampling figure,
            // rounded to 3 dp in ns. Too coarse for a floor whose whole range
            // of interest is 1 to 10 ps, so the spacing is recomputed below.
            // A trajectory whose frames all record one time carries no time
            // axis either, whatever the source report said: MISATO's 16,149
            // xtcs record 0 ps in every frame (2026-12-16), and the
            // GROMACS branch reports no marker, so they arrived as unknown
            // and were refused below as having no spacing to measure. Now
            // they take the declared path. Times that only run backwards are
            // not this, and are still refused.
            let times = frame_times(&traj.full_xtc)?;
            let one_time = one_frame_time(&times);
            let time_axis = if one_time.is_some() {
                Some(false)
            } else {
                traj.source_has_time_axis
            };
            let (measured_ps, num_frames) = match one_time {
                Some(_) => (0., times.len() as f64),
                None => {
                    let (ps, _ns, n) = measure_trajectory(
                        &times,
                        &traj.full_xtc,
                        integration_timestep_fs,
                    )?;
                    (ps, n)
                }
            };

            // What was measured is only trustworthy if the source had a time
            // axis to begin with. When it did not, conversion stamped
            // cpptraj's default 1 ps/frame onto full.xtc and `measured_ns` is
            // that default wearing the costume of a measurement -- which is
            // exactly how MDR00048669 came to record 0.001 ns/frame and a
            // 5.61 ns duration, both a clean factor of ten too small, and sit
            // in the public record for a year looking authoritative.
            //
            // What comes out of the match is the frame spacing in ps, whatever
            // established it. Duration and sampling frequency are both derived
            // from it afterwards, so the floor has one number to check rather
            // than two.
            let spacing_ps = match time_axis {
                Some(false) => {
                    let declared = declared_sampling_ps.ok_or_else(|| {
                        let why = match one_time {
                            Some(t) => format!(
                                "every one of the trajectory's {num_frames} \
                                 frames records the same time ({t} ps)"
                            ),
                            None => "the source trajectory carries no time \
                                     axis. Converting anyway would record \
                                     cpptraj's default of 1 ps per frame as \
                                     though it had been measured"
                                .to_string(),
                        };
                        anyhow!(
                            "{}: {why}, and the metadata declares no \
                             `sampling_frequency_ps`, so the frame spacing \
                             cannot be established. Add \
                             `sampling_frequency_ps` to mdrepo-metadata.toml \
                             (the output frequency times the integration \
                             timestep) and re-run.",
                            traj.trajectory_file_name
                        )
                    })?;

                    debug!(
                        "{}: no source time axis; using declared \
                         {declared} ps/frame over {num_frames} frames",
                        traj.trajectory_file_name
                    );
                    declared
                }
                // True, or unknown. Unknown keeps today's behaviour on
                // purpose: it means the report could not be read, not that
                // the axis is absent, and failing on that would condemn
                // directories over a parsing gap.
                //
                // measure_trajectory returns a DURATION, so divide back out to
                // the spacing the floor is expressed in.
                _ => measured_ps / (num_frames - 1.),
            };

            let spacing_ps = resolve_sampling_ps(
                spacing_ps,
                declared_sampling_ps,
                time_axis,
                &traj.trajectory_file_name,
            )?;

            // Spacing between frames, so the span is one interval fewer than
            // the frame count.
            let duration_ps = spacing_ps * (num_frames - 1.);
            let sampling_ns = round_dp(spacing_ps / PS_PER_NS, 3) as f32;

            total_duration_ps += duration_ps;
            if traj.full_xtc == example_full_xtc {
                sampling_frequency_ns = sampling_ns;
            }
        }

        // Keep as f64: these dissociation trajectories are sub-nanosecond, so
        // truncating to an integer would floor the duration to 0. The DB column
        // (duration) is Nullable<Float8>, so a float flows through unchanged.
        let totaltime_ns = round_dp(total_duration_ps / PS_PER_NS, 2);
        let duration = Duration {
            totaltime_ns,
            sampling_frequency_ns,
        };

        // Scoped to force close of fh
        {
            let json = serde_json::to_string_pretty(&duration)?;
            let mut fh = File::create(&out_file)?;
            writeln!(&mut fh, "{json}")?;
        }

        if !file_exists(&out_file) {
            bail!(r#"Failed to create "{}""#, out_file.display());
        }
    }

    let contents = fs::read_to_string(&out_file)?;
    let duration: Duration = serde_json::from_str(&contents)?;

    Ok(duration)
}

// --------------------------------------------------
/// Reconcile a frame spacing against the sampling floor. Returns the spacing to
/// use, in ps.
///
/// Four outcomes, in the order they are tested:
///
/// 1. Below `SAMPLING_FREQUENCY_PS_MIN` -- refused outright, whatever produced
///    it. 1 ps is the absolute minimum spacing MDRepo will record, and the five
///    prod simulations that violate it all record exactly 0.
/// 2. The source had no time axis, so `spacing_ps` IS the declaration. There is
///    no measurement to corroborate it against; it stands, as it has since
///    2026-08-11.
/// 3. At or above `SAMPLING_FLOOR_PS` -- the measurement stands on its own and
///    any declaration is ignored, which is the path essentially every
///    simulation takes.
/// 4. Below the floor and measured -- the submitter must declare the same
///    value. A spacing this small is not by itself wrong, but neither is it
///    self-evidently right: a trajectory carrying no usable timing is stamped
///    with a converter's default of 1 ps per frame and the fabrication is
///    indistinguishable from the real thing. Requiring agreement means two
///    independent sources say it, which is the most that can be had.
fn resolve_sampling_ps(
    spacing_ps: f64,
    declared_ps: Option<f64>,
    source_had_time_axis: Option<bool>,
    trajectory_file_name: &str,
) -> Result<f64> {
    if spacing_ps < constants::SAMPLING_FREQUENCY_PS_MIN {
        bail!(
            "{trajectory_file_name}: the frame spacing works out to \
             {spacing_ps} ps, below the {} ps minimum. No simulation here \
             records frames closer together than that, and a value this small \
             is a fabricated or corrupt time axis rather than a real sampling \
             rate. It cannot be declared around: correct the trajectory's \
             timing, or re-upload with a file that carries it.",
            constants::SAMPLING_FREQUENCY_PS_MIN
        )
    }

    // The declared path. Nothing measured it, so there is nothing to compare
    // it with -- see get_duration's Some(false) arm, which produced this value
    // from `sampling_frequency_ps` in the first place.
    if source_had_time_axis == Some(false) {
        return Ok(spacing_ps);
    }

    if spacing_ps >= constants::SAMPLING_FLOOR_PS {
        if let Some(declared) = declared_ps {
            debug!(
                "{trajectory_file_name}: measured {spacing_ps} ps/frame is at \
                 or above the {} ps floor, so the declared \
                 sampling_frequency_ps of {declared} ps is not consulted",
                constants::SAMPLING_FLOOR_PS
            );
        }
        return Ok(spacing_ps);
    }

    let Some(declared) = declared_ps else {
        bail!(
            "{trajectory_file_name}: the frame spacing measures {spacing_ps} \
             ps, below the {} ps minimum for a value derived from the \
             trajectory. A spacing this small is usually fabricated -- a file \
             carrying no time axis of its own is stamped with a converter's \
             default of 1 ps per frame, which reads exactly like a real \
             measurement -- so it is not recorded on the trajectory's word \
             alone. If this simulation genuinely did save frames that close \
             together, declare it: add `sampling_frequency_ps = {spacing_ps}` \
             to mdrepo-metadata.toml and re-run.",
            constants::SAMPLING_FLOOR_PS
        )
    };

    if (spacing_ps - declared).abs()
        > constants::SAMPLING_AGREEMENT_TOLERANCE * declared
    {
        bail!(
            "{trajectory_file_name}: mdrepo-metadata.toml declares \
             `sampling_frequency_ps = {declared}`, but the trajectory measures \
             {spacing_ps} ps per frame. Below the {} ps floor the declaration \
             has to corroborate the file rather than overrule it, so the two \
             must agree. If the trajectory's own timing is the part that is \
             wrong -- a converter can write a placeholder time axis that \
             cannot be recovered from -- then the file needs correcting; the \
             declaration cannot stand in for it.",
            constants::SAMPLING_FLOOR_PS
        )
    }

    debug!(
        "{trajectory_file_name}: measured {spacing_ps} ps/frame is below the \
         {} ps floor and agrees with the declared {declared} ps; using the \
         declared value",
        constants::SAMPLING_FLOOR_PS
    );
    Ok(declared)
}

/// How many significant digits a frame-time gap keeps before it is counted.
/// Finer than any tolerance a caller compares against, coarse enough to absorb
/// f32 jitter in the stamps themselves.
const GAP_SIGNIFICANT_DIGITS: i32 = 4;

/// `molly --times` is a filtering mode and insists on an output path. The
/// filtered trajectory is not wanted, only the times it prints on the way.
const MOLLY_TIMES_SINK: &str = "/dev/null";

/// Every frame time (ps) of a trajectory, in file order, via `molly --times`.
///
/// `molly --info` reports only the first and last time, which is not enough --
/// see [`modal_gap_ps`] for why the whole series is needed.
fn frame_times(full_xtc: &Path) -> Result<Vec<f64>> {
    let mut cmd = Command::new("molly");
    cmd.args([
        "--times",
        full_xtc.to_string_lossy().as_ref(),
        MOLLY_TIMES_SINK,
    ]);
    debug!("Running {cmd:?}");
    let output = cmd.output()?;

    if !output.status.success() {
        bail!(
            "Command failed ({}): {cmd:?}\n{}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
    }

    parse_frame_times(str::from_utf8(&output.stdout)?, full_xtc)
}

/// Parse `molly --times` output: one frame time in ps per line.
///
/// molly writes a tab-separated row and leaves the `--steps` column out when it
/// was not asked for, so every line carries a trailing tab.
fn parse_frame_times(stdout: &str, full_xtc: &Path) -> Result<Vec<f64>> {
    let mut times = Vec::new();
    for line in stdout.lines() {
        let field = line.split('\t').next().unwrap_or_default().trim();
        if field.is_empty() {
            continue;
        }
        times.push(field.parse::<f64>().map_err(|e| {
            anyhow!(
                "Failed to parse frame time {field:?} for \"{}\": {e}",
                full_xtc.display()
            )
        })?);
    }
    Ok(times)
}

/// Bucket a gap by its leading [`GAP_SIGNIFICANT_DIGITS`] digits, as
/// (exponent, mantissa) so the key is exact integer arithmetic rather than
/// float equality.
fn gap_bucket(gap: f64) -> (i32, i64) {
    let mut exp = gap.log10().floor() as i32;
    let mut mantissa =
        (gap / 10f64.powi(exp - (GAP_SIGNIFICANT_DIGITS - 1))).round() as i64;
    // Rounding can carry the mantissa past its width (9999.6 -> 10000), which
    // would otherwise drop two all-but-identical gaps into separate buckets on
    // either side of a power of ten.
    if mantissa >= 10i64.pow(GAP_SIGNIFICANT_DIGITS as u32) {
        mantissa /= 10;
        exp += 1;
    }
    (exp, mantissa)
}

/// The most common positive gap between consecutive frame times, in ps.
///
/// Deliberately the mode, and deliberately not `(last - first) / (n - 1)`: some
/// releases ship trajectories that are concatenations of several shorter
/// segments, and the frame clock restarts at each boundary. Spanning
/// first..last then measures whichever segment happens to end the file instead
/// of the run. BioEmu's ONE-cath1 `cath1_1b43A02/run006_protein.cmprsd.xtc`
/// holds 501 frames 10000 ps apart and reports `time: 0-30000 ps`, understating
/// that file by two orders of magnitude and its 25-trajectory bundle by 39%.
/// Taking the mode over consecutive gaps and ignoring the non-positive ones
/// drops the boundaries on the floor and recovers the spacing that actually
/// holds inside a segment.
///
/// Gaps are bucketed before counting because xtc frame times are f32: at
/// multi-microsecond timestamps two nominally equal gaps can differ by a
/// fraction of a ps (the ULP at t = 2 us is 0.125), and that jitter would
/// otherwise split one spacing across neighbouring buckets. The median of the
/// winning bucket is returned, so the result is a gap the file really contains
/// rather than a rounded stand-in.
///
/// Returns `None` when no pair of frames is ordered in time, which for a
/// trajectory of two frames or more means the stamps are unusable.
fn modal_gap_ps(times: &[f64]) -> Option<f64> {
    // Insertion-ordered, so equally populated buckets resolve to the spacing
    // seen first rather than to whatever the hasher happens to surface.
    let mut order: Vec<Vec<f64>> = Vec::new();
    let mut seen: HashMap<(i32, i64), usize> = HashMap::new();
    for pair in times.windows(2) {
        let gap = pair[1] - pair[0];
        if gap <= 0. {
            continue; // a segment boundary, not a sampling interval
        }
        let slot = *seen.entry(gap_bucket(gap)).or_insert_with(|| {
            order.push(Vec::new());
            order.len() - 1
        });
        order[slot].push(gap);
    }

    let mut winner = order.into_iter().max_by_key(|gaps| gaps.len())?;
    winner.sort_by(f64::total_cmp);
    Some(winner[winner.len() / 2])
}

/// The one time every frame records, when there are two or more frames and
/// they all record the same time (MISATO: 0 ps in all 100); else None
fn one_frame_time(times: &[f64]) -> Option<f64> {
    match times {
        [first, rest @ ..] if !rest.is_empty() && rest.iter().all(|t| t == first) => {
            Some(*first)
        }
        _ => None,
    }
}

/// Measure one trajectory from its frame times (`molly --times`), returning
/// (duration_ps, sampling_frequency_ns, num_frames). Includes the 1000x
/// inflated-timestamp correction used historically.
fn measure_trajectory(
    times: &[f64],
    full_xtc: &Path,
    integration_timestep_fs: f64,
) -> Result<(f64, f32, f64)> {
    let num_frames = times.len() as f64;

    if num_frames <= 1. {
        bail!(
            "Trajectory file \"{}\" has only {num_frames} frame(s)",
            full_xtc.display()
        );
    }

    // The spacing is measured, then the span is derived from it, rather than
    // the other way round: a trajectory built by concatenating segments has no
    // single span to measure, but every segment shares one spacing.
    let sampling_ps = modal_gap_ps(times).ok_or_else(|| {
        anyhow!(
            "Trajectory file \"{}\" has {num_frames} frames but no pair of \
             them advances in time, so the frame spacing cannot be measured",
            full_xtc.display()
        )
    })?;
    let mut duration_ps = (num_frames - 1.) * sampling_ps;

    // Sanity check: compute nstxout (output steps per frame)
    // using the integration timestep from metadata.
    let nstxout = sampling_ps / (integration_timestep_fs / FS_PER_PS);

    // Only the UPPER bound is a check, and deliberately so. If nstxout is way
    // too large but dividing by 1000 fixes it, the XTC timestamps are inflated
    // by 1000x (a known issue with some MD engines).
    //
    // The 1e3 below only confirms that correction landed somewhere sensible.
    // It is NOT a floor on nstxout and must not become one: the Dissociation
    // Dynamic Database saved every 1 ps on a 1 fs timestep, which is 1,000
    // steps per frame -- sitting exactly ON 1e3, with no margin either way.
    //
    // That timestep read 2 fs / 500 steps until 2026-09-09 and was wrong;
    // measured, all 15,525 files in the 2026-09-08 delivery and all 6,664
    // imported originals declare 1 fs. So the original claim that real data
    // sits UNDER this bound does not hold -- it sits on it, and an inclusive
    // lower bound would admit the DDD rather than reject it. The bound still
    // must not be added: a margin of zero is no margin, one rounding either way
    // decides it, and this function cannot see the declaration that authorises
    // the value. Implausibly fine sampling is caught by resolve_sampling_ps
    // instead, in ps, where the declaration is in scope.
    if nstxout > 1e7 {
        let corrected_nstxout = nstxout / XTC_INFLATION_FACTOR;
        if (1e3..=1e7).contains(&corrected_nstxout) {
            debug!(
                "XTC timestamps appear inflated by 1000x \
                     (nstxout={nstxout:.0}, corrected={corrected_nstxout:.0}). \
                     Applying correction."
            );
            duration_ps /= XTC_INFLATION_FACTOR;
        } else {
            bail!(
                "XTC timestamps look wrong (nstxout={nstxout:.0}) \
                     but no clean 1000x correction found"
            );
        }
    }

    let sampling_frequency_ns =
        round_dp((duration_ps / PS_PER_NS) / (num_frames - 1.), 3) as f32;

    Ok((duration_ps, sampling_frequency_ns, num_frames))
}

// --------------------------------------------------
fn round_dp(x: f64, dp: u32) -> f64 {
    let factor = 10f64.powi(dp as i32);
    (x * factor).round() / factor
}

// --------------------------------------------------
pub fn get_file_hash(path: &Path) -> Result<String> {
    let contents = fs::read(path)?;
    let digest = Sha1::digest(&contents);
    Ok(format!("{digest:?}"))
}

// --------------------------------------------------
pub fn get_doi(doi: &str) -> Result<metadata::Paper> {
    let url = format!("https://citation.doi.org/metadata?doi={doi}");
    let resp = reqwest::blocking::get(&url)?;
    if !resp.status().is_success() {
        bail!(r#"Failed to GET "{url}" ({})""#, resp.status());
    }

    let doi_paper: DoiPaper = resp
        .json()
        .map_err(|e| anyhow!("Failed to parse DOI response ({url}): {e}"))?;

    Ok(mk_paper(doi_paper, doi))
}

// --------------------------------------------------
/// Map a Crossref/DOI record onto a `Paper`. This is the authority on how a DOI
/// becomes a publication; `utils/python/fix_pub_metadata.py`, which backfills
/// the rows the retired Python importer wrote, mirrors it.
fn mk_paper(doi_paper: DoiPaper, doi: &str) -> metadata::Paper {
    let authors = doi_paper
        .author
        .iter()
        .filter_map(DoiAuthor::display_name)
        .collect::<Vec<String>>()
        .join(", ");

    // Crossref spreads the publication date across four fields and populates
    // whichever ones it has; take the year from the first that carries a date.
    let year = [
        doi_paper.published,
        doi_paper.issued,
        doi_paper.published_print,
        doi_paper.published_online,
    ]
    .into_iter()
    .flatten()
    .find_map(|date| {
        date.date_parts
            .first()
            .and_then(|parts| parts.first().copied())
    })
    .unwrap_or(0);
    // Crossref reports volume as a string (e.g. "11", but also "11A"); keep the
    // numeric Paper.volume, falling back to 0 when it is absent or non-numeric.
    let volume = doi_paper.volume.and_then(|v| v.parse().ok()).unwrap_or(0);

    // The journal name is Crossref's `container-title` (e.g. "Scientific Data");
    // fall back to any `journal`, then the `publisher`, then "NA". Using the
    // publisher directly here previously mislabelled the journal as, e.g.,
    // "Springer Science and Business Media LLC".
    let journal = doi_paper
        .container_title
        .or(doi_paper.journal)
        .or(doi_paper.publisher)
        .unwrap_or_else(|| "NA".to_string());

    // The issue number is usually reported at the top level, but some records
    // carry it only inside `journal-issue`.
    let number = doi_paper
        .issue
        .or_else(|| doi_paper.journal_issue.and_then(|issue| issue.issue));

    // Journals that number articles rather than paginating them report an
    // `article-number` in place of a `page`.
    let pages = doi_paper.page.or(doi_paper.article_number);

    metadata::Paper {
        title: doi_paper.title,
        authors,
        journal,
        volume,
        number,
        year,
        pages,
        doi: Some(doi.to_string()),
    }
}

// --------------------------------------------------
/// A UniProt ID that will never give an entry, however often it is asked
/// for: UniProt answers 400 (not an accession, e.g. `<uniprotid>`) or 404,
/// or the entry is inactive (deleted, or demerged into others). Unlike a
/// fetch that failed, it is no reason to leave a chain for a later run.
#[derive(Debug)]
pub struct UniprotGone(pub String);

impl std::fmt::Display for UniprotGone {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for UniprotGone {}

// --------------------------------------------------
pub fn get_uniprot_entry(uniprot_id: &str) -> Result<UniprotEntry> {
    let url = format!("https://rest.uniprot.org/uniprotkb/{uniprot_id}.json");
    let resp = reqwest::blocking::get(&url)?;
    let status = resp.status();
    if status == reqwest::StatusCode::BAD_REQUEST
        || status == reqwest::StatusCode::NOT_FOUND
    {
        return Err(
            UniprotGone(format!(r#"Failed to fetch "{url}" ({status})""#)).into(),
        );
    }
    if !status.is_success() {
        bail!(r#"Failed to fetch "{url}" ({status})""#);
    }
    let fetched_at = chrono::Utc::now();

    // Kept whole for md_uniprot.response; the fields used here are read
    // from it.
    let raw: serde_json::Value = resp.json().map_err(|e| {
        anyhow!(r#"Failed to parse Uniprot response for "{uniprot_id}": {e}"#)
    })?;
    if let Some(why) = inactive_reason(&raw) {
        return Err(UniprotGone(format!(
            "UniProt entry {uniprot_id} is inactive ({why})"
        ))
        .into());
    }
    uniprot_entry_from_json(uniprot_id, raw, fetched_at)
}

/// Why UniProt no longer serves an entry, e.g. `DELETED` or `DEMERGED into
/// A0ACD6B832`; None for an active entry
fn inactive_reason(raw: &serde_json::Value) -> Option<String> {
    let entry_type = raw.get("entryType")?.as_str()?;
    if !entry_type.starts_with("Inactive") {
        return None;
    }
    let reason = raw.get("inactiveReason");
    let kind = reason
        .and_then(|r| r.get("inactiveReasonType"))
        .and_then(serde_json::Value::as_str)
        .unwrap_or("inactive");
    let into: Vec<&str> = reason
        .and_then(|r| r.get("mergeDemergeTo"))
        .and_then(serde_json::Value::as_array)
        .map(|ids| ids.iter().filter_map(serde_json::Value::as_str).collect())
        .unwrap_or_default();
    Some(if into.is_empty() {
        kind.to_string()
    } else {
        format!("{kind} into {}", into.join(", "))
    })
}

/// An entry from UniProt's JSON for it, fetched at `fetched_at`
pub fn uniprot_entry_from_json(
    uniprot_id: &str,
    raw: serde_json::Value,
    fetched_at: chrono::DateTime<chrono::Utc>,
) -> Result<UniprotEntry> {
    let uniprot: UniprotResponse =
        serde_json::from_value(raw.clone()).map_err(|e| {
            anyhow!(r#"Failed to parse Uniprot response for "{uniprot_id}": {e}"#)
        })?;

    let desc = uniprot.protein_description;
    let name = if let Some(name) = desc.recommended_name {
        name.full_name.value
    } else if let Some(name) = desc
        .submission_names
        .and_then(|names| names.into_iter().next())
    {
        name.full_name.value
    } else {
        bail!(r#"Uniprot entry for "{uniprot_id}" has no names"#)
    };

    let entry_version = raw
        .pointer("/entryAudit/entryVersion")
        .and_then(serde_json::Value::as_i64)
        .and_then(|v| i32::try_from(v).ok());

    Ok(UniprotEntry {
        uniprot_id: uniprot_id.to_string(),
        name,
        sequence: uniprot.sequence.value,
        response: Some(raw),
        entry_version,
        fetched_at: Some(fetched_at),
    })
}

// --------------------------------------------------
/// md_pdb.classification for an entry RCSB has removed (Ken, 2026-10-28)
pub const OBSOLETE_CLASSIFICATION: &str = "OBSOLETE";

// --------------------------------------------------
/// The title and classification come from RCSB; PDBe's molecules and SIFTS
/// mappings are kept whole for md_pdb (Ken, 2026-10-09). A PDBe call that
/// fails leaves its response out, and the import keeps what is stored.
///
/// An entry RCSB has removed (obsoleted) is 404 at core/entry but still
/// listed at holdings/removed, which gives its title and replacement. A
/// submission that names it still gets an md_pdb row, with that title and
/// the classification `OBSOLETE`, and the returned note says it was removed
/// (Ken, 2026-10-28: publish with the PDB ID that was used, e.g. 1JT1 ->
/// 5W90).
pub fn get_pdb_entry(pdb_id: &str) -> Result<(PdbEntry, Option<String>)> {
    let pdb_id = pdb_id.to_uppercase();
    let url = format!("https://data.rcsb.org/rest/v1/core/entry/{pdb_id}");
    let resp = reqwest::blocking::get(&url)?;
    let (title, classification, note) = if resp.status().is_success() {
        let pdb_resp: PdbResponse = resp
            .json()
            .map_err(|e| anyhow!("Failed to parse PDB response: {e}"))?;
        (
            pdb_resp.struct_.title,
            pdb_resp.struct_keywords.pdbx_keywords,
            None,
        )
    } else if resp.status() == reqwest::StatusCode::NOT_FOUND
        && let Some((title, note)) = get_removed_pdb(&pdb_id)
    {
        (title, OBSOLETE_CLASSIFICATION.to_string(), Some(note))
    } else {
        bail!("Failed to GET \"{url}\" ({})", resp.status());
    };

    let code = pdb_id.to_lowercase();
    let fetched_at = chrono::Utc::now();
    let response = get_pdbe(&format!("pdb/entry/molecules/{code}"));
    let entities_response = get_pdbe(&format!("mappings/uniprot/{code}"));
    let fetched_at =
        (response.is_some() || entities_response.is_some()).then_some(fetched_at);

    Ok((
        PdbEntry {
            pdb_id,
            title,
            classification,
            response,
            entities_response,
            fetched_at,
        },
        note,
    ))
}

/// The title of an entry RCSB has removed, and a note saying when and what
/// replaced it; None if RCSB does not list it as removed.
fn get_removed_pdb(pdb_id: &str) -> Option<(String, String)> {
    let url = format!("https://data.rcsb.org/rest/v1/holdings/removed/{pdb_id}");
    let resp = reqwest::blocking::get(&url)
        .map_err(|e| debug!(r#"Failed to GET "{url}": {e}"#))
        .ok()?;
    if !resp.status().is_success() {
        debug!(r#"Failed to GET "{url}" ({})"#, resp.status());
        return None;
    }
    let raw: serde_json::Value = resp
        .json()
        .map_err(|e| debug!(r#"Failed to parse "{url}": {e}"#))
        .ok()?;
    removed_pdb(pdb_id, &raw)
}

/// holdings/removed's title, and the note for an entry it lists
fn removed_pdb(pdb_id: &str, raw: &serde_json::Value) -> Option<(String, String)> {
    let removed = raw.get("rcsb_repository_holdings_removed")?;
    let title = removed.get("title")?.as_str()?.to_string();
    let date = removed
        .get("remove_date")
        .and_then(serde_json::Value::as_str)
        .map(|d| d.get(..10).unwrap_or(d));
    let replaced_by: Vec<&str> = removed
        .get("id_codes_replaced_by")
        .and_then(serde_json::Value::as_array)
        .map(|ids| ids.iter().filter_map(serde_json::Value::as_str).collect())
        .unwrap_or_default();
    let mut note = format!("PDB {pdb_id} was removed by RCSB");
    if let Some(date) = date {
        note.push_str(&format!(" on {date}"));
    }
    if !replaced_by.is_empty() {
        note.push_str(&format!(" (replaced by {})", replaced_by.join(", ")));
    }
    note.push_str("; linked from its removal record");
    Some((title, note))
}

/// One PDBe API response, or None (logged) when it could not be had. PDBe
/// answers 404 for an entry with nothing to report, e.g. no UniProt mapping.
fn get_pdbe(path: &str) -> Option<serde_json::Value> {
    let url = format!("https://www.ebi.ac.uk/pdbe/api/{path}");
    let resp = match reqwest::blocking::get(&url) {
        Ok(resp) => resp,
        Err(e) => {
            debug!(r#"Failed to GET "{url}": {e}"#);
            return None;
        }
    };
    if !resp.status().is_success() {
        debug!(r#"Failed to GET "{url}" ({})"#, resp.status());
        return None;
    }
    resp.json()
        .map_err(|e| debug!(r#"Failed to parse "{url}": {e}"#))
        .ok()
}

// --------------------------------------------------
/// The MD5 of every file a simulation is deposited from -- structure,
/// topology, trajectories, additional files -- sorted, so the same set of
/// files gives the same list whatever order the metadata names them in.
pub fn get_file_md5s(meta: &Meta, input_dir: &Path) -> Vec<String> {
    let mut input_files = vec![
        meta.structure_file_name.to_string(),
        meta.topology_file_name.to_string(),
    ];

    for filename in &meta.trajectory_file_names {
        input_files.push(filename.to_string());
    }

    if let Some(addl_files) = &meta.additional_files {
        for file in addl_files {
            input_files.push(file.file_name.to_string());
        }
    }

    let mut md5s: Vec<String> = input_files
        .iter()
        .filter_map(|filename| get_md5(&input_dir.join(filename)).ok())
        .collect();

    md5s.sort();
    md5s
}

/// `unique_file_hash_string`: what identifies a simulation by the files it was
/// built from, for `import` to recognise a re-upload. The SHA-256 of the
/// sorted MD5s joined with commas, as hex: 64 characters however many files
/// there are.
///
/// It was the joined MD5s themselves, 33 bytes a file. The column carries a
/// unique constraint, whose btree index Postgres caps at 2704 bytes an entry,
/// so a simulation of more than about 80 files could not be imported at all:
/// zenodo:14013285's Folding@home runs, 85 to 100 clone trajectories each,
/// failed on "index row size 3384 exceeds btree version 4 maximum 2704"
/// (2026-10-21). Every stored value was converted to the digest by hand on
/// 2026-10-22 (mdrepo-rs#43).
pub fn unique_file_hash(md5s: &[String]) -> String {
    sha256_hex(md5s.join(",").as_bytes())
}

/// A simulation's `unique_file_hash_string` from its metadata and files.
pub fn get_unique_file_hash(meta: &Meta, input_dir: &Path) -> String {
    unique_file_hash(&get_file_md5s(meta, input_dir))
}

// --------------------------------------------------
// --------------------------------------------------
fn convert_timeout() -> Result<time::Duration> {
    timeout_from_env(CONVERT_TIMEOUT_ENV, CONVERT_TIMEOUT_SECS)
}

fn helper_timeout() -> Result<time::Duration> {
    timeout_from_env(HELPER_TIMEOUT_ENV, HELPER_TIMEOUT_SECS)
}

fn timeout_from_env(name: &str, default_secs: u64) -> Result<time::Duration> {
    match env::var(name) {
        Ok(v) => v
            .parse()
            .map(time::Duration::from_secs)
            .map_err(|e| anyhow!("{name}={v:?}: {e}")),
        Err(_) => Ok(time::Duration::from_secs(default_secs)),
    }
}

// --------------------------------------------------
/// What the output checks found in one folder: its fails and warns, each
/// "<label>/<file> (<check>): <message>". Infos are dropped.
#[derive(Debug, Default, PartialEq)]
pub struct OutputCheck {
    pub fails: Vec<String>,
    pub warns: Vec<String>,
}

/// The output checks (crate::output_checks) on one folder of processed
/// files: its fails and warns, each "<label>/<file> (<check>): <message>".
/// A file that cannot be read is a failure, not an error.
pub fn check_folder(
    dir: &Path,
    source_trajectory: Option<&Path>,
    label: &str,
) -> Result<OutputCheck> {
    let findings = output_checks::run_checks(dir, None, source_trajectory)?;
    Ok(output_check_from(&findings, label))
}

/// Fails and warns of `findings`, labelled with the folder; infos dropped
pub fn output_check_from(
    findings: &[output_checks::Finding],
    label: &str,
) -> OutputCheck {
    let mut out = OutputCheck::default();
    for f in findings {
        let line = if f.file.is_empty() {
            format!("{label} ({}): {}", f.check, f.message)
        } else {
            format!("{label}/{} ({}): {}", f.file, f.check, f.message)
        };
        match f.level {
            output_checks::Level::Fail => out.fails.push(line),
            output_checks::Level::Warn => out.warns.push(line),
            output_checks::Level::Info => {}
        }
    }
    out
}

/// All the folders' warns, once each, for the submitter's warnings; or an
/// error listing every failure in every folder.
pub fn require_outputs_pass(checks: Vec<OutputCheck>) -> Result<Vec<String>> {
    let fails: Vec<String> = checks.iter().flat_map(|c| c.fails.clone()).collect();
    if !fails.is_empty() {
        bail!(
            "The processed files failed {} output check(s); nothing was \
            imported or pushed (re-run with --skip-output-checks only after \
            deciding these are acceptable):\n{}",
            fails.len(),
            fails.join("\n")
        );
    }
    let mut warns = vec![];
    for w in checks.into_iter().flat_map(|c| c.warns) {
        let w = format!("Output check: {w}");
        if !warns.contains(&w) {
            warns.push(w);
        }
    }
    Ok(warns)
}

/// The output checks over every replicate's folder, each against its own
/// source trajectory. The released files are links into the longest
/// replicate's folder and the tarballs carry all of them, so this covers
/// everything a simulation publishes.
fn check_replicate_outputs(
    input_dir: &Path,
    trajectories: &[ProcessedTrajectory],
) -> Result<Vec<String>> {
    let checks = trajectories
        .par_iter()
        .map(|t| {
            let dir = Path::new(&t.directory_name);
            let label = dir.file_name().map_or(t.directory_name.clone(), |n| {
                n.to_string_lossy().to_string()
            });
            let source = input_dir.join(&t.trajectory_file_name);
            check_folder(dir, source.is_file().then_some(source.as_path()), &label)
        })
        .collect::<Result<Vec<_>>>()?;
    let warns: usize = checks.iter().map(|c| c.warns.len()).sum();
    let fails: usize = checks.iter().map(|c| c.fails.len()).sum();
    info!(
        "Output checks: {} folder(s), {fails} failure(s), {warns} warning(s)",
        checks.len()
    );
    require_outputs_pass(checks)
}

// --------------------------------------------------
/// Run a helper script under `helper_timeout`, failing if it overruns or exits
/// non-zero. Logs its stdout like the plain `cmd.output()` calls it replaces.
fn run_helper(cmd: &mut Command, what: &str) -> Result<()> {
    let output = run_helper_output(cmd, what)?;
    if !output.status.success() {
        bail!(
            "Command failed ({}): {cmd:?}\n{}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
    }
    Ok(())
}

// --------------------------------------------------
/// [`run_helper`] up to the exit status: the output of a run that finished
/// in time, whatever its status, for a caller that reads the status itself
fn run_helper_output(cmd: &mut Command, what: &str) -> Result<std::process::Output> {
    debug!("Running {cmd:?}");
    let limit = helper_timeout()?;
    let Some(output) = output_with_timeout(cmd, limit)? else {
        bail!(
            "{what} did not finish within {}s and was killed \
            (set {HELPER_TIMEOUT_ENV} to change the limit): {cmd:?}",
            limit.as_secs()
        );
    };
    debug!("{}", String::from_utf8_lossy(&output.stdout));
    Ok(output)
}

// --------------------------------------------------
/// Run a helper given `new` arguments (mdrepo-rs#141 part 3) and, when it
/// exits 2 -- argparse's usage error, so a simulation-processing from before
/// the arguments existed -- again with `old`. Any other failure is the
/// helper's own and is returned as [`run_helper`] returns it.
///
/// `timed`: under the helper time limit, as [`run_helper`]; or not, for the
/// sampler, which never had one (it opens a whole minimal.xtc).
fn run_helper_new_or_old(
    base: impl Fn() -> Command,
    new: &[&str],
    old: &[&str],
    what: &str,
    timed: bool,
) -> Result<()> {
    let run = |cmd: &mut Command| -> Result<std::process::Output> {
        if timed {
            run_helper_output(cmd, what)
        } else {
            debug!("Running {cmd:?}");
            let output = cmd.output()?;
            debug!("{}", String::from_utf8_lossy(&output.stdout));
            Ok(output)
        }
    };
    let mut cmd = base();
    cmd.args(new);
    let mut output = run(&mut cmd)?;
    if output.status.code() == Some(2) {
        warn!(
            "{what}: the helper does not take {new:?} (simulation-processing \
             too old?); running it with {old:?}: {}",
            String::from_utf8_lossy(&output.stderr).trim()
        );
        cmd = base();
        cmd.args(old);
        output = run(&mut cmd)?;
    }
    if !output.status.success() {
        bail!(
            "Command failed ({}): {cmd:?}\n{}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
    }
    Ok(())
}

// --------------------------------------------------
/// The atom table for `get_rmsd_rmsf.py`, when `MmcifAtoms::for_dir` takes
/// the tables (they agree with the pdbs, or the pdbs cannot be read), else
/// None. The script names each RMSF residue's chain from it, and a topology
/// often states no chains (AMBER) or other names (a CHARMM psf's segments),
/// so this is a copy of minimal.atoms.tsv with the chain IDs of the mmCIF
/// and the pdbs (mdrepo-rs#192): `minimal.lettered.atoms.tsv`.
fn rmsf_table(full_pdb: &Path, min_pdb: &Path) -> Result<Option<PathBuf>> {
    let Some(dir) = min_pdb.parent() else {
        return Ok(None);
    };
    let atoms = match mmcif_writer::MmcifAtoms::for_dir(dir, full_pdb, min_pdb) {
        Ok((atoms, None)) if atoms.source == mmcif_writer::AtomSource::Table => atoms,
        _ => return Ok(None),
    };
    let chains: Vec<&str> = atoms.min.atoms.iter().map(|a| a.chain.as_str()).collect();
    let text = fs::read_to_string(dir.join("minimal.atoms.tsv"))?;
    let out = dir.join("minimal.lettered.atoms.tsv");
    fs::write(&out, crate::atoms::set_table_chains(&text, &chains)?)?;
    Ok(Some(out))
}

// --------------------------------------------------
/// `Command::output`, but giving up after `limit` and returning `None`.
///
/// The child gets a process group of its own and the whole group is stopped
/// (`stop_group`): the cpptraj wrapper treats a dead `cpptraj` as non-fatal
/// and hangs again at its next stage, so stopping only one of them never ends
/// the job. The cost is that a Ctrl-C at the terminal no longer reaches the
/// group; stop a manual run's conversion by its group id (`kill -- -<pgid>`).
fn output_with_timeout(
    cmd: &mut Command,
    limit: time::Duration,
) -> Result<Option<Output>> {
    let mut child = cmd
        .process_group(0)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()?;

    // Drain both pipes while waiting, or a chatty child blocks on a full one.
    let drain = |mut pipe: Box<dyn Read + Send>| {
        thread::spawn(move || {
            let mut buf = Vec::new();
            pipe.read_to_end(&mut buf).map(|_| buf)
        })
    };
    let stdout = drain(Box::new(child.stdout.take().expect("piped stdout")));
    let stderr = drain(Box::new(child.stderr.take().expect("piped stderr")));

    let deadline = Instant::now() + limit;
    let status = loop {
        if let Some(status) = child.try_wait()? {
            break Some(status);
        }
        if Instant::now() >= deadline {
            break None;
        }
        thread::sleep(time::Duration::from_millis(250));
    };

    let Some(status) = status else {
        stop_group(&mut child, STOP_GRACE);
        // Both readers finish once every process holding the pipes is dead.
        let _ = (stdout.join(), stderr.join());
        return Ok(None);
    };

    let collect = |h: thread::JoinHandle<std::io::Result<Vec<u8>>>| {
        h.join()
            .map_err(|_| anyhow!("pipe reader panicked"))?
            .map_err(anyhow::Error::from)
    };
    Ok(Some(Output {
        status,
        stdout: collect(stdout)?,
        stderr: collect(stderr)?,
    }))
}

/// How long a timed-out child's process group gets to exit after SIGTERM
/// before whatever is left is killed.
const STOP_GRACE: time::Duration = time::Duration::from_secs(10);

// --------------------------------------------------
/// End a timed-out child's process group: SIGTERM, then SIGKILL for anything
/// still running after `grace`.
///
/// SIGTERM first lets a process clean up after itself. Xvfb, which
/// create_preview.py starts for every thumbnail, removes its
/// `/tmp/.X<N>-lock` and socket on SIGTERM and leaves both on SIGKILL
/// (checked on md-process-2, 2026-11-16). When this sent SIGKILL alone, every
/// thumbnail killed at the helper limit left a lock, create_preview.py skips
/// a display whose lock exists, and the 101 numbers it tries (99-199) ran
/// out: on 6 Nov about 160 systems failed with "No free display number found
/// for Xvfb" (simulation-processing#33). SIGKILL still follows, which is what
/// ends a wrapper that ignores SIGTERM.
fn stop_group(child: &mut Child, grace: time::Duration) {
    // A negative pid addresses the group, whose id is the child's pid.
    let group = format!("-{}", child.id());
    let signal = |sig: &str| {
        Command::new("kill")
            .args([sig, "--", &group])
            .stderr(Stdio::null())
            .status()
            .is_ok_and(|s| s.success())
    };
    signal("-TERM");
    let deadline = Instant::now() + grace;
    while Instant::now() < deadline {
        // Reap the leader as it exits: a zombie still counts as a member,
        // and the group would never look empty.
        let _ = child.try_wait();
        if !signal("-0") {
            break;
        }
        thread::sleep(time::Duration::from_millis(100));
    }
    signal("-KILL");
    let _ = child.wait();
}

/// For tests that run simulation-processing's Python scripts: can `uv` build
/// their environment here?
///
/// `uv run` syncs the whole project before any script starts, so a dependency
/// with no wheel for this platform (RDKit on an arm64 Mac) fails every script,
/// even ones that never import it. Skip on that instead of failing, so that a
/// failure means the code is wrong, not the machine. Probed once per run.
#[cfg(test)]
pub(crate) fn python_env_builds(uv: &Path, script_dir: &Path) -> bool {
    static BUILDS: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *BUILDS.get_or_init(|| {
        Command::new(uv)
            .current_dir(script_dir)
            .args(["run", "python", "-c", "import openbabel, rdkit"])
            .output()
            .is_ok_and(|out| out.status.success())
    })
}

// --------------------------------------------------
/// An executable shell script standing in for cpptraj or uv.
///
/// Written by a child `sh`, not by this process: if a test thread here
/// held the file open for writing while another thread forked, the fork
/// would inherit that descriptor and exec'ing the script would fail with
/// "Text file busy" (ETXTBSY), at random under parallel tests.
#[cfg(test)]
pub(crate) fn fake_tool(dir: &Path, name: &str, body: &str) -> PathBuf {
    use std::io::Write;
    let path = dir.join(name);
    let mut child = Command::new("sh")
        .args(["-c", "cat > \"$1\" && chmod 755 \"$1\"", "sh"])
        .arg(&path)
        .stdin(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(format!("#!/bin/sh\n{body}\n").as_bytes())
        .unwrap();
    assert!(child.wait().unwrap().success());
    path
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two blank chains of backbone atoms 100 A apart, then a water
    fn blank_pdb(with_water: bool, second_chain: &str) -> String {
        let mut lines = vec![];
        let mut s = 0;
        for (c, names) in [(0.0, "MET ALA"), (100.0, second_chain)] {
            for (i, res) in names.split(' ').enumerate() {
                for (name, dx) in [("N", 0.0), ("CA", 1.2), ("C", 2.47)] {
                    s += 1;
                    lines.push(format!(
                        "ATOM  {s:>5} {name:<4} {res:>3}  {:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00",
                        i + 1,
                        c + 3.8 * i as f64 + dx,
                        0.0,
                        0.0
                    ));
                }
            }
        }
        if with_water {
            lines.push(format!(
                "ATOM  {:>5} O    HOH  {:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00",
                s + 1,
                9,
                300.0,
                0.0,
                0.0
            ));
        }
        lines.join("\n") + "\n"
    }

    #[test]
    fn label_chains_letters_both_files_or_neither() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let (full, min) = (dir.path().join("full.pdb"), dir.path().join("minimal.pdb"));

        // minimal.pdb = full.pdb without the water: both lettered
        fs::write(&full, blank_pdb(true, "GLY SER"))?;
        fs::write(&min, blank_pdb(false, "GLY SER"))?;
        assert!(label_chains(&full, &min)?.is_empty());
        for path in [&full, &min] {
            let labels: Vec<String> = sequence::chains_from_pdb(path)?
                .into_iter()
                .map(|c| c.label)
                .collect();
            assert_eq!(labels, ["A", "B"]);
        }
        // Run again: nothing to do
        assert!(label_chains(&full, &min)?.is_empty());

        // The chains differ: neither file is changed, and a warning
        let (f, m) = (blank_pdb(true, "GLY SER"), blank_pdb(false, "GLY TRP"));
        fs::write(&full, &f)?;
        fs::write(&min, &m)?;
        let warnings = label_chains(&full, &min)?;
        assert_eq!(warnings.len(), 1);
        assert!(warnings[0].contains("left as written"));
        assert_eq!(fs::read_to_string(&full)?, f);
        assert_eq!(fs::read_to_string(&min)?, m);
        Ok(())
    }

    // ---- chain IDs and chains from the atom tables (mdrepo-rs#141)

    /// `pdb` with each atom's chain ID set to `ids` (one per atom)
    fn with_ids(pdb: &str, ids: &[char]) -> String {
        sequence::set_chain_ids(pdb, ids).unwrap()
    }

    /// A processed trajectory's folder, as an import leaves it before the
    /// chains are lettered: full.pdb (`full`), minimal.pdb (`full` without
    /// its water, which comes last), and the atom tables and one-frame .xtc
    /// files of the same atoms. `table_chains` is each full atom's chain in
    /// the tables; `resnum` maps a pdb residue number to the table's.
    fn table_folder(
        full: &str,
        table_chains: &[&str],
        min_chains: Option<&[&str]>,
        resnum: impl Fn(i32) -> i32,
    ) -> tempfile::TempDir {
        use crate::atoms::testing::{table_text, write_xtc};
        let dir = tempfile::tempdir().unwrap();
        let min: String = full
            .lines()
            .filter(|l| !l.contains("HOH"))
            .map(|l| format!("{l}\n"))
            .collect();
        fs::write(dir.path().join("full.pdb"), full).unwrap();
        fs::write(dir.path().join("minimal.pdb"), &min).unwrap();
        let f = crate::atoms::read_pdb(full).unwrap();
        let n_min = crate::atoms::read_pdb(&min).unwrap().atoms.len();
        let min_chains = min_chains.unwrap_or(&table_chains[..n_min]);
        for (prefix, n, chains) in [
            ("full", f.atoms.len(), table_chains),
            ("minimal", n_min, min_chains),
        ] {
            let rows: Vec<_> = f.atoms[..n]
                .iter()
                .zip(chains)
                .enumerate()
                .map(|(i, (a, chain))| {
                    (
                        a.name.as_str(),
                        a.resname.as_str(),
                        resnum(a.resnum),
                        *chain,
                        "C",
                        0,
                        i + 1,
                    )
                })
                .collect();
            fs::write(
                dir.path().join(format!("{prefix}.atoms.tsv")),
                table_text(&rows),
            )
            .unwrap();
            let xyz: Vec<[f64; 3]> = f.atoms[..n].iter().map(|a| a.xyz).collect();
            write_xtc(
                &dir.path().join(format!("{prefix}.xtc")),
                &xyz,
                [[100.0, 0.0, 0.0], [0.0, 100.0, 0.0], [0.0, 0.0, 100.0]],
            );
        }
        dir
    }

    // ---- elements and ion charges from the atom tables (mdrepo-rs#141)

    /// A table folder (blank_pdb(true, "GLY SER"): 12 chain atoms, then a
    /// water) whose tables give each full atom `elements[i]` (element,
    /// formal charge)
    fn elem_folder(elements: &[(&str, i32)]) -> tempfile::TempDir {
        use crate::atoms::testing::table_text;
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("", "", ""),
            None,
            |r| r,
        );
        let f = crate::atoms::read_pdb(&blank_pdb(true, "GLY SER")).unwrap();
        for (prefix, n) in [("full", 13), ("minimal", 12)] {
            let rows: Vec<_> = f.atoms[..n]
                .iter()
                .enumerate()
                .map(|(i, a)| {
                    let (e, q) = elements[i];
                    (
                        a.name.as_str(),
                        a.resname.as_str(),
                        a.resnum,
                        "",
                        e,
                        q,
                        i + 1,
                    )
                })
                .collect();
            fs::write(
                dir.path().join(format!("{prefix}.atoms.tsv")),
                table_text(&rows),
            )
            .unwrap();
        }
        dir
    }

    fn pdb_cols(path: &Path) -> Vec<String> {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("ATOM"))
            .map(|l| format!("{l:<80}")[76..80].to_string())
            .collect()
    }

    fn twelve_and_water() -> Vec<(&'static str, i32)> {
        let mut v: Vec<(&str, i32)> = ["N", "C", "C"]
            .repeat(4)
            .into_iter()
            .map(|e| (e, 0))
            .collect();
        v.push(("O", 0));
        v
    }

    #[test]
    fn elements_in_writes_the_tables_columns_into_both_pdbs() {
        let mut e = twelve_and_water();
        e[12] = ("Na", 1); // the "water" as an ion, to see a charge
        e[1] = ("", 0); // a virtual site: no element, the pdb's columns kept
        let dir = elem_folder(&e);
        let d = dir.path();
        let (full, min) = (d.join("full.pdb"), d.join("minimal.pdb"));
        let before = fs::read_to_string(&full).unwrap();
        assert_eq!(elements_in(d, &full, &min).unwrap(), Some((12, 11)));
        let f = pdb_cols(&full);
        assert_eq!(
            (f[0].as_str(), f[1].as_str(), f[2].as_str()),
            (" N  ", "    ", " C  ")
        );
        assert_eq!(f[12], "NA1+");
        assert_eq!(
            pdb_cols(&min)[..3],
            [" N  ".to_string(), "    ".into(), " C  ".into()]
        );
        // nothing else moved
        let left = |t: &str| -> Vec<String> {
            t.lines()
                .map(|l| {
                    l.chars()
                        .take(76)
                        .collect::<String>()
                        .trim_end()
                        .to_string()
                })
                .collect()
        };
        assert_eq!(left(&fs::read_to_string(&full).unwrap()), left(&before));
        // run again: nothing more to change
        assert_eq!(elements_in(d, &full, &min).unwrap(), Some((0, 0)));
    }

    #[test]
    fn elements_in_without_tables_writes_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let d = dir.path();
        fs::write(d.join("full.pdb"), blank_pdb(true, "GLY SER")).unwrap();
        fs::write(d.join("minimal.pdb"), blank_pdb(false, "GLY SER")).unwrap();
        let before = fs::read_to_string(d.join("full.pdb")).unwrap();
        assert_eq!(
            elements_in(d, &d.join("full.pdb"), &d.join("minimal.pdb")).unwrap(),
            None
        );
        assert_eq!(fs::read_to_string(d.join("full.pdb")).unwrap(), before);
    }

    #[test]
    fn elements_in_with_disagreeing_tables_writes_nothing() {
        let dir = elem_folder(&twelve_and_water());
        let d = dir.path();
        // the pdb's second atom renamed: the tables no longer agree
        let full = d.join("full.pdb");
        let text = fs::read_to_string(&full)
            .unwrap()
            .replacen("CA   MET", "CB   MET", 1);
        fs::write(&full, &text).unwrap();
        assert_eq!(elements_in(d, &full, &d.join("minimal.pdb")).unwrap(), None);
        assert_eq!(fs::read_to_string(&full).unwrap(), text);
    }

    // ---- extract_bonds.py's atoms (simulation-processing#88)

    #[test]
    fn extract_bonds_args_for_either_input() {
        let p = Path::new;
        let srcs = vec![PathBuf::from("a.psf"), PathBuf::from("b.tpr")];
        let pdb = extract_bonds_args(
            p("eb.py"),
            BondAtoms::Pdb(p("full.pdb")),
            p("b.tsv"),
            p("b.json"),
            Some(p("full.hydrogens.tsv")),
            &srcs,
        );
        assert_eq!(
            pdb,
            [
                "run",
                "eb.py",
                "--pdb",
                "full.pdb",
                "--out",
                "b.tsv",
                "--summary",
                "b.json",
                "--hydrogens",
                "full.hydrogens.tsv",
                "--topology",
                "a.psf",
                "b.tpr"
            ]
        );
        let tables = extract_bonds_args(
            p("eb.py"),
            BondAtoms::Tables {
                atoms: p("full.atoms.tsv"),
                xtc: p("full.xtc"),
            },
            p("b.tsv"),
            p("b.json"),
            None,
            &[],
        );
        assert_eq!(
            tables,
            [
                "run",
                "eb.py",
                "--atoms",
                "full.atoms.tsv",
                "--xtc",
                "full.xtc",
                "--out",
                "b.tsv",
                "--summary",
                "b.json",
                "--topology"
            ]
        );
    }

    /// A stand-in for `uv run extract_bonds.py ...` in `dir`: logs each
    /// call's arguments to `dir/calls`, one line per call, and writes one
    /// bond and a summary that says where the atoms came from. `old`:
    /// refuses --atoms, as extract_bonds.py did before
    /// simulation-processing#88. Returns (uv, script_dir).
    fn fake_uv(dir: &Path, old: bool) -> (PathBuf, PathBuf) {
        let script_dir = dir.join("sp");
        fs::create_dir_all(&script_dir).unwrap();
        fs::write(script_dir.join("extract_bonds.py"), "").unwrap();
        let refuse = if old {
            r#"case " $* " in *" --atoms "*) echo "error: unrecognized arguments: --atoms" >&2; exit 2;; esac"#
        } else {
            ""
        };
        let uv = fake_tool(
            dir,
            "uv",
            &format!(
                r#"echo "$*" >> {calls}
{refuse}
from=full.pdb
while [ $# -gt 0 ]; do
  case "$1" in
    --out) out=$2; shift;;
    --summary) sum=$2; shift;;
    --atoms) from="full.atoms.tsv + full.xtc";;
  esac
  shift
done
printf '1\t2\n' > "$out"
printf '{{"source": "guessed", "source_file": null, "atoms_from": "%s", "warnings": []}}' "$from" > "$sum"
"#,
                calls = dir.join("calls").display()
            ),
        );
        (uv, script_dir)
    }

    /// standard_psfs in a table folder (or one without tables) with a
    /// fake uv: the calls it made and full.psf's text
    fn psfs_with(tables: bool, old: bool) -> (Vec<String>, String) {
        let dir = if tables {
            table_folder(
                &blank_pdb(true, "GLY SER"),
                &per_atom("", "", ""),
                None,
                |r| r,
            )
        } else {
            let d = tempfile::tempdir().unwrap();
            fs::write(d.path().join("full.pdb"), blank_pdb(true, "GLY SER")).unwrap();
            fs::write(d.path().join("minimal.pdb"), blank_pdb(false, "GLY SER"))
                .unwrap();
            d
        };
        let d = dir.path();
        let input = d.join("input");
        fs::create_dir_all(&input).unwrap();
        let (uv, sp) = fake_uv(d, old);
        let ((full_psf, min_psf), notes) = standard_psfs(
            &input,
            &sp,
            &uv,
            d,
            &d.join("full.pdb"),
            &d.join("minimal.pdb"),
        )
        .unwrap();
        assert!(notes.is_empty() && min_psf.is_file());
        let calls = fs::read_to_string(d.join("calls"))
            .unwrap()
            .lines()
            .map(str::to_string)
            .collect();
        (calls, fs::read_to_string(full_psf).unwrap())
    }

    /// A fake uv for create_preview.py: records each call in `calls`;
    /// `mode` "new" writes "drawn from <structure>" to --out-file; "old"
    /// refuses --format with argparse's exit 2, as the script did before
    /// mmCIF, and else writes as "new"; "empty" writes an empty file;
    /// "none" exits 0 writing nothing; "fail" exits 1
    fn fake_preview_uv(dir: &Path, mode: &str) -> (PathBuf, PathBuf) {
        let script_dir = dir.join("sp");
        fs::create_dir_all(&script_dir).unwrap();
        let uv = fake_tool(
            dir,
            "uv",
            &format!(
                r#"echo "$*" >> {calls}
mode={mode}
case " $* " in *" --format "*)
  if [ $mode = old ]; then echo "error: unrecognized arguments: --format mmcif" >&2; exit 2; fi;;
esac
if [ $mode = fail ]; then echo "render attempt 4/4 failed: boom" >&2; exit 1; fi
while [ $# -gt 0 ]; do
  case "$1" in
    --structure) structure=$2; shift;;
    --out-file) out=$2; shift;;
  esac
  shift
done
case $mode in
  none) ;;
  empty) : > "$out";;
  *) printf 'drawn from %s' "$structure" > "$out";;
esac
"#,
                calls = dir.join("calls").display()
            ),
        );
        (uv, script_dir)
    }

    /// A folder with a thumbnail drawn from minimal.pdb, minimal.mmcif and
    /// sampled.xtc; returns it and the three paths
    fn redraw_folder() -> (tempfile::TempDir, PathBuf, PathBuf, PathBuf) {
        let dir = tempfile::tempdir().unwrap();
        let d = dir.path();
        let (thumb, mmcif, xtc) = (
            d.join("thumbnail.png"),
            d.join("minimal.mmcif"),
            d.join("sampled.xtc"),
        );
        fs::write(&thumb, "drawn from minimal.pdb").unwrap();
        fs::write(&mmcif, "data_x\n").unwrap();
        fs::write(&xtc, "xtc").unwrap();
        (dir, thumb, mmcif, xtc)
    }

    #[test]
    fn thumbnail_from_mmcif_replaces_the_pdb_one() {
        let (dir, thumb, mmcif, xtc) = redraw_folder();
        let d = dir.path();
        let (uv, sp) = fake_preview_uv(d, "new");
        thumbnail_from_mmcif(&thumb, &xtc, &mmcif, &sp, &uv).unwrap();
        assert_eq!(
            fs::read_to_string(&thumb).unwrap(),
            format!("drawn from {}", mmcif.display())
        );
        assert!(!d.join(THUMBNAIL_REDRAW).exists());
        let calls = calls(d);
        assert_eq!(calls.len(), 1);
        let call = &calls[0];
        assert!(call.contains(&format!("--structure {}", mmcif.display())));
        assert!(call.contains(&format!("--trajectory {}", xtc.display())));
        assert!(call.contains(" --format mmcif"));
        assert!(call.contains(&format!(
            "--out-file {}",
            d.join(THUMBNAIL_REDRAW).display()
        )));
        assert!(call.contains("create_preview.py"));
    }

    #[test]
    fn thumbnail_from_mmcif_with_an_old_script_keeps_the_pdb_one() {
        let (dir, thumb, mmcif, xtc) = redraw_folder();
        let d = dir.path();
        let (uv, sp) = fake_preview_uv(d, "old");
        let e = thumbnail_from_mmcif(&thumb, &xtc, &mmcif, &sp, &uv).unwrap_err();
        assert!(
            e.to_string().contains("unrecognized arguments: --format"),
            "{e}"
        );
        assert_eq!(
            fs::read_to_string(&thumb).unwrap(),
            "drawn from minimal.pdb"
        );
        assert!(!d.join(THUMBNAIL_REDRAW).exists());
        // once: an old script is not asked again the old way
        assert_eq!(calls(d).len(), 1);
    }

    #[test]
    fn thumbnail_from_mmcif_failures_keep_the_pdb_one() {
        for (mode, why) in [
            ("fail", "boom"),
            ("none", "Failed to create"),
            // file_exists takes an empty file for none
            ("empty", "Failed to create"),
        ] {
            let (dir, thumb, mmcif, xtc) = redraw_folder();
            let d = dir.path();
            let (uv, sp) = fake_preview_uv(d, mode);
            let e = thumbnail_from_mmcif(&thumb, &xtc, &mmcif, &sp, &uv).unwrap_err();
            assert!(e.to_string().contains(why), "{mode}: {e}");
            assert_eq!(
                fs::read_to_string(&thumb).unwrap(),
                "drawn from minimal.pdb",
                "{mode}"
            );
            assert!(!d.join(THUMBNAIL_REDRAW).exists(), "{mode}");
        }
    }

    #[test]
    fn thumbnail_from_mmcif_without_the_mmcif_runs_nothing() {
        let (dir, thumb, mmcif, xtc) = redraw_folder();
        let d = dir.path();
        fs::remove_file(&mmcif).unwrap();
        let (uv, sp) = fake_preview_uv(d, "new");
        let e = thumbnail_from_mmcif(&thumb, &xtc, &mmcif, &sp, &uv).unwrap_err();
        assert!(e.to_string().contains("minimal.mmcif"), "{e}");
        assert!(calls(d).is_empty());
        assert_eq!(
            fs::read_to_string(&thumb).unwrap(),
            "drawn from minimal.pdb"
        );
    }

    #[test]
    fn thumbnail_from_mmcif_overwrites_a_leftover_redraw() {
        let (dir, thumb, mmcif, xtc) = redraw_folder();
        let d = dir.path();
        fs::write(d.join(THUMBNAIL_REDRAW), "from a run that died").unwrap();
        // a script that writes nothing must not leave the leftover to be
        // taken as its picture
        let (uv, sp) = fake_preview_uv(d, "none");
        assert!(thumbnail_from_mmcif(&thumb, &xtc, &mmcif, &sp, &uv).is_err());
        assert_eq!(
            fs::read_to_string(&thumb).unwrap(),
            "drawn from minimal.pdb"
        );
        assert!(!d.join(THUMBNAIL_REDRAW).exists());
    }

    #[test]
    fn thumbnail_from_mmcif_through_a_symlink_keeps_the_link() {
        // the processed folder links to the thumbnail; the push follows it
        let (dir, thumb, mmcif, xtc) = redraw_folder();
        let d = dir.path();
        let processed = d.join("processed");
        fs::create_dir_all(&processed).unwrap();
        std::os::unix::fs::symlink(&thumb, processed.join("thumbnail.png")).unwrap();
        let (uv, sp) = fake_preview_uv(d, "new");
        thumbnail_from_mmcif(&thumb, &xtc, &mmcif, &sp, &uv).unwrap();
        assert_eq!(
            fs::read_to_string(processed.join("thumbnail.png")).unwrap(),
            format!("drawn from {}", mmcif.display())
        );
    }

    #[test]
    fn make_thumbnail_does_not_name_a_format() {
        // the first thumbnail, from minimal.pdb, works with any script
        let (dir, thumb, _, xtc) = redraw_folder();
        let d = dir.path();
        fs::remove_file(&thumb).unwrap();
        let pdb = d.join("minimal.pdb");
        fs::write(&pdb, "END\n").unwrap();
        let (uv, sp) = fake_preview_uv(d, "old");
        make_thumbnail(&thumb, &xtc, &pdb, None, &sp, &uv).unwrap();
        assert_eq!(
            fs::read_to_string(&thumb).unwrap(),
            format!("drawn from {}", pdb.display())
        );
        let calls = calls(d);
        assert_eq!(calls.len(), 1);
        assert!(!calls[0].contains("--format"));
    }

    #[test]
    fn make_thumbnail_keeps_one_already_there() {
        let (dir, thumb, _, xtc) = redraw_folder();
        let d = dir.path();
        let (uv, sp) = fake_preview_uv(d, "new");
        make_thumbnail(&thumb, &xtc, &d.join("minimal.pdb"), None, &sp, &uv).unwrap();
        assert_eq!(
            fs::read_to_string(&thumb).unwrap(),
            "drawn from minimal.pdb"
        );
        assert!(calls(d).is_empty());
    }

    #[test]
    fn missing_outputs_error_puts_stderr_before_a_short_stdout() {
        // MDR00022148: ~4,000 lines of cpptraj, the reason in 3 stderr lines
        let stdout: String =
            (1..=3970).map(|i| format!("cpptraj line {i}\n")).collect();
        let stderr = "[!] Coordinate file atom count (1) doesn't match topology (294)\n\
            [!] Could not generate full.gro: 'Atom' object has no attribute 'xx'\n\
            [!] Could not generate minimal.gro: 'Atom' object has no attribute 'xx'\n";
        let missing = vec!["full.gro".to_string(), "minimal.gro".to_string()];
        let e = missing_outputs_error(&missing, "\"uv\" \"run\"", &stdout, stderr);
        let lines: Vec<&str> = e.lines().collect();
        assert_eq!(
            lines[0],
            "Command succeeded but failed to create full.gro, minimal.gro: \"uv\" \"run\""
        );
        assert_eq!(lines[1], "stderr:");
        assert!(lines[2].contains("atom count (1)"));
        assert!(lines[4].contains("minimal.gro"));
        assert_eq!(lines[5], "stdout:");
        assert_eq!(lines[6], "[3930 earlier lines not shown]");
        assert_eq!(lines[7], "cpptraj line 3931");
        assert_eq!(*lines.last().unwrap(), "cpptraj line 3970");
        assert_eq!(lines.len(), 7 + 40);
    }

    #[test]
    fn missing_outputs_error_with_empty_streams() {
        let e = missing_outputs_error(&["full.gro".to_string()], "cmd", "", "");
        assert_eq!(
            e,
            "Command succeeded but failed to create full.gro: cmd\nstderr:\n\nstdout:\n"
        );
    }

    #[test]
    fn last_lines_keeps_short_text_whole() {
        assert_eq!(last_lines("a\nb\nc\n", 3), "a\nb\nc");
        assert_eq!(last_lines("a\nb", 40), "a\nb");
        assert_eq!(last_lines("", 40), "");
        assert_eq!(last_lines("\n\n\n", 2), "");
    }

    #[test]
    fn last_lines_says_how_many_it_left_out() {
        let text: String = (1..=4000).map(|i| format!("line {i}\n")).collect();
        let got = last_lines(&text, 40);
        let lines: Vec<&str> = got.lines().collect();
        assert_eq!(lines.len(), 41);
        assert_eq!(lines[0], "[3960 earlier lines not shown]");
        assert_eq!(lines[1], "line 3961");
        assert_eq!(lines[40], "line 4000");
        assert_eq!(last_lines("a\nb\nc", 2), "[1 earlier line not shown]\nb\nc");
    }

    #[test]
    fn last_lines_does_not_count_trailing_blank_lines() {
        assert_eq!(
            last_lines("a\nb\nc\n\n\n", 2),
            "[1 earlier line not shown]\nb\nc"
        );
    }

    #[test]
    fn last_lines_keeps_utf8_whole() {
        assert_eq!(
            last_lines("Å\nβ\n→ done", 2),
            "[1 earlier line not shown]\nβ\n→ done"
        );
    }

    /// A fake uv for get_rmsd_rmsf.py and sample_trajectory.py: records
    /// each call in `calls`; `mode` "old" refuses --atoms and a missing
    /// --structure with argparse's exit 2, "fail" exits 1 (a real failure)
    fn fake_script_uv(dir: &Path, mode: &str) -> (PathBuf, PathBuf) {
        let script_dir = dir.join("sp");
        fs::create_dir_all(&script_dir).unwrap();
        let uv = fake_tool(
            dir,
            "uv",
            &format!(
                r#"echo "$*" >> {calls}
mode={mode}
case " $* " in *" --structure "*) structure=1;; esac
case " $* " in *" --atoms "*) atoms=1;; esac
if [ $mode = old ] && {{ [ -n "$atoms" ] || [ -z "$structure" ]; }}; then
  echo "usage: error: the following arguments are required: -s/--structure" >&2; exit 2
fi
if [ $mode = fail ]; then echo "Trajectory RMSF val 900 greater than 500" >&2; exit 1; fi
while [ $# -gt 0 ]; do
  case "$1" in
    --out-file) printf '{{"rmsd": [0.0, 1.0], "rmsf": [0.5]}}' > "$2"; shift;;
    --outfile) printf 'xtc' > "$2"; shift;;
  esac
  shift
done
"#,
                calls = dir.join("calls").display()
            ),
        );
        (uv, script_dir)
    }

    fn calls(dir: &Path) -> Vec<String> {
        fs::read_to_string(dir.join("calls"))
            .unwrap_or_default()
            .lines()
            .map(str::to_string)
            .collect()
    }

    /// A folder whose tables MmcifAtoms::for_dir takes, or (tables false)
    /// the same pdbs alone
    fn script_folder(tables: bool) -> tempfile::TempDir {
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("", "", ""),
            None,
            |r| r,
        );
        if !tables {
            for f in ["full.atoms.tsv", "minimal.atoms.tsv"] {
                fs::remove_file(dir.path().join(f)).unwrap();
            }
        }
        dir
    }

    fn rmsd_in(dir: &Path, mode: &str) -> Result<RmsdRmsf> {
        let (uv, sp) = fake_script_uv(dir, mode);
        get_rmsd_rmsf(
            &dir.join("full.pdb"),
            &dir.join("minimal.pdb"),
            &dir.join("minimal.xtc"),
            dir,
            &sp,
            &uv,
        )
    }

    #[test]
    fn rmsd_reads_the_minimal_table_when_the_tables_are_taken() {
        let dir = script_folder(true);
        rmsd_in(dir.path(), "new").unwrap();
        let c = calls(dir.path());
        assert_eq!(c.len(), 1, "{c:?}");
        assert!(
            c[0].contains("--atoms") && c[0].contains("minimal.lettered.atoms.tsv"),
            "{c:?}"
        );
        assert!(
            !c[0].contains("--structure") && !c[0].contains(".pdb"),
            "{c:?}"
        );
        assert!(c[0].contains("minimal.xtc"));
    }

    /// Each atom's chain in the table the RMSF script is given, or None
    /// when it is given the pdb
    fn rmsf_chains(dir: &Path) -> Option<Vec<String>> {
        let table = rmsf_table(&dir.join("full.pdb"), &dir.join("minimal.pdb"));
        let text = fs::read_to_string(table.unwrap()?).unwrap();
        let rows = crate::atoms::read_table(&text).unwrap().rows;
        Some(rows.into_iter().map(|r| r.chain).collect())
    }

    /// Letter the folder's pdbs as an import does before the RMSF, and
    /// return minimal.pdb's chain for each atom
    fn letter_pdbs(dir: &Path) -> Vec<String> {
        let (full, min) = (dir.join("full.pdb"), dir.join("minimal.pdb"));
        label_chains_in(dir, &full, &min).unwrap();
        let text = fs::read_to_string(&min).unwrap();
        let atoms = crate::atoms::read_pdb(&text).unwrap().atoms;
        atoms.into_iter().map(|a| a.chain).collect()
    }

    /// mdrepo-rs#192: an AMBER topology names no chains
    #[test]
    fn rmsf_gets_the_pdbs_letters_for_a_topology_without_chains() {
        let dir = script_folder(true);
        let before = fs::read(dir.path().join("minimal.atoms.tsv")).unwrap();
        let pdb = letter_pdbs(dir.path());
        assert_eq!(pdb, [["A"; 6], ["B"; 6]].concat());
        assert_eq!(rmsf_chains(dir.path()).unwrap(), pdb);
        // The table itself is what the topology states
        let after = fs::read(dir.path().join("minimal.atoms.tsv")).unwrap();
        assert_eq!(before, after);
    }

    /// A CHARMM psf's segments are not the pdbs' chain IDs
    #[test]
    fn rmsf_gets_the_pdbs_letters_for_a_topology_with_segments() {
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("PROA", "PROB", "WAT"),
            None,
            |r| r,
        );
        let pdb = letter_pdbs(dir.path());
        assert!(pdb.iter().all(|c| c.len() == 1), "{pdb:?}");
        assert_ne!(pdb[0], pdb[6]);
        assert_eq!(rmsf_chains(dir.path()).unwrap(), pdb);
    }

    /// Set-aside pdbs (#141) are not lettered: the letters are the mmCIF's
    #[test]
    fn rmsf_gets_letters_when_the_pdbs_are_set_aside() {
        let dir = script_folder(true);
        for f in ["full.pdb", "minimal.pdb"] {
            fs::remove_file(dir.path().join(f)).unwrap();
        }
        assert_eq!(
            rmsf_chains(dir.path()).unwrap(),
            [["A"; 6], ["B"; 6]].concat()
        );
    }

    #[test]
    fn rmsf_gets_no_table_when_the_tables_are_not_taken() {
        let dir = script_folder(false);
        assert_eq!(rmsf_chains(dir.path()), None);
        // There, but not a table
        let dir = script_folder(true);
        fs::write(dir.path().join("minimal.atoms.tsv"), "junk\n").unwrap();
        assert_eq!(rmsf_chains(dir.path()), None);
        assert!(!dir.path().join("minimal.lettered.atoms.tsv").exists());
    }

    #[test]
    fn rmsd_reads_the_pdb_without_tables() {
        let dir = script_folder(false);
        rmsd_in(dir.path(), "new").unwrap();
        let c = calls(dir.path());
        assert_eq!(c.len(), 1);
        assert!(c[0].contains("--structure") && c[0].contains("minimal.pdb"));
        assert!(!c[0].contains("--atoms"));
    }

    /// An `rmsd_rmsf.json` already in `dir` is read, not remade: mode
    /// "fail" would refuse any run of the script
    fn rmsd_from_json(json: &str) -> (Result<RmsdRmsf>, Vec<String>) {
        let dir = script_folder(true);
        fs::write(dir.path().join("rmsd_rmsf.json"), json).unwrap();
        let vals = rmsd_in(dir.path(), "fail");
        (vals, calls(dir.path()))
    }

    #[test]
    fn rmsf_residues_are_read_with_the_values() {
        let (vals, c) = rmsd_from_json(
            r#"{"rmsd": [0.0, 1.0], "rmsf": [0.5, 0.6],
                "rmsf_residues": {"chains": ["A", "B"], "numbers": [3, 1],
                "insertion_codes": ["", "A"], "names": ["ALA", "GLY"]}}"#,
        );
        assert!(c.is_empty(), "{c:?}");
        let res = vals.unwrap().rmsf_residues.unwrap();
        assert_eq!(res.chains, ["A", "B"]);
        assert_eq!(res.numbers, [3, 1]);
        assert_eq!(res.insertion_codes, ["", "A"]);
        assert_eq!(res.names, ["ALA", "GLY"]);
    }

    #[test]
    fn an_rmsd_rmsf_json_from_before_169_has_no_residues() {
        let (vals, _) = rmsd_from_json(r#"{"rmsd": [0.0], "rmsf": [0.5]}"#);
        let vals = vals.unwrap();
        assert_eq!(vals.rmsf, [0.5]);
        assert_eq!(vals.rmsf_residues, None);
    }

    #[test]
    fn rmsf_residues_that_do_not_line_up_are_dropped() {
        // Every list one short, then just one list one short
        for residues in [
            r#"{"chains": ["A"], "numbers": [1], "insertion_codes": [""],
                "names": ["ALA"]}"#,
            r#"{"chains": ["A", "A"], "numbers": [1, 2],
                "insertion_codes": [""], "names": ["ALA", "GLY"]}"#,
        ] {
            let (vals, _) = rmsd_from_json(&format!(
                r#"{{"rmsd": [0.0], "rmsf": [0.5, 0.6],
                    "rmsf_residues": {residues}}}"#
            ));
            let vals = vals.unwrap();
            assert_eq!(vals.rmsf, [0.5, 0.6], "values are kept");
            assert_eq!(vals.rmsf_residues, None, "{residues}");
        }
    }

    #[test]
    fn an_unknown_key_in_rmsf_residues_is_refused() {
        let (vals, _) = rmsd_from_json(
            r#"{"rmsd": [0.0], "rmsf": [0.5], "rmsf_residues": {"chains":
                ["A"], "numbers": [1], "insertion_codes": [""], "names":
                ["ALA"], "segids": ["X"]}}"#,
        );
        assert!(vals.unwrap_err().to_string().contains("segids"));
    }

    #[test]
    fn rmsf_residues_fit_only_when_every_list_matches() {
        use crate::types::RmsfResidues;
        let r = RmsfResidues {
            chains: vec!["A".into(); 2],
            numbers: vec![1, 2],
            insertion_codes: vec![String::new(); 2],
            names: vec!["ALA".into(); 2],
        };
        assert!(r.fits(2));
        assert!(!r.fits(1) && !r.fits(3));
        assert!(RmsfResidues::default().fits(0));
        assert!(
            !RmsfResidues {
                numbers: vec![1],
                ..r
            }
            .fits(2)
        );
    }

    #[test]
    fn an_older_rmsd_script_is_run_again_with_the_pdb() {
        let dir = script_folder(true);
        let vals = rmsd_in(dir.path(), "old").unwrap();
        let c = calls(dir.path());
        assert_eq!(c.len(), 2, "{c:?}");
        assert!(c[0].contains("--atoms"));
        assert!(c[1].contains("--structure") && c[1].contains("minimal.pdb"));
        assert!(!c[1].contains("--atoms"));
        assert_eq!(vals.rmsf.len(), 1);
    }

    #[test]
    fn a_real_rmsd_failure_is_not_retried() {
        // the ceiling's refusal (exit 1) is the answer, not an old script
        let dir = script_folder(true);
        let err = rmsd_in(dir.path(), "fail").unwrap_err().to_string();
        assert!(err.contains("greater than 500"), "{err}");
        assert_eq!(calls(dir.path()).len(), 1);
        assert!(!dir.path().join("rmsd_rmsf.json").exists());
    }

    fn sample_in(dir: &Path, mode: &str) -> Result<()> {
        let (uv, sp) = fake_script_uv(dir, mode);
        sample_trajectory(
            &dir.join("minimal.xtc"),
            &dir.join("minimal.pdb"),
            &dir.join("sampled.xtc"),
            &sp,
            &uv,
        )
    }

    #[test]
    fn sampling_passes_no_structure() {
        let dir = script_folder(false);
        sample_in(dir.path(), "new").unwrap();
        let c = calls(dir.path());
        assert_eq!(c.len(), 1);
        assert!(
            !c[0].contains("--structure") && !c[0].contains(".pdb"),
            "{c:?}"
        );
        assert!(dir.path().join("sampled.xtc").is_file());
    }

    #[test]
    fn an_older_sampler_gets_the_pdb() {
        let dir = script_folder(false);
        sample_in(dir.path(), "old").unwrap();
        let c = calls(dir.path());
        assert_eq!(c.len(), 2, "{c:?}");
        assert!(c[1].contains("--structure") && c[1].contains("minimal.pdb"));
    }

    #[test]
    fn a_real_sampling_failure_is_not_retried() {
        let dir = script_folder(false);
        assert!(sample_in(dir.path(), "fail").is_err());
        assert_eq!(calls(dir.path()).len(), 1);
    }

    #[test]
    fn coarse_grained_counts_protein_atoms_against_residues() {
        use crate::atoms::read_pdb;
        let atom = |i: usize,
                    name: &str,
                    res: &str,
                    chain: &str,
                    num: i32,
                    icode: &str| {
            format!(
                "ATOM  {i:>5} {name:<4} {res:>3} {chain}{num:>4}{icode:1}   {:>8.3}{:>8.3}{:>8.3}  1.00  0.00           C\n",
                i as f64, 0.0, 0.0
            )
        };
        let s = |lines: &[String]| read_pdb(&lines.concat()).unwrap();
        // all-atom: 3 atoms per residue
        let aa: Vec<_> = (1..=2)
            .flat_map(|r| ["N", "CA", "C"].map(|n| (n, r)))
            .enumerate()
            .map(|(i, (n, r))| atom(i + 1, n, "ALA", "A", r, ""))
            .collect();
        assert!(!coarse_grained(&s(&aa)));
        // one bead per residue
        let cg: Vec<_> = (1..=3)
            .map(|r| atom(r as usize, "CA", "GLY", "A", r, ""))
            .collect();
        assert!(coarse_grained(&s(&cg)));
        // no protein at all counts, as on the pdb
        assert!(coarse_grained(&s(&[atom(1, "NA", "NA", "A", 1, "")])));
        // insertion codes and chains make residues of their own
        let ic = vec![
            atom(1, "CA", "ALA", "A", 1, ""),
            atom(2, "CA", "ALA", "A", 1, "A"),
            atom(3, "CA", "ALA", "B", 1, ""),
        ];
        assert!(coarse_grained(&s(&ic)));
        // a non-standard residue is not protein, by pdbrust's own list
        let ns = vec![
            atom(1, "CA", "ALA", "A", 1, ""),
            atom(2, "C1", "LIG", "A", 2, ""),
            atom(3, "C2", "LIG", "A", 2, ""),
        ];
        assert!(coarse_grained(&s(&ns)));
    }

    #[test]
    fn the_coarse_grained_check_agrees_with_or_without_tables() {
        for tables in [true, false] {
            let dir = script_folder(tables);
            let d = dir.path();
            assert!(
                !check_coarse_grained(&d.join("full.pdb"), &d.join("minimal.pdb"))
                    .unwrap()
            );
        }
    }

    #[test]
    fn with_tables_extract_bonds_reads_the_tables() {
        let (calls, psf) = psfs_with(true, false);
        assert_eq!(calls.len(), 1);
        assert!(calls[0].contains("--atoms") && calls[0].contains("full.atoms.tsv"));
        assert!(calls[0].contains("--xtc") && calls[0].contains("full.xtc"));
        assert!(!calls[0].contains("--pdb"));
        assert!(
            psf.contains("* Bonds guessed from full.xtc's distances"),
            "{psf}"
        );
        assert!(psf.contains("         1 !NBOND"));
    }

    #[test]
    fn an_extract_bonds_that_refuses_the_tables_runs_again_on_full_pdb() {
        let (calls, psf) = psfs_with(true, true);
        assert_eq!(calls.len(), 2);
        assert!(calls[0].contains("--atoms"));
        assert!(calls[1].contains("--pdb") && !calls[1].contains("--atoms"));
        assert!(
            psf.contains("* Bonds guessed from full.pdb's distances"),
            "{psf}"
        );
    }

    #[test]
    fn without_tables_extract_bonds_reads_full_pdb() {
        let (calls, psf) = psfs_with(false, false);
        assert_eq!(calls.len(), 1);
        assert!(calls[0].contains("--pdb") && !calls[0].contains("--atoms"));
        assert!(psf.contains("* Bonds guessed from full.pdb's distances"));
    }

    fn label_in(dir: &Path) -> Result<Vec<String>> {
        label_chains_in(dir, &dir.join("full.pdb"), &dir.join("minimal.pdb"))
    }

    /// Each atom's chain ID in a pdb ('' for blank)
    fn pdb_ids(path: &Path) -> Vec<String> {
        crate::atoms::read_pdb(&fs::read_to_string(path).unwrap())
            .unwrap()
            .atoms
            .into_iter()
            .map(|a| a.chain)
            .collect()
    }

    fn chain_labels(dir: &Path) -> Vec<String> {
        structure_chains(dir, &dir.join("full.pdb"), &dir.join("minimal.pdb"))
            .unwrap()
            .into_iter()
            .map(|c| c.label)
            .collect()
    }

    /// blank_pdb(true, "GLY SER"): 6 atoms of chain 1, 6 of chain 2, a water
    fn per_atom(
        first: &'static str,
        second: &'static str,
        water: &'static str,
    ) -> Vec<&'static str> {
        let mut v = vec![first; 6];
        v.extend([second; 6]);
        v.push(water);
        v
    }

    #[test]
    fn label_chains_in_without_tables_is_label_chains() -> Result<()> {
        let dir = tempfile::tempdir()?;
        fs::write(dir.path().join("full.pdb"), blank_pdb(true, "GLY SER"))?;
        fs::write(dir.path().join("minimal.pdb"), blank_pdb(false, "GLY SER"))?;
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(
            pdb_ids(&dir.path().join("full.pdb")),
            per_atom("A", "B", "")
        );
        assert_eq!(chain_labels(dir.path()), ["A", "B"]);
        Ok(())
    }

    #[test]
    fn a_topology_s_own_chain_letters_are_kept() -> Result<()> {
        // gmx wrote blank chains; the .tpr's pdb2gmx chains are G and H
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("G", "H", ""),
            None,
            |n| n,
        );
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(
            pdb_ids(&dir.path().join("full.pdb")),
            per_atom("G", "H", "")
        );
        assert_eq!(
            pdb_ids(&dir.path().join("minimal.pdb")),
            per_atom("G", "H", "")[..12]
        );
        assert_eq!(chain_labels(dir.path()), ["G", "H"]);
        // the mmCIF's chains are the same
        let (atoms, why) = mmcif_writer::MmcifAtoms::for_dir(
            dir.path(),
            &dir.path().join("full.pdb"),
            &dir.path().join("minimal.pdb"),
        )?;
        assert_eq!((atoms.source, why), (mmcif_writer::AtomSource::Table, None));
        let ids: Vec<&str> =
            atoms.full.atoms.iter().map(|a| a.chain.as_str()).collect();
        assert_eq!(ids, per_atom("G", "H", ""));
        Ok(())
    }

    #[test]
    fn a_topology_s_letter_replaces_the_one_gmx_wrote() -> Result<()> {
        // full.pdb already lettered A (MDR00002320); the .tpr says B
        let pdb = with_ids(&blank_pdb(true, "GLY SER"), &per_atom_chars('A', 'C', ' '));
        let dir = table_folder(&pdb, &per_atom("B", "C", ""), None, |n| n);
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(
            pdb_ids(&dir.path().join("full.pdb")),
            per_atom("B", "C", "")
        );
        assert_eq!(chain_labels(dir.path()), ["B", "C"]);
        Ok(())
    }

    fn per_atom_chars(first: char, second: char, water: char) -> Vec<char> {
        let mut v = vec![first; 6];
        v.extend([second; 6]);
        v.push(water);
        v
    }

    #[test]
    fn blank_table_chains_are_lettered_as_label_chains_would() -> Result<()> {
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("", "", ""),
            None,
            |n| n,
        );
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(
            pdb_ids(&dir.path().join("full.pdb")),
            per_atom("A", "B", "")
        );
        assert_eq!(chain_labels(dir.path()), ["A", "B"]);
        Ok(())
    }

    #[test]
    fn an_atom_outside_the_chains_keeps_the_pdb_s_id() -> Result<()> {
        // gmx wrote the water (as for a ligand) in its own chain W, which
        // the .tpr does not state
        let pdb = with_ids(&blank_pdb(true, "GLY SER"), &per_atom_chars(' ', ' ', 'W'));
        let dir = table_folder(&pdb, &per_atom("", "", ""), None, |n| n);
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(
            pdb_ids(&dir.path().join("full.pdb")),
            per_atom("A", "B", "W")
        );
        Ok(())
    }

    #[test]
    fn an_outside_id_that_is_now_a_chain_s_is_blanked() -> Result<()> {
        // the water was written as B, which the topology's second chain is
        let pdb = with_ids(&blank_pdb(true, "GLY SER"), &per_atom_chars(' ', ' ', 'B'));
        let dir = table_folder(&pdb, &per_atom("A", "B", ""), None, |n| n);
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(
            pdb_ids(&dir.path().join("full.pdb")),
            per_atom("A", "B", "")
        );
        Ok(())
    }

    #[test]
    fn tables_that_disagree_leave_it_to_label_chains() -> Result<()> {
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("G", "H", ""),
            None,
            |n| n + 1,
        );
        assert!(
            table_chain_ids(
                dir.path(),
                &dir.path().join("full.pdb"),
                &dir.path().join("minimal.pdb")
            )
            .unwrap_err()
            .contains("full:")
        );
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(
            pdb_ids(&dir.path().join("full.pdb")),
            per_atom("A", "B", "")
        );
        assert_eq!(chain_labels(dir.path()), ["A", "B"]);
        Ok(())
    }

    #[test]
    fn unreadable_tables_leave_it_to_label_chains() -> Result<()> {
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("G", "H", ""),
            None,
            |n| n,
        );
        fs::write(dir.path().join("full.atoms.tsv"), "not a table\n")?;
        let why = table_chain_ids(
            dir.path(),
            &dir.path().join("full.pdb"),
            &dir.path().join("minimal.pdb"),
        )
        .unwrap_err();
        assert!(why.contains("could not be read"), "{why}");
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(
            pdb_ids(&dir.path().join("full.pdb")),
            per_atom("A", "B", "")
        );
        Ok(())
    }

    #[test]
    fn tables_whose_chains_differ_leave_it_to_label_chains() -> Result<()> {
        let min = per_atom("G", "J", "");
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("G", "H", ""),
            Some(&min[..12]),
            |n| n,
        );
        let why = table_chain_ids(
            dir.path(),
            &dir.path().join("full.pdb"),
            &dir.path().join("minimal.pdb"),
        )
        .unwrap_err();
        assert!(why.contains("differ between full and minimal"), "{why}");
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(
            pdb_ids(&dir.path().join("full.pdb")),
            per_atom("A", "B", "")
        );
        Ok(())
    }

    #[test]
    fn only_one_table_is_no_tables() -> Result<()> {
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("G", "H", ""),
            None,
            |n| n,
        );
        fs::remove_file(dir.path().join("minimal.atoms.tsv"))?;
        assert_eq!(
            table_chain_ids(
                dir.path(),
                &dir.path().join("full.pdb"),
                &dir.path().join("minimal.pdb")
            ),
            Ok(None)
        );
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(
            pdb_ids(&dir.path().join("full.pdb")),
            per_atom("A", "B", "")
        );
        Ok(())
    }

    #[test]
    fn label_chains_in_twice_changes_nothing_more() -> Result<()> {
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("G", "H", ""),
            None,
            |n| n,
        );
        label_in(dir.path())?;
        let (f, m) = (
            fs::read_to_string(dir.path().join("full.pdb"))?,
            fs::read_to_string(dir.path().join("minimal.pdb"))?,
        );
        assert!(label_in(dir.path())?.is_empty());
        assert_eq!(fs::read_to_string(dir.path().join("full.pdb"))?, f);
        assert_eq!(fs::read_to_string(dir.path().join("minimal.pdb"))?, m);
        Ok(())
    }

    #[test]
    fn chains_from_the_tables_keep_numbers_past_9999() -> Result<()> {
        // full.pdb wraps 10,001 to 1; the table does not
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("", "", ""),
            None,
            |n| n + 10_000,
        );
        label_in(dir.path())?;
        let chains = structure_chains(
            dir.path(),
            &dir.path().join("full.pdb"),
            &dir.path().join("minimal.pdb"),
        )?;
        let ends: Vec<_> = chains
            .iter()
            .map(|c| (c.first_residue, c.last_residue))
            .collect();
        assert_eq!(ends, [(10_001, 10_002), (10_001, 10_002)]);
        let from_pdb: Vec<_> = sequence::chains_from_pdb(&dir.path().join("full.pdb"))?
            .iter()
            .map(|c| (c.first_residue, c.last_residue))
            .collect();
        assert_eq!(from_pdb, [(1, 2), (1, 2)]);
        // otherwise the same chains
        assert_eq!(
            chains.iter().map(|c| &c.sequence).collect::<Vec<_>>(),
            ["MA", "GS"]
        );
        Ok(())
    }

    #[test]
    fn chains_without_tables_are_full_pdb_s() -> Result<()> {
        let dir = tempfile::tempdir()?;
        fs::write(dir.path().join("full.pdb"), blank_pdb(true, "GLY SER"))?;
        fs::write(dir.path().join("minimal.pdb"), blank_pdb(false, "GLY SER"))?;
        let chains = structure_chains(
            dir.path(),
            &dir.path().join("full.pdb"),
            &dir.path().join("minimal.pdb"),
        )?;
        assert_eq!(
            chains,
            sequence::chains_from_pdb(&dir.path().join("full.pdb"))?
        );
        Ok(())
    }

    #[test]
    fn chains_from_disagreeing_tables_are_full_pdb_s() -> Result<()> {
        let dir = table_folder(
            &blank_pdb(true, "GLY SER"),
            &per_atom("G", "H", ""),
            None,
            |n| n + 1,
        );
        let chains = structure_chains(
            dir.path(),
            &dir.path().join("full.pdb"),
            &dir.path().join("minimal.pdb"),
        )?;
        assert_eq!(
            chains,
            sequence::chains_from_pdb(&dir.path().join("full.pdb"))?
        );
        Ok(())
    }

    #[test]
    fn inactive_reason_of_deleted_and_demerged_entries() {
        let deleted = serde_json::json!({
            "entryType": "Inactive",
            "inactiveReason": {"inactiveReasonType": "DELETED"}
        });
        assert_eq!(inactive_reason(&deleted).as_deref(), Some("DELETED"));
        let demerged = serde_json::json!({
            "entryType": "Inactive",
            "inactiveReason": {
                "inactiveReasonType": "DEMERGED",
                "mergeDemergeTo": ["A0ACD6B832"]
            }
        });
        assert_eq!(
            inactive_reason(&demerged).as_deref(),
            Some("DEMERGED into A0ACD6B832")
        );
        let active = serde_json::json!({"entryType": "UniProtKB unreviewed (TrEMBL)"});
        assert_eq!(inactive_reason(&active), None);
    }

    #[test]
    fn removed_pdb_gives_title_and_note() {
        let raw = serde_json::json!({
            "rcsb_repository_holdings_removed": {
                "id_codes_replaced_by": ["5W90"],
                "remove_date": "2025-01-15T00:00:00.000+00:00",
                "title": "FEZ-1 metallo-beta-lactamase from Legionella gormanii modelled with D-captopril"
            }
        });
        let (title, note) = removed_pdb("1JT1", &raw).unwrap();
        assert_eq!(
            title,
            "FEZ-1 metallo-beta-lactamase from Legionella gormanii modelled with D-captopril"
        );
        assert_eq!(
            note,
            "PDB 1JT1 was removed by RCSB on 2025-01-15 (replaced by 5W90); \
             linked from its removal record"
        );
    }

    #[test]
    fn removed_pdb_without_date_or_replacement() {
        let raw = serde_json::json!({
            "rcsb_repository_holdings_removed": { "title": "T" }
        });
        let (title, note) = removed_pdb("9XYZ", &raw).unwrap();
        assert_eq!(title, "T");
        assert_eq!(
            note,
            "PDB 9XYZ was removed by RCSB; linked from its removal record"
        );
    }

    #[test]
    fn removed_pdb_needs_a_title() {
        assert!(removed_pdb("1ABC", &serde_json::json!({})).is_none());
        let raw = serde_json::json!({ "rcsb_repository_holdings_removed": {} });
        assert!(removed_pdb("1ABC", &raw).is_none());
    }
    use libmdrepo::metadata::Meta;
    use std::io::Write;
    use tempfile::{NamedTempFile, tempdir};

    /// The header GROMACS' `trjconv` writes on every `minimal.pdb`, plus a
    /// numbered REMARK with no text. Both once aborted the parse, which is why
    /// this module used to copy PDB files through a temp file with every
    /// REMARK line dropped before handing them to pdbrust.
    const TRJCONV_HEADER: &str = "\
TITLE     Generic title t=   0.00000 step= 0
REMARK    THIS IS A SIMULATION BOX
REMARK   2
CRYST1  100.700  100.700  100.700 109.47 109.47 109.47 P 1           1
";

    /// One ATOM line per (name, residue_seq), in the fixed columns pdbrust
    /// reads. `wrap_in_model` writes the MODEL/ENDMDL pair that `trjconv`
    /// emits; files converted from other formats have no models.
    fn trjconv_pdb(atoms: &[(&str, i32)], wrap_in_model: bool) -> String {
        let mut out = TRJCONV_HEADER.to_string();
        if wrap_in_model {
            out.push_str("MODEL        1\n");
        }
        for (index, (name, residue_seq)) in atoms.iter().enumerate() {
            let serial = index + 1;
            out.push_str(&format!(
                "ATOM  {serial:>5} {name:<4} ALA A{residue_seq:>4}    \
                 {:>8.3}{:>8.3}{:>8.3}  1.00  0.00           C\n",
                serial as f64, 0.0, 0.0
            ));
        }
        if wrap_in_model {
            out.push_str("ENDMDL\n");
        }
        out.push_str("END\n");
        out
    }

    /// Writes `minimal.pdb` and `full.pdb` from the same atoms, the pair
    /// `check_coarse_grained` is given.
    fn write_pdb_pair(
        dir: &Path,
        atoms: &[(&str, i32)],
        wrap_in_model: bool,
    ) -> anyhow::Result<(PathBuf, PathBuf)> {
        let text = trjconv_pdb(atoms, wrap_in_model);
        let full_pdb = dir.join("full.pdb");
        let min_pdb = dir.join("minimal.pdb");
        fs::write(&full_pdb, &text)?;
        fs::write(&min_pdb, &text)?;
        Ok((full_pdb, min_pdb))
    }

    /// The atom names of a PDB file, read from the columns they live in
    /// (13-16) rather than matched anywhere in the line -- a bead named "A"
    /// and the chain ID "A" are otherwise easy to confuse.
    fn atom_names(pdb: &str) -> Vec<String> {
        pdb.lines()
            .filter(|line| line.starts_with("ATOM") || line.starts_with("HETATM"))
            .filter_map(|line| line.get(12..16))
            .map(|name| name.trim().to_string())
            .collect()
    }

    // An all-atom model: several atoms share a residue, so atoms outnumber
    // residues. The REMARK lines in the header are the real subject here --
    // pdbrust 0.7.0 refused the whole file over them, 0.7.1 reads them.
    #[test]
    fn coarse_grained_check_reads_a_trjconv_header() -> anyhow::Result<()> {
        let dir = tempdir()?;
        let atoms = [("N", 1), ("CA", 1), ("C", 1), ("N", 2), ("CA", 2), ("C", 2)];
        let (full_pdb, min_pdb) = write_pdb_pair(dir.path(), &atoms, true)?;

        assert!(!check_coarse_grained(&full_pdb, &min_pdb)?);
        Ok(())
    }

    // One bead per residue is the coarse-grained signature, and when every
    // bead is named "A" both files are rewritten with "CA" so the viewers
    // downstream can find the backbone.
    #[test]
    fn coarse_grained_beads_named_a_are_renamed_ca() -> anyhow::Result<()> {
        let dir = tempdir()?;
        let atoms = [("A", 1), ("A", 2), ("A", 3)];
        let (full_pdb, min_pdb) = write_pdb_pair(dir.path(), &atoms, false)?;

        assert!(check_coarse_grained(&full_pdb, &min_pdb)?);

        for (path, backup) in
            [(&min_pdb, "minimal_orig.pdb"), (&full_pdb, "full_orig.pdb")]
        {
            let rewritten = fs::read_to_string(path)?;
            assert_eq!(
                atom_names(&rewritten),
                vec!["CA"; atoms.len()],
                "{} kept its \"A\" names:\n{rewritten}",
                path.display()
            );
            assert!(dir.path().join(backup).exists(), "{backup} was not kept");
        }
        Ok(())
    }

    // The rename used to go out through pdbrust's writer, which emits only the
    // records it models: a round trip drops CRYST1 and TER and rewrites
    // "END   " as "END", all without a word. CRYST1 is the only place a PDB
    // records the periodic box, so losing it loses the unit cell for good.
    // Nothing has been lost in production -- the coarse-grained simulations we
    // have are vacuum runs with no CRYST1 to drop -- and this is the guard
    // against the first one that arrives with a box.
    #[test]
    fn rename_keeps_every_record_it_was_not_asked_to_change() -> anyhow::Result<()> {
        let dir = tempdir()?;
        let original = "\
TITLE     Generic title t=   0.00000 step= 0
REMARK    THIS IS A SIMULATION BOX
REMARK   2
CRYST1  100.700  100.700  100.700 109.47 109.47 109.47 P 1           1
ATOM      1 A    ALA A   1       0.000   0.000   0.000  1.00  0.00           C
ATOM      2 A    ALA A   2       0.000   0.000   0.000  1.00  0.00           C
ATOM      3 A    ALA A   3       0.000   0.000   0.000  1.00  0.00           C
TER       4      ALA A   3
END   
";
        let full_pdb = dir.path().join("full.pdb");
        let min_pdb = dir.path().join("minimal.pdb");
        fs::write(&full_pdb, original)?;
        fs::write(&min_pdb, original)?;

        assert!(check_coarse_grained(&full_pdb, &min_pdb)?);

        let rewritten = fs::read_to_string(&min_pdb)?;
        assert_eq!(atom_names(&rewritten), vec!["CA"; 3], "{rewritten}");

        // Every line that is not an ATOM record survives byte for byte --
        // CRYST1 and TER included, and END keeps its trailing spaces.
        let kept: Vec<&str> = rewritten
            .lines()
            .filter(|l| !l.starts_with("ATOM"))
            .collect();
        let expected: Vec<&str> = original
            .lines()
            .filter(|l| !l.starts_with("ATOM"))
            .collect();
        assert_eq!(kept, expected, "a record was altered or dropped");

        // And the ATOM lines change only in columns 13-16.
        for (before, after) in original
            .lines()
            .filter(|l| l.starts_with("ATOM"))
            .zip(rewritten.lines().filter(|l| l.starts_with("ATOM")))
        {
            assert_eq!(&before[..12], &after[..12], "columns 1-12 changed");
            assert_eq!(&before[16..], &after[16..], "columns 17+ changed");
            assert_eq!(&after[12..16], " CA ", "name column is not \" CA \"");
        }

        assert_eq!(rewritten.len(), original.len(), "length changed");
        Ok(())
    }

    // A serial outside the rename set, a record that only looks like an atom,
    // and a line too short to hold a name are all left exactly as they were.
    #[test]
    fn rename_bead_leaves_lines_it_was_not_asked_about() {
        let serials: HashSet<i32> = [1].into_iter().collect();
        let atom = "ATOM      1 A    ALA A   1       0.000   0.000   0.000  1.00";
        let other = "ATOM      2 A    ALA A   2       0.000   0.000   0.000  1.00";

        assert_eq!(
            rename_bead_to_ca(atom, &serials).as_deref(),
            Some("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00")
        );
        assert_eq!(rename_bead_to_ca(other, &serials), None, "wrong serial");
        assert_eq!(rename_bead_to_ca("END   ", &serials), None, "not an atom");
        assert_eq!(rename_bead_to_ca("CRYST1  100.700", &serials), None);
        assert_eq!(rename_bead_to_ca("ATOM      1", &serials), None, "short");
    }

    // Beads already named "CA" are coarse-grained too, and nothing is rewritten.
    #[test]
    fn coarse_grained_beads_named_ca_are_left_alone() -> anyhow::Result<()> {
        let dir = tempdir()?;
        let atoms = [("CA", 1), ("CA", 2), ("CA", 3)];
        let (full_pdb, min_pdb) = write_pdb_pair(dir.path(), &atoms, false)?;
        let before = fs::read_to_string(&min_pdb)?;

        assert!(check_coarse_grained(&full_pdb, &min_pdb)?);
        assert_eq!(
            fs::read_to_string(&min_pdb)?,
            before,
            "minimal.pdb was rewritten"
        );
        assert!(
            !dir.path().join("minimal_orig.pdb").exists(),
            "a backup was made for a file that needed no change"
        );
        Ok(())
    }

    /// The pdb and xtc of one prefix must hold the same atoms, with no .gro
    /// to say so
    #[test]
    fn a_converted_pair_must_have_one_atom_count() {
        let dir = tempdir().unwrap();
        let d = |f: &str| dir.path().join(f);
        let line = "ATOM      1  CA  GLY A   1       1.000   2.000   3.000\n";
        let xyz = [[1.0, 2.0, 3.0]; 12];
        crate::atoms::testing::write_xtc(&d("full.xtc"), &xyz, [[0.0; 3]; 3]);

        // the first model only, as every reader takes it
        let model = |n: usize| format!("MODEL        1\n{}ENDMDL\n", line.repeat(n));
        for text in [line.repeat(12), model(12).repeat(2)] {
            fs::write(d("full.pdb"), text).unwrap();
            same_atom_count(&d("full.pdb"), &d("full.xtc")).unwrap();
        }

        fs::write(d("full.pdb"), line.repeat(11)).unwrap();
        let e = same_atom_count(&d("full.pdb"), &d("full.xtc"))
            .unwrap_err()
            .to_string();
        assert!(
            e.contains("full.pdb has 11 atoms and full.xtc has 12"),
            "{e}"
        );

        // unreadable is an error, not a pass
        fs::write(d("full.xtc"), "not an xtc").unwrap();
        assert!(same_atom_count(&d("full.pdb"), &d("full.xtc")).is_err());
        fs::write(d("full.xtc"), "").unwrap();
        fs::write(d("full.pdb"), "END\n").unwrap();
        assert!(same_atom_count(&d("full.pdb"), &d("full.xtc")).is_err());
    }

    // The same rename, on the file shape `trjconv` actually writes: the atoms
    // sit inside a MODEL. The rename used to reach only the `structure.atoms`
    // copies while the writer emitted the `model.atoms` ones, so the original
    // was moved aside to `_orig.pdb` and replaced by a file whose beads were
    // all still named "A".
    #[test]
    fn coarse_grained_rename_reaches_atoms_inside_a_model() -> anyhow::Result<()> {
        let dir = tempdir()?;
        let atoms = [("A", 1), ("A", 2), ("A", 3)];
        let (full_pdb, min_pdb) = write_pdb_pair(dir.path(), &atoms, true)?;

        assert!(check_coarse_grained(&full_pdb, &min_pdb)?);

        let rewritten = fs::read_to_string(&min_pdb)?;
        let names = atom_names(&rewritten);
        assert_eq!(
            names,
            vec!["CA"; atoms.len()],
            "not every bead was renamed:\n{rewritten}"
        );
        Ok(())
    }

    /// "topology" is the standard .psf, registered only when it was written.
    #[test]
    fn processed_file_types_put_the_psf_under_topology() -> Result<()> {
        let dir = tempdir()?;
        let rep = dir.path().join("rep_1");
        fs::create_dir_all(&rep)?;
        for name in [
            "full.gro",
            "full.pdb",
            "full.xtc",
            "minimal.gro",
            "minimal.pdb",
            "minimal.xtc",
            "sampled.xtc",
            "thumbnail.png",
            "full.psf",
            "minimal.psf",
        ] {
            fs::write(rep.join(name), name)?;
        }
        let types = |traj: &ProcessedTrajectory| -> Result<Vec<(String, String)>> {
            Ok(collect_processed_files(dir.path(), traj, &[])?
                .into_iter()
                .map(|f| (f.file_type, f.name))
                .filter(|(t, _)| t.contains("topology"))
                .collect())
        };

        let mut traj = fake_trajectory(&rep, "run.xtc");
        assert!(types(&traj)?.is_empty());

        traj.full_psf = Some(rep.join("full.psf"));
        traj.min_psf = Some(rep.join("minimal.psf"));
        let got = types(&traj)?;
        assert!(
            got.contains(&("Processed topology".to_string(), "full.psf".to_string()))
        );
        assert!(
            got.contains(&("Minimal topology".to_string(), "minimal.psf".to_string()))
        );
        Ok(())
    }

    /// The .gro files are in the replicate's directory, but not in the list
    /// of processed files, so they get no md_processed_file row, no iRODS
    /// copy and no link in the processed directory
    #[test]
    fn gro_files_are_not_published() -> Result<()> {
        let dir = tempdir()?;
        let rep = dir.path().join("rep_1");
        fs::create_dir_all(&rep)?;
        for name in [
            "full.gro",
            "full.pdb",
            "full.xtc",
            "minimal.gro",
            "minimal.pdb",
            "minimal.xtc",
            "sampled.xtc",
            "thumbnail.png",
        ] {
            fs::write(rep.join(name), name)?;
        }
        let traj = fake_trajectory(&rep, "run.xtc");
        let files = collect_processed_files(dir.path(), &traj, &[])?;
        let names: Vec<&str> = files.iter().map(|f| f.name.as_str()).collect();
        assert_eq!(
            names,
            [
                "full.pdb",
                "full.xtc",
                "minimal.pdb",
                "minimal.xtc",
                "sampled.xtc",
                "thumbnail.png"
            ]
        );
        assert!(files.iter().all(|f| !f.file_type.contains("GRO")));
        assert!(!dir.path().join("full.gro").exists());
        assert!(!dir.path().join("minimal.gro").exists());
        assert!(rep.join("full.gro").exists(), "still in the work directory");
        Ok(())
    }

    /// mdrepo-rs#141: mol_id.py reads the working mmCIF, whether or not the
    /// pdbs were set aside
    #[test]
    fn ligands_are_found_in_the_mmcif() {
        let rep = Path::new("/x/rep_1");
        let mut traj = fake_trajectory(rep, "run.xtc");
        traj.min_mmcif = Some(rep.join("minimal.mmcif"));
        assert_eq!(ligand_structure(&traj), rep.join("minimal.mmcif"));
        traj.pdbs_unpublished = Some("too wide".into());
        assert_eq!(ligand_structure(&traj), rep.join("minimal.mmcif"));
    }

    /// Without a working mmCIF from this run, minimal.pdb: a minimal.mmcif
    /// left in the directory by an earlier run is not read
    #[test]
    fn ligands_are_found_in_the_pdb_when_no_mmcif_was_written() -> Result<()> {
        let dir = tempdir()?;
        fs::write(dir.path().join("minimal.mmcif"), "data_old")?;
        let traj = fake_trajectory(dir.path(), "run.xtc");
        assert_eq!(traj.min_mmcif, None);
        assert_eq!(ligand_structure(&traj), dir.path().join("minimal.pdb"));
        Ok(())
    }

    /// `mol_id.py` is given the structure it is asked to read, and a result
    /// kept from minimal.pdb is not reused for the mmCIF
    #[test]
    #[cfg(unix)]
    fn inferred_ligands_come_from_the_structure_given() -> Result<()> {
        use std::os::unix::fs::PermissionsExt;
        let dir = tempdir()?;
        let d = dir.path();
        fs::write(d.join("mol_id.py"), "print(1)")?;
        let (pdb, mmcif) = (d.join("minimal.pdb"), d.join("minimal.mmcif"));
        fs::write(&pdb, "ATOM")?;
        fs::write(&mmcif, "data_x")?;
        // Stands for uv: `uv run mol_id.py both STRUCTURE --outfile OUT`
        let uv = d.join("uv");
        fs::write(
            &uv,
            "#!/bin/sh\necho \"$4\" >> asked.txt\necho '[]' > \"$6\"\n",
        )?;
        fs::set_permissions(&uv, fs::Permissions::from_mode(0o755))?;

        for structure in [&pdb, &mmcif, &mmcif] {
            get_inferred_ligands(structure, d, d, &uv)?;
        }
        let asked = fs::read_to_string(d.join("asked.txt"))?;
        let want = [&pdb, &mmcif].map(|p| p.display().to_string());
        assert_eq!(
            asked.lines().collect::<Vec<_>>(),
            want,
            "the third is reused"
        );
        Ok(())
    }

    /// mdrepo-rs#141: set-aside pdbs are not listed, so they get no
    /// md_processed_file row and are not copied to iRODS or the media host
    #[test]
    fn set_aside_pdbs_are_not_published() -> Result<()> {
        let dir = tempdir()?;
        let rep = dir.path().join("rep_1");
        fs::create_dir_all(&rep)?;
        for name in [
            "full.gro",
            "full.xtc",
            "minimal.gro",
            "minimal.xtc",
            "sampled.xtc",
            "thumbnail.png",
        ] {
            fs::write(rep.join(name), name)?;
        }
        let mut traj = fake_trajectory(&rep, "run.xtc");
        // listed, the missing pdbs would be an error
        assert!(collect_processed_files(dir.path(), &traj, &[]).is_err());
        traj.pdbs_unpublished = Some("too wide".into());
        let names: Vec<String> = collect_processed_files(dir.path(), &traj, &[])?
            .into_iter()
            .map(|f| f.name)
            .collect();
        assert_eq!(
            names,
            ["full.xtc", "minimal.xtc", "sampled.xtc", "thumbnail.png"]
        );
        assert!(!dir.path().join("full.pdb").exists(), "no link left");
        Ok(())
    }

    /// A `ProcessedTrajectory` whose files all sit in `rep_dir`, which is how
    /// `process_trajectory` builds the real ones.
    fn fake_trajectory(rep_dir: &Path, file_name: &str) -> ProcessedTrajectory {
        ProcessedTrajectory {
            full_pdb: rep_dir.join("full.pdb"),
            full_psf: None,
            min_psf: None,
            full_xtc: rep_dir.join("full.xtc"),
            min_pdb: rep_dir.join("minimal.pdb"),
            min_mmcif: None,
            min_xtc: rep_dir.join("minimal.xtc"),
            sampled_xtc: rep_dir.join("sampled.xtc"),
            thumbnail_png: rep_dir.join("thumbnail.png"),
            full_xtc_size: 1024,
            trajectory_file_name: file_name.to_string(),
            trajectory_file_stem: file_name
                .rsplit_once('.')
                .map_or(file_name, |(stem, _)| stem)
                .to_string(),
            directory_name: rep_dir.to_string_lossy().to_string(),
            source_has_time_axis: Some(true),
            is_coarse_grained: false,
            pdbs_unpublished: None,
            warnings: vec![],
        }
    }

    /// Seed a replicate directory with the cached result the real script
    /// would have written, so the check can be exercised without invoking it.
    fn seed_rmsd_rmsf(rep_dir: &Path, rmsd: f64, rmsf: f64) -> anyhow::Result<()> {
        fs::create_dir_all(rep_dir)?;
        fs::write(
            rep_dir.join("rmsd_rmsf.json"),
            format!(r#"{{"rmsd":[{rmsd}],"rmsf":[{rmsf}]}}"#),
        )?;
        Ok(())
    }

    // Every replicate is measured, and the example's numbers are the ones the
    // import payload gets. The distinct per-replicate values are the point:
    // a single shared `rmsd_rmsf.json` would hand the first replicate's
    // numbers back for all three and never look at the other two.
    #[test]
    fn rmsd_rmsf_reads_each_replicate_and_returns_the_example() -> anyhow::Result<()> {
        let dir = tempdir()?;
        let processed = dir.path();

        let trajectories: Vec<_> =
            [("rep_1", "a.nc"), ("rep_2", "b.nc"), ("rep_3", "c.nc")]
                .iter()
                .enumerate()
                .map(|(i, (rep, name))| {
                    let rep_dir = processed.join(rep);
                    seed_rmsd_rmsf(&rep_dir, i as f64, 10.0 + i as f64)?;
                    Ok(fake_trajectory(&rep_dir, name))
                })
                .collect::<anyhow::Result<_>>()?;

        // The example is the LAST processed trajectory in the real pipeline.
        let example = trajectories.last().unwrap();
        let vals = get_all_rmsd_rmsf(
            example,
            &trajectories,
            Path::new("/nonexistent/script/dir"),
            Path::new("/nonexistent/uv"),
        )?;

        assert_eq!(vals.rmsd, vec![2.0]);
        assert_eq!(vals.rmsf, vec![12.0]);

        Ok(())
    }

    // A replicate with no cached result and no way to produce one must fail
    // the simulation rather than be quietly skipped -- the whole reason the
    // check now walks all of them.
    #[test]
    fn rmsd_rmsf_fails_when_a_replicate_cannot_be_measured() -> anyhow::Result<()> {
        let dir = tempdir()?;
        let processed = dir.path();

        let rep1 = processed.join("rep_1");
        seed_rmsd_rmsf(&rep1, 1.0, 11.0)?;
        let rep2 = processed.join("rep_2");
        fs::create_dir_all(&rep2)?;

        let trajectories = vec![
            fake_trajectory(&rep1, "a.nc"),
            fake_trajectory(&rep2, "b.nc"),
        ];
        let example = &trajectories[0];

        let err = get_all_rmsd_rmsf(
            example,
            &trajectories,
            Path::new("/nonexistent/script/dir"),
            Path::new("/nonexistent/uv"),
        )
        .unwrap_err()
        .to_string();

        assert!(
            err.contains("b.nc"),
            "error should name the replicate: {err}"
        );

        Ok(())
    }

    // The example has to be one of the trajectories that were measured; if it
    // is not, returning any other replicate's numbers would be a lie.
    #[test]
    fn rmsd_rmsf_fails_when_the_example_is_not_among_the_trajectories()
    -> anyhow::Result<()> {
        let dir = tempdir()?;
        let processed = dir.path();

        let rep1 = processed.join("rep_1");
        seed_rmsd_rmsf(&rep1, 1.0, 11.0)?;
        let orphan_dir = processed.join("rep_9");
        seed_rmsd_rmsf(&orphan_dir, 9.0, 19.0)?;

        let trajectories = vec![fake_trajectory(&rep1, "a.nc")];
        let orphan = fake_trajectory(&orphan_dir, "z.nc");

        let err = get_all_rmsd_rmsf(
            &orphan,
            &trajectories,
            Path::new("/nonexistent/script/dir"),
            Path::new("/nonexistent/uv"),
        )
        .unwrap_err()
        .to_string();

        assert!(err.contains("z.nc"), "error should name the example: {err}");

        Ok(())
    }

    const MINIMAL_TOML: &str = r#"
        lead_contributor_orcid = "0000-0000-0000-0000"
        trajectory_file_names = ["traj.xtc"]
        structure_file_name = "struct.pdb"
        topology_file_name = "top.top"
        temperature_kelvin = 300
        integration_timestep_fs = 2
        short_description = "A test simulation"
        software_name = "GROMACS"
        software_version = "2023"
    "#;

    // The record `fix_pub_metadata.py` was written for: an issue and an
    // `article-number` where there is no `page`, both of which get_doi used to
    // discard, leaving `md_pub.number` and `md_pub.pages` empty.
    #[test]
    fn test_mk_paper_crossref() -> anyhow::Result<()> {
        let text = std::fs::read_to_string("tests/inputs/doi-crossref.json")?;
        let doi_paper: DoiPaper = serde_json::from_str(&text)?;
        let paper = mk_paper(doi_paper, "10.1038/s41597-024-04140-z");

        assert_eq!(
            paper.title,
            "mdCATH: A Large-Scale MD Dataset for Data-Driven \
             Computational Biophysics"
        );
        assert_eq!(paper.journal, "Scientific Data");
        assert_eq!(paper.volume, 11);
        assert_eq!(paper.number, Some("1".to_string()));
        assert_eq!(paper.year, 2024);
        assert_eq!(paper.pages, Some("1299".to_string()));
        assert!(paper.authors.starts_with("Antonio Mirarchi, "));
        Ok(())
    }

    // Only `published-print` carries the date here, and the sole author is a
    // consortium. Before, the year fell back to 0 and the record did not parse.
    #[test]
    fn test_mk_paper_print_date_and_consortium() -> anyhow::Result<()> {
        let text = r#"{
            "title": "An older study",
            "author": [{"name": "The MDRepo Consortium"}],
            "container-title": "Journal of Simulation",
            "journal-issue": {"issue": "4"},
            "published-print": {"date-parts": [[1998, 3]]}
        }"#;
        let doi_paper: DoiPaper = serde_json::from_str(text)?;
        let paper = mk_paper(doi_paper, "10.0000/older");

        assert_eq!(paper.year, 1998);
        assert_eq!(paper.authors, "The MDRepo Consortium");
        assert_eq!(paper.number, Some("4".to_string()));
        assert_eq!(paper.pages, None);
        assert_eq!(paper.volume, 0);
        Ok(())
    }

    #[test]
    fn test_round_dp() {
        assert_eq!(round_dp(1.23456, 2), 1.23);
        assert_eq!(round_dp(1.23456, 3), 1.235);
        assert_eq!(round_dp(1.5, 0), 2.0);
        assert_eq!(round_dp(-1.23456, 2), -1.23);
    }

    #[test]
    fn topology_hash_is_deterministic() {
        let mut f = NamedTempFile::new().unwrap();
        write!(f, "topology content").unwrap();
        let h1 = get_file_hash(f.path()).unwrap();
        let h2 = get_file_hash(f.path()).unwrap();
        assert_eq!(h1, h2);
    }

    // A well-behaved trajectory: the mode is the only gap there is, so the
    // spacing (and therefore the duration) is unchanged from what
    // (last - first) / (n - 1) used to give.
    #[test]
    fn modal_gap_of_an_evenly_spaced_trajectory_is_the_spacing() {
        let times: Vec<f64> = (0..201).map(|i| i as f64 * 10000.).collect();
        assert_eq!(modal_gap_ps(&times), Some(10000.));
        // (n - 1) * spacing reproduces the span exactly.
        assert_eq!(200. * modal_gap_ps(&times).unwrap(), 2_000_000.);
    }

    // A spacing at or above the floor is returned untouched, which is the path
    // essentially every simulation takes. Asserted so the floor cannot start
    // rewriting values it is supposed to leave alone.
    #[test]
    fn spacing_above_the_floor_is_returned_unchanged() {
        assert_eq!(
            resolve_sampling_ps(100., None, Some(true), "t.xtc").unwrap(),
            100.
        );
        assert_eq!(resolve_sampling_ps(10., None, None, "t.xtc").unwrap(), 10.);
        // A declaration that is not needed is ignored, not an error. The only
        // 73 simulations in prod that declare this field all say 100 ps and
        // all measure 100 ps, so this is the path they take.
        assert_eq!(
            resolve_sampling_ps(100., Some(100.), Some(true), "t.xtc").unwrap(),
            100.
        );
        // ...and it is still ignored when it disagrees, because above the
        // floor the measurement stands on its own.
        assert_eq!(
            resolve_sampling_ps(800., Some(1.), Some(true), "t.xtc").unwrap(),
            800.
        );
    }

    // 1 ps is absolute. The five simulations that violate it in prod -- 231,
    // 4437, 20610, 20614, 20615 -- all record exactly 0, and nothing
    // legitimate sits between 0 and 1 ps.
    #[test]
    fn below_one_ps_is_refused_from_every_source() {
        // Measured, undeclared.
        assert!(resolve_sampling_ps(0., None, Some(true), "t.xtc").is_err());
        // Measured, and declared to match -- agreement does not buy it in.
        assert!(resolve_sampling_ps(0.5, Some(0.5), Some(true), "t.xtc").is_err());
        // Declared on a trajectory with no time axis, where the declaration is
        // normally taken on trust. The floor is checked before that trust is
        // extended, so this route is closed too.
        let err = resolve_sampling_ps(0.001, Some(0.001), Some(false), "t.nc")
            .unwrap_err()
            .to_string();
        assert!(err.contains("cannot be declared around"), "{err}");
    }

    // The case the floor exists for: a DCD with no usable header is stamped
    // with cpptraj's default 1 ps/frame, and that fabricated value used to be
    // measured back off the converted file as though it were real. 73 rows in
    // prod carried it. Note the marker is `unknown` for a DCD, not `false`.
    #[test]
    fn fabricated_one_ps_is_refused_without_a_declaration() {
        let err = resolve_sampling_ps(1., None, None, "E279Q-1v4t.dcd")
            .unwrap_err()
            .to_string();
        assert!(err.contains("E279Q-1v4t.dcd"), "{err}");
        assert!(err.contains("sampling_frequency_ps"), "{err}");
        // The message hands the operator the exact line to add, so the measured
        // value has to appear in it and not just the field name.
        assert!(err.contains("sampling_frequency_ps = 1"), "{err}");

        // The same refusal is what every remaining DDD import would hit today:
        // measured 2026-09-09, zero of the 15,525 delivered metadata files and
        // zero of the 6,664 imported originals declare the field at all. That
        // is why simulation-processing 5bb97c6, which injects it, has to deploy
        // with the floor or before it -- never after.
        assert!(resolve_sampling_ps(1., None, None, "Pro_lig1.mdc").is_err());

        // Every bail names its trajectory. In a bundle of 50 Pro_lig*.mdc
        // replicas an unnamed error is unactionable, and the sub-minimum gate's
        // prefix was untested.
        let sub_minimum = resolve_sampling_ps(4.9e-5, None, None, "converted.dcd")
            .unwrap_err()
            .to_string();
        assert!(sub_minimum.starts_with("converted.dcd:"), "{sub_minimum}");
    }

    // ...and the reason it cannot simply be rejected: the same 1 ps, declared,
    // is the real sampling rate of all 7,197 members of the Dissociation
    // Dynamic Database. Same number, opposite verdict, and only the
    // declaration separates them.
    #[test]
    fn declared_one_ps_is_honoured_when_the_trajectory_agrees() {
        assert_eq!(
            resolve_sampling_ps(1., Some(1.), Some(true), "Pro_lig1.xtc").unwrap(),
            1.
        );
        // The declared value becomes the stored one, so a measured 1.0000004
        // is recorded as a clean 1 rather than propagating float noise.
        assert_eq!(
            resolve_sampling_ps(1.0000004, Some(1.), Some(true), "Pro_lig1.xtc")
                .unwrap(),
            1.
        );
    }

    // Below the floor the declaration corroborates the file rather than
    // overruling it, because a declared number is the one thing a fabricated
    // axis can also supply.
    #[test]
    fn declaration_that_contradicts_the_trajectory_is_refused() {
        let err = resolve_sampling_ps(1., Some(9.), Some(true), "t.xtc")
            .unwrap_err()
            .to_string();
        assert!(err.contains("declares"), "{err}");
        assert!(err.contains("measures"), "{err}");

        // Just inside and just outside the 1% tolerance.
        assert!(resolve_sampling_ps(2.01, Some(2.), Some(true), "t.xtc").is_ok());
        assert!(resolve_sampling_ps(2.03, Some(2.), Some(true), "t.xtc").is_err());
    }

    // The no-time-axis path keeps working as it has since 2026-08-11: the
    // declaration is the value and nothing corroborates it, because there is
    // nothing to corroborate it with.
    #[test]
    fn declared_path_needs_no_corroboration_below_the_floor() {
        assert_eq!(
            resolve_sampling_ps(4., Some(4.), Some(false), "t.mdcrd").unwrap(),
            4.
        );
    }

    // --- either notation alone: accepted by validation, refused by the
    // --- pipeline. Both halves asserted, because the gap is the finding.

    fn inchi_only_ligand() -> libmdrepo::metadata::Ligand {
        libmdrepo::metadata::Ligand {
            name: "ethanol".to_string(),
            smiles: None,
            inchi: Some("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3".to_string()),
            sequence: None,
            sequence_type: None,
        }
    }

    /// Half one: `mdr-meta check` is happy with an InChI-only ligand. This is
    /// what `cba350b` set out to do and it works.
    #[test]
    fn an_inchi_only_ligand_satisfies_validation() {
        let ligand = inchi_only_ligand();

        assert!(validator::Validate::validate(&ligand).is_ok());
        assert_eq!(ligand.declared_identity(), Some("inchi"));
        assert_eq!(ligand.identity(), "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3");
    }

    /// Half two: the pipeline then refuses it, because nothing ever derives the
    /// SMILES that `md_ligand` and the comparison both require.
    ///
    /// The refusal is correct -- comparing against a molecule you do not have
    /// would be worse -- but it means "either notation is accepted" is true at
    /// the metadata layer and false end to end. Asserted so the sentence in the
    /// docs cannot quietly become wrong in the other direction either.
    ///
    /// Its sibling is `upsert_ligand` in import.rs, which fails the same ligand
    /// with "reached import with no SMILES". That one needs a database, so it
    /// is not asserted here.
    #[test]
    fn a_declared_structure_with_nothing_inferred_is_a_warning() {
        let given = vec![
            metadata::Ligand {
                name: "ethanol".into(),
                smiles: Some("CCO".into()),
                inchi: None,
                sequence: None,
                sequence_type: None,
            },
            metadata::Ligand {
                name: "VAFRS".into(),
                smiles: None,
                inchi: None,
                sequence: Some("VAFRS".into()),
                sequence_type: Some(metadata::SequenceType::Protein),
            },
        ];
        let warnings = unverifiable_ligands(&given, &[]);
        assert_eq!(warnings.len(), 1, "{warnings:?}");
        assert!(warnings[0].starts_with("Unable to verify ligand [0] ("));
        assert!(warnings[0].ends_with("no ligand was found in the structure"));
    }

    #[test]
    fn mol_id_notes_are_read_from_their_lines_on_stderr() {
        let stderr = "\
/opt/x/MDAnalysis/topology/PDBParser.py:350: UserWarning: Element information is missing
[mdrepo] note=Residue CGU 6 is joined into a polymer chain, so it was not taken for a ligand.
mol_id: No ligand-like residue found in minimal.pdb
  [mdrepo] note=The ligand C20H28O was found covalently bound to residue LYR 2 at NZ.
[mdrepo] note=
";
        assert_eq!(
            parse_mol_id_notes(stderr),
            [
                "Residue CGU 6 is joined into a polymer chain, so it was not \
                 taken for a ligand.",
                "The ligand C20H28O was found covalently bound to residue LYR \
                 2 at NZ.",
            ]
        );
        assert!(parse_mol_id_notes("mol_id: something else\n").is_empty());
    }

    #[test]
    fn an_inchi_only_ligand_cannot_be_compared_today() {
        let inferred: InferredLigand = serde_json::from_str(
            r#"{
                "structure": {
                    "smiles": "CCO", "formula": "C2H6O", "num_atoms": 9,
                    "num_heavy_atoms": 3, "charge": 0,
                    "inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", "resname": "LIG"
                },
                "name": {"smiles_input": "CCO"}
            }"#,
        )
        .expect("the shape mol_id.py writes into inferred_ligands.json");

        // The SMILES is extracted before anything is spawned, so a `uv` that
        // cannot exist proves the refusal happens first.
        let err = check_ligand(
            &inchi_only_ligand(),
            &inferred,
            Path::new("."),
            Path::new("/nonexistent/uv"),
        )
        .unwrap_err()
        .to_string();

        assert!(err.contains("ethanol"), "{err}");
        assert!(err.contains("has no SMILES to compare"), "{err}");
    }

    /// What slice 2 has to make true: an InChI-only ligand reaches the
    /// comparison with a SMILES derived from its InChI.
    ///
    /// Ignored because the resolver does not exist. Written now because the
    /// contract is decided and this is cheaper to read than a design document
    /// -- and because `cargo test` lists ignored tests by name, so it stays
    /// visible. When the resolver lands, delete the attribute.
    #[test]
    fn an_inchi_only_ligand_should_be_resolved_before_the_pipeline_sees_it() {
        let Some((uv, script_dir)) = resolver_available() else {
            eprintln!("skipping: no uv, resolver script or Python environment");
            return;
        };

        let given = vec![inchi_only_ligand()];
        let (resolved, _) = resolve_ligands(
            Some(&given),
            vec![],
            &[],
            &HashMap::new(),
            script_dir,
            &uv,
        )
        .unwrap();

        assert_eq!(
            resolved[0].smiles.as_deref(),
            Some("CCO"),
            "resolution must fill the missing notation, not refuse the ligand"
        );
        assert_eq!(resolved[0].declared_identity.as_deref(), Some("inchi"));

        // The other half, and the reason resolution does NOT write back into
        // `metadata::Ligand`: that struct is the submitter's document, and
        // filling its missing notation would both rewrite what they sent and
        // destroy `declared_identity`, which is only knowable while one side
        // is still empty. Every ligand would read "both" afterwards.
        assert_eq!(
            given[0].smiles, None,
            "the submitter's own metadata must come through untouched"
        );
        assert_eq!(given[0].declared_identity(), Some("inchi"));
    }

    // The next representable f64 either side of a positive finite value. Both
    // bounds below are `>=` or `<=`, and the only way to prove an inclusive
    // bound is inclusive is to stand one bit outside it.
    fn one_ulp_below(x: f64) -> f64 {
        f64::from_bits(x.to_bits() - 1)
    }

    fn one_ulp_above(x: f64) -> f64 {
        f64::from_bits(x.to_bits() + 1)
    }

    // Exactly 10 ps is ABOVE the floor, so it keeps its measurement. One bit
    // below, the declaration becomes mandatory. Nothing in the six original
    // tests distinguishes `>=` from `>` here, and getting that wrong would push
    // every exactly-10-ps trajectory into the corroboration branch and fail the
    // ones that declare nothing.
    #[test]
    fn the_ten_ps_floor_is_inclusive_and_one_ulp_below_it_is_not() {
        let below = one_ulp_below(constants::SAMPLING_FLOOR_PS);

        assert_eq!(
            resolve_sampling_ps(
                constants::SAMPLING_FLOOR_PS,
                None,
                Some(true),
                "t.xtc"
            )
            .unwrap(),
            10.
        );
        assert!(resolve_sampling_ps(below, None, Some(true), "t.xtc").is_err());

        // And once it is below, the declared value is what comes back -- not
        // the measurement that was one bit short of standing on its own.
        assert_eq!(
            resolve_sampling_ps(below, Some(10.), Some(true), "t.xtc").unwrap(),
            10.
        );
    }

    // Exactly 1 ps is accepted; one bit below it is refused from every source,
    // including the declared path, because that gate is tested before anything
    // else. Turning `<` into `<=` here would reject the entire DDD.
    #[test]
    fn the_one_ps_minimum_is_inclusive_and_one_ulp_below_it_is_not() {
        let min = constants::SAMPLING_FREQUENCY_PS_MIN;
        let below = one_ulp_below(min);

        assert_eq!(
            resolve_sampling_ps(min, Some(min), Some(true), "t.xtc").unwrap(),
            1.
        );

        for axis in [Some(true), Some(false), None] {
            assert!(
                resolve_sampling_ps(below, None, axis, "t.xtc").is_err(),
                "{axis:?} with no declaration"
            );
            assert!(
                resolve_sampling_ps(below, Some(below), axis, "t.xtc").is_err(),
                "{axis:?} declaring the same sub-minimum value"
            );
        }
    }

    // The agreement window is `|spacing - declared| <= 0.01 * declared`, so the
    // edge is inclusive and the denominator is the DECLARATION, not the
    // measurement and not their mean. The original test probes 2.01 and 2.03,
    // neither of which lands on the edge -- and with `declared = 2.` none can,
    // since `2.02 - 2.0` is 0.020000000000000018 in f64.
    //
    // 6.25 is the value that works: `0.01 * 6.25` is exactly 0.0625, and
    // 6.3125 and 6.1875 sit exactly one tolerance either side. Two other
    // obvious candidates do not work and are worth naming so they are not
    // tried again -- `4.04 - 4.0` is 0.040000000000000036, which is over the
    // line rather than on it, and `declared = 100.` can never reach this gate
    // at all because any spacing within 1% of 100 clears the 10 ps floor.
    #[test]
    fn the_one_percent_tolerance_edge_is_inclusive() {
        let declared = 6.25;
        let hi = 6.3125;
        let lo = 6.1875;

        // State the arithmetic, so that changing SAMPLING_AGREEMENT_TOLERANCE
        // breaks this loudly instead of quietly demoting it to an interior case.
        assert_eq!(
            hi - declared,
            constants::SAMPLING_AGREEMENT_TOLERANCE * declared
        );
        assert_eq!(
            declared - lo,
            constants::SAMPLING_AGREEMENT_TOLERANCE * declared
        );

        assert_eq!(
            resolve_sampling_ps(hi, Some(declared), Some(true), "t.xtc").unwrap(),
            declared
        );
        assert_eq!(
            resolve_sampling_ps(lo, Some(declared), Some(true), "t.xtc").unwrap(),
            declared
        );

        assert!(
            resolve_sampling_ps(one_ulp_above(hi), Some(declared), Some(true), "t.xtc")
                .is_err()
        );
        assert!(
            resolve_sampling_ps(one_ulp_below(lo), Some(declared), Some(true), "t.xtc")
                .is_err()
        );
    }

    // Not a bug, and not something to "fix" -- but the first submitter to
    // declare 1.00 against a measured 1.01 will say it is one percent, and it
    // is refused, because `1.01 - 1.0` is 0.010000000000000009 in binary
    // floating point. The tolerance is an f64 comparison, not a decimal one.
    // If that is ever judged too harsh, this is the test to delete on purpose.
    #[test]
    fn a_nominal_one_percent_disagreement_can_still_be_refused() {
        assert!(
            resolve_sampling_ps(1.01, Some(1.), Some(true), "Pro_lig1.mdc").is_err()
        );
        assert_eq!(
            resolve_sampling_ps(
                one_ulp_below(1.01),
                Some(1.),
                Some(true),
                "Pro_lig1.mdc"
            )
            .unwrap(),
            1.
        );
    }

    // Below the floor an agreeing pair resolves to the DECLARATION, so
    // measurement noise never reaches the published record. The original test
    // shows this with 1.0000004, where the two are indistinguishable by eye;
    // these differ visibly and still come back as the declared value.
    #[test]
    fn the_declaration_not_the_measurement_is_what_is_returned() {
        for spacing in [4.02, 3.98] {
            let got =
                resolve_sampling_ps(spacing, Some(4.), Some(true), "t.xtc").unwrap();
            assert_eq!(got.to_bits(), 4.0f64.to_bits(), "spacing {spacing}");
        }
    }

    // A non-positive declaration always bails, because the right-hand side of
    // the tolerance test goes non-positive with it. The outcome is right and
    // the mechanism is accidental, so it is written down here: replacing
    // `TOLERANCE * declared` with `TOLERANCE * declared.abs()` reads like a
    // tidy-up and would start accepting a negative declaration. The real guard
    // is Meta::check's range validation in libmdrepo/src/metadata.rs.
    #[test]
    fn a_nonpositive_declaration_authorises_nothing() {
        for declared in [0., -1., -1e6, f64::NEG_INFINITY] {
            assert!(
                resolve_sampling_ps(2., Some(declared), Some(true), "t.xtc").is_err(),
                "declared {declared}"
            );
        }
    }

    // The no-time-axis gate returns before the floor and the agreement rule
    // are reached, whatever it is handed. The second case matters most: this
    // function does NOT require a declaration on that path -- get_duration
    // does, before it ever calls here -- so moving this gate below the
    // corroboration branch would start failing trajectories that are fine.
    #[test]
    fn gate_two_short_circuits_before_any_corroboration() {
        assert_eq!(
            resolve_sampling_ps(5., Some(999.), Some(false), "t.mdcrd").unwrap(),
            5.
        );
        assert_eq!(
            resolve_sampling_ps(5., None, Some(false), "t.mdcrd").unwrap(),
            5.
        );
    }

    // `unknown` must behave exactly like `Some(true)` everywhere. This is a
    // promise the code makes in a comment and nothing enforced until now, and
    // it is not a corner case: cpptraj prints no `is a ... with ...` line for a
    // DCD, so EVERY DCD arrives here as None. If the two arms ever diverge,
    // every DCD in the archive changes behaviour at once.
    #[test]
    fn unknown_behaves_exactly_like_true_across_the_whole_grid() {
        let spacings = [
            0.5,
            1.0,
            1.005,
            2.0,
            6.25,
            one_ulp_below(constants::SAMPLING_FLOOR_PS),
            10.0,
            100.0,
        ];
        let declarations = [None, Some(1.0), Some(2.0), Some(6.25), Some(100.0)];

        for spacing in spacings {
            for declared in declarations {
                let known = resolve_sampling_ps(spacing, declared, Some(true), "t.xtc");
                let unknown = resolve_sampling_ps(spacing, declared, None, "t.xtc");

                assert_eq!(
                    known.is_ok(),
                    unknown.is_ok(),
                    "spacing {spacing}, declared {declared:?}"
                );
                if let (Ok(a), Ok(b)) = (&known, &unknown) {
                    assert_eq!(a, b, "spacing {spacing}, declared {declared:?}");
                }
            }
        }
    }

    // A hole, asserted as it stands today rather than as it should be. The
    // function refuses a spacing below 1 ps on the way in and then hands back a
    // declared value below 1 ps on the way out, because it never re-checks what
    // it returns. Nothing reaches this in production -- Meta::check's range
    // validation rejects the declaration first, and
    // sampling_frequency_range_is_inclusive_at_both_ends in libmdrepo is what
    // pins that -- so this is a latent hole, not a live one. When it is closed,
    // this test is the one that goes red, and its name says why.
    #[test]
    fn one_frame_time_needs_two_frames_that_all_agree() {
        assert_eq!(one_frame_time(&[0.; 100]), Some(0.));
        assert_eq!(one_frame_time(&[5., 5.]), Some(5.));
        assert_eq!(one_frame_time(&[]), None);
        assert_eq!(one_frame_time(&[0.]), None, "one frame is its own error");
        assert_eq!(one_frame_time(&[0., 80., 160.]), None);
        assert_eq!(one_frame_time(&[0., 0., 80.]), None, "some frames advance");
        assert_eq!(
            one_frame_time(&[10., 5., 0.]),
            None,
            "backwards is not this"
        );
    }

    /// A full.xtc of `times` (one atom) in its own folder, as get_duration
    /// sees a processed trajectory; None when the molly CLI that
    /// frame_times runs is not installed
    fn timed_trajectory(
        times: &[f32],
    ) -> Option<(tempfile::TempDir, ProcessedTrajectory)> {
        if Command::new("molly").arg("--version").output().is_err() {
            eprintln!("skipped: no molly on PATH");
            return None;
        }
        let dir = tempfile::tempdir().unwrap();
        let full_xtc = dir.path().join("full.xtc");
        let mut w = molly::XTCWriter::create(&full_xtc).unwrap();
        for (i, t) in times.iter().enumerate() {
            w.write_frame(&molly::Frame {
                step: i as u32,
                time: *t,
                boxvec: [[5., 0., 0.], [0., 5., 0.], [0., 0., 5.]]
                    .concat()
                    .try_into()
                    .unwrap(),
                precision: 1000.0,
                positions: vec![1., 1., 1.],
            })
            .unwrap();
        }
        drop(w);
        let traj = ProcessedTrajectory {
            full_xtc,
            trajectory_file_name: "1ywi.xtc".into(),
            ..Default::default()
        };
        Some((dir, traj))
    }

    #[test]
    fn frames_that_all_record_one_time_take_the_declared_spacing() {
        // MISATO (MDR00006508): 100 frames, all at 0 ps; 80 ps declared
        let Some((dir, traj)) = timed_trajectory(&[0.; 100]) else {
            return;
        };
        let d = get_duration(
            &[traj],
            &dir.path().join("full.xtc"),
            2.,
            Some(80.),
            dir.path(),
        )
        .unwrap();
        assert_eq!(d.sampling_frequency_ns, 0.08);
        assert_eq!(d.totaltime_ns, 7.92);
    }

    #[test]
    fn frames_that_all_record_one_time_need_a_declared_spacing() {
        let Some((dir, traj)) = timed_trajectory(&[0.; 100]) else {
            return;
        };
        let err =
            get_duration(&[traj], &dir.path().join("full.xtc"), 2., None, dir.path())
                .unwrap_err()
                .to_string();
        assert!(
            err.contains("every one of the trajectory's 100 frames"),
            "{err}"
        );
        assert!(err.contains("same time (0 ps)"), "{err}");
        assert!(err.contains("sampling_frequency_ps"), "{err}");
        assert!(!dir.path().join("duration.json").exists());
    }

    #[test]
    fn frames_that_advance_are_still_measured_not_declared() {
        // the declaration is ignored when the frames carry a real spacing
        let times: Vec<f32> = (0..11).map(|i| 100. * i as f32).collect();
        let Some((dir, traj)) = timed_trajectory(&times) else {
            return;
        };
        let d = get_duration(
            &[traj],
            &dir.path().join("full.xtc"),
            2.,
            Some(80.),
            dir.path(),
        )
        .unwrap();
        assert_eq!(d.sampling_frequency_ns, 0.1);
        assert_eq!(d.totaltime_ns, 1.0);
    }

    #[test]
    fn frames_that_only_run_backwards_are_still_refused() {
        let Some((dir, traj)) = timed_trajectory(&[30., 20., 10.]) else {
            return;
        };
        let err = get_duration(
            &[traj],
            &dir.path().join("full.xtc"),
            2.,
            Some(80.),
            dir.path(),
        )
        .unwrap_err()
        .to_string();
        assert!(err.contains("no pair of them advances in time"), "{err}");
    }

    #[test]
    fn resolve_sampling_ps_does_not_recheck_its_own_return_value() {
        let got = resolve_sampling_ps(1.0, Some(0.995), Some(true), "t.xtc").unwrap();

        assert_eq!(got, 0.995);
        assert!(
            got < constants::SAMPLING_FREQUENCY_PS_MIN,
            "the returned value is below the minimum this function enforces on input"
        );
    }

    // The DDD's own numbers, which are the reason the floor is 10 ps and not
    // higher. Measured 2026-09-09 over the contributor's 2026-09-08 delivery:
    // all 15,525 metadata files declare `integration_timestep_fs = 1`, and all
    // 6,664 imported batch-1 originals agree. So a saved frame every 1 ps is
    // 1,000 integration steps apart.
    //
    // That corrects a figure repeated in two source comments -- constants.rs's
    // note on SAMPLING_FLOOR_PS and measure_trajectory's note on nstxout -- both
    // of which say 2 fs and 500 steps. The conclusion they draw survives the
    // correction, since 1,000 and 250 are both clean whole numbers and so
    // spacing/timestep still cannot separate a real 1 ps from a fabricated one.
    #[test]
    fn ddd_one_ps_over_a_one_fs_timestep_clears_every_check() {
        let toml = r#"
            lead_contributor_orcid = "0000-0000-0000-0000"
            trajectory_file_names = ["Pro_lig1.mdc"]
            structure_file_name = "Pro_lig.pdb"
            topology_file_name = "Pro_lig.gro"
            temperature_kelvin = 300
            integration_timestep_fs = 1
            sampling_frequency_ps = 1.0
            short_description = "A DDD dissociation trajectory ensemble"
            software_name = "SPONGE"
            software_version = "1.4"
        "#;
        let meta = Meta::from_toml(toml).expect("a DDD-shaped document parses");

        assert_eq!(meta.integration_timestep_fs, 1.);
        assert_eq!(meta.sampling_frequency_ps, Some(1.0));
        assert!(
            !meta
                .check(None)
                .iter()
                .any(|m| m.starts_with("sampling_frequency_ps:")),
            "1 ps declared against a 1 fs timestep must validate"
        );

        assert_eq!(
            resolve_sampling_ps(
                1.0,
                meta.sampling_frequency_ps,
                Some(true),
                "Pro_lig1.mdc"
            )
            .unwrap(),
            1.0
        );

        // The steps-per-frame figure itself, computed the way
        // measure_trajectory computes it.
        let nstxout = 1.0 / (meta.integration_timestep_fs / FS_PER_PS);
        assert_eq!(nstxout, 1000.);
        assert!(
            nstxout <= 1e7,
            "the inflation guard must not fire on real DDD numbers"
        );
    }

    // Which marker a `.mdc` produces has not been established -- cpptraj
    // reports an AMBER trajectory as "is an AMBER trajectory", and the wrapper
    // matches on " is a " with a trailing space, so `unknown` is at least as
    // likely as `false`. Settling it needs a cpptraj run. Covering all three
    // arms means the remaining ~1,422 DDD imports behave identically whichever
    // it turns out to be.
    #[test]
    fn the_ddd_marker_is_not_settled_so_all_three_must_land_on_one_ps() {
        for axis in [Some(false), None, Some(true)] {
            assert_eq!(
                resolve_sampling_ps(1.0, Some(1.0), axis, "Pro_lig1.mdc").unwrap(),
                1.0,
                "marker {axis:?}"
            );
        }
    }

    // Below the floor the published figure is coarser than the rule that
    // admitted it. `sampling_frequency_ns` is rounded to 3 decimal places in
    // NANOSECONDS, so the whole 1-10 ps range collapses onto ten values: a
    // 6.25 ps spacing that survived the full corroboration ritual is published
    // as 6 ps, and 9.9 ps is published as though it sat exactly on the floor.
    // Meanwhile totaltime_ns is computed from the unrounded spacing, so the two
    // published fields disagree. The DDD's exact 1.0 ps is unaffected, which is
    // why this has never been noticed.
    #[test]
    fn a_sub_floor_spacing_is_published_at_one_ps_granularity() {
        for (spacing_ps, published_ns) in [
            (1.0, 0.001),
            (1.4, 0.001),
            (1.5, 0.002),
            (2.5, 0.003),
            (6.25, 0.006),
            (9.9, 0.01),
        ] {
            assert_eq!(
                round_dp(spacing_ps / PS_PER_NS, 3),
                published_ns,
                "{spacing_ps} ps"
            );
        }
    }

    // The marker is a bare string contract across two repositories, produced by
    // report_time_axis() in simulation-processing's
    // cpptraj_gmx_traj_manipulation.py and consumed here. Only the exact
    // literals `true` and `false` mean anything; everything else degrades to
    // None, which is the SAFE-LOOKING answer -- it restores the pre-2026-09-08
    // behaviour where a converter's fabricated 1 ps was measured back and
    // believed. A rename or a capitalisation change on the python side would
    // break this silently and no test anywhere would fail. `True` is not
    // paranoia: it is what `str(has_time)` produces.
    #[test]
    fn the_time_axis_marker_maps_only_two_literals() {
        const M: &str = "[mdrepo] source_has_time_axis=";

        for (value, want) in [
            ("true", Some(true)),
            ("false", Some(false)),
            ("unknown", None),
            ("True", None),
            ("TRUE", None),
            (" true", Some(true)),
            ("", None),
            ("yes", None),
            ("1", None),
        ] {
            assert_eq!(
                parse_time_axis_marker(&format!("{M}{value}")),
                want,
                "value {value:?}"
            );
        }

        assert_eq!(parse_time_axis_marker(""), None);
        assert_eq!(
            parse_time_axis_marker("Reading 'x.dcd' as Charmm DCD\n"),
            None
        );
    }

    // The marker need not be the last line, and it arrives indented and
    // sometimes CRLF-terminated out of a subprocess pipe. The .trim() that
    // makes that work is load-bearing and was unasserted.
    #[test]
    fn the_marker_is_found_in_real_wrapper_stdout() {
        let stdout = "Reading 'Pro_lig1.mdc' as Amber Trajectory\n\
                      \tINPUT TRAJECTORIES (1 total):\n\
                      \t[mdrepo] source_has_time_axis=false\r\n\
                      Running 2 threads\n\
                      TIME: Total execution time: 0.5000 seconds.\n";

        assert_eq!(parse_time_axis_marker(stdout), Some(false));
    }

    // The wrapper emits this marker from two call sites. If a code path ever
    // reaches both in one invocation the LAST one wins, so an `unknown` from a
    // second, unrelated cpptraj call would erase a genuine `false` from the
    // first and re-enable the fabricated spacing. Worth knowing before anyone
    // adds a third emission point.
    #[test]
    fn the_last_marker_wins_and_unknown_erases_a_finding() {
        const M: &str = "[mdrepo] source_has_time_axis=";

        assert_eq!(
            parse_time_axis_marker(&format!("{M}true\n{M}false\n")),
            Some(false)
        );
        assert_eq!(
            parse_time_axis_marker(&format!("{M}false\n{M}unknown\n")),
            None
        );
    }

    // strip_prefix anchors after the trim, so output that merely quotes the
    // marker -- an error message, or a `set -x` trace of the print that emits
    // it -- cannot spoof a finding.
    #[test]
    fn a_marker_quoted_inside_a_log_line_is_not_matched() {
        assert_eq!(
            parse_time_axis_marker(
                "note: [mdrepo] source_has_time_axis=false was expected"
            ),
            None
        );
        assert_eq!(
            parse_time_axis_marker("xx[mdrepo] source_has_time_axis=true"),
            None
        );
    }

    // The literal bytes of a duration.json written before the floor existed,
    // taken from ddd/work/2zc9/2zc9/processed/. Duration carries
    // deny_unknown_fields, so renaming a field would break the cached artifact
    // in 6,659 already-imported bundles -- and because get_duration reads the
    // cache before doing anything else, that failure surfaces on the next
    // reprocess rather than at the point of change.
    #[test]
    fn the_duration_json_already_on_disk_still_deserialises() {
        let cached = r#"{"totaltime_ns": 6.14, "sampling_frequency_ns": 0.001}"#;
        let duration: Duration =
            serde_json::from_str(cached).expect("the on-disk shape");

        assert_eq!(duration.totaltime_ns, 6.14);
        assert_eq!(duration.sampling_frequency_ns, 0.001_f32);

        // 0.001 ns per frame is the DDD's 1 ps, which is what every one of
        // those bundles recorded.
        assert_eq!(
            (f64::from(duration.sampling_frequency_ns) * PS_PER_NS).round(),
            1.0
        );
    }

    // The bug this function exists for. Shape taken from BioEmu ONE-cath1
    // cath1_1b43A02/run006_protein.cmprsd.xtc: 501 frames 10000 ps apart in
    // four concatenated segments, whose last one ends at 30000 ps. molly --info
    // reports `time: 0-30000 ps`, so the old span-based reading called this
    // 30000 ps -- 0.6% of the truth.
    #[test]
    fn modal_gap_survives_a_clock_that_restarts_mid_file() {
        let mut times = Vec::new();
        for len in [201, 7, 290, 3] {
            let first = if times.is_empty() { 0 } else { 1 };
            times.extend((first..first + len).map(|i| i as f64 * 10000.));
        }
        assert_eq!(times.len(), 501);
        assert_eq!(*times.last().unwrap(), 30000.);

        assert_eq!(modal_gap_ps(&times), Some(10000.));
        let duration_ps = (times.len() as f64 - 1.) * modal_gap_ps(&times).unwrap();
        assert_eq!(duration_ps, 5_000_000.);
        // What the span would have said, for the record.
        assert_eq!(times.last().unwrap() - times[0], 30000.);
    }

    // f32 stamps at multi-microsecond times jitter in the low bits. All of
    // these are the same 10000 ps spacing and must not split the mode.
    #[test]
    fn modal_gap_absorbs_f32_jitter_in_the_stamps() {
        let mut times = vec![0.];
        for gap in [10000.0, 9999.5, 10000.5, 9999.875, 10000.125, 10000.0] {
            times.push(times.last().unwrap() + gap);
        }
        let gap = modal_gap_ps(&times).expect("a spacing");
        assert!(
            (gap - 10000.).abs() < 1.,
            "jitter split the mode: got {gap}"
        );
    }

    // Rounding to 4 significant digits must not sort two all-but-identical gaps
    // into different buckets just because they straddle a power of ten.
    #[test]
    fn gap_bucket_agrees_across_a_power_of_ten() {
        assert_eq!(gap_bucket(9999.9999), gap_bucket(10000.0001));
        assert_eq!(gap_bucket(10000.), gap_bucket(10000.0001));
        // Genuinely different spacings still separate.
        assert_ne!(gap_bucket(10000.), gap_bucket(20000.));
        assert_ne!(gap_bucket(10000.), gap_bucket(100000.));
    }

    // A trajectory whose stamps never advance has no measurable spacing, and
    // saying so is better than reporting a zero-length run.
    #[test]
    fn modal_gap_is_none_when_no_frame_advances() {
        assert_eq!(modal_gap_ps(&[5., 5., 5.]), None);
        assert_eq!(modal_gap_ps(&[100., 50., 10.]), None);
        assert_eq!(modal_gap_ps(&[42.]), None);
    }

    #[test]
    fn frame_times_parse_from_molly_times_output() {
        // molly leaves a trailing tab where the --steps column would go.
        let stdout = "0.000\t\n10000.000\t\n20000.000\t\n";
        let times = parse_frame_times(stdout, Path::new("t.xtc")).unwrap();
        assert_eq!(times, vec![0., 10000., 20000.]);
    }

    #[test]
    fn frame_times_parse_tolerates_blank_lines_and_rejects_garbage() {
        let times =
            parse_frame_times("0.000\t\n\n10000.000\t\n", Path::new("t.xtc")).unwrap();
        assert_eq!(times, vec![0., 10000.]);
        assert!(parse_frame_times("0.000\tnot-a-time\n", Path::new("t.xtc")).is_ok());
        assert!(parse_frame_times("not-a-time\n", Path::new("t.xtc")).is_err());
    }

    #[test]
    fn topology_hash_differs_for_different_content() {
        let mut f1 = NamedTempFile::new().unwrap();
        let mut f2 = NamedTempFile::new().unwrap();
        write!(f1, "content A").unwrap();
        write!(f2, "content B").unwrap();
        assert_ne!(
            get_file_hash(f1.path()).unwrap(),
            get_file_hash(f2.path()).unwrap()
        );
    }

    #[test]
    fn topology_hash_missing_file_errors() {
        assert!(get_file_hash(Path::new("/nonexistent")).is_err());
    }

    #[test]
    fn unique_file_hash_is_deterministic() {
        let dir = tempdir().unwrap();
        fs::write(dir.path().join("struct.pdb"), b"structure").unwrap();
        fs::write(dir.path().join("top.top"), b"topology").unwrap();
        fs::write(dir.path().join("traj.xtc"), b"trajectory").unwrap();
        let meta = Meta::from_toml(MINIMAL_TOML).unwrap();
        let h1 = get_unique_file_hash(&meta, dir.path());
        let h2 = get_unique_file_hash(&meta, dir.path());
        assert_eq!(h1, h2);
    }

    #[test]
    fn unique_file_hash_changes_with_content() {
        let dir_a = tempdir().unwrap();
        fs::write(dir_a.path().join("struct.pdb"), b"structure A").unwrap();
        fs::write(dir_a.path().join("top.top"), b"topology A").unwrap();
        fs::write(dir_a.path().join("traj.xtc"), b"trajectory A").unwrap();

        let dir_b = tempdir().unwrap();
        fs::write(dir_b.path().join("struct.pdb"), b"structure B").unwrap();
        fs::write(dir_b.path().join("top.top"), b"topology B").unwrap();
        fs::write(dir_b.path().join("traj.xtc"), b"trajectory B").unwrap();

        let meta = Meta::from_toml(MINIMAL_TOML).unwrap();
        assert_ne!(
            get_unique_file_hash(&meta, dir_a.path()),
            get_unique_file_hash(&meta, dir_b.path()),
        );
    }

    #[test]
    fn unique_file_hash_skips_missing_files() {
        // Only struct.pdb exists; topology and trajectory are absent.
        let dir = tempdir().unwrap();
        fs::write(dir.path().join("struct.pdb"), b"structure").unwrap();
        let meta = Meta::from_toml(MINIMAL_TOML).unwrap();
        // Should not panic or error — missing files are silently dropped.
        let hash = get_unique_file_hash(&meta, dir.path());
        assert!(!hash.is_empty());
    }

    #[test]
    fn blast_results_are_reused_only_for_the_same_query() {
        // H3: a results file left by a run with other chains must not be
        // read for these. Without the query copy, or with a different one,
        // the search runs again.
        let tmp = tempdir().unwrap();
        let results = tmp.path().join("blast.swissprot.tsv");
        let query = tmp.path().join("blast.swissprot.fa");
        fs::write(&results, "A\tsp|P12345|PROT_HUMAN\n").unwrap();
        fs::write(&query, ">A\nACGT").unwrap();
        assert!(same_query(&results, &query, ">A\nACGT"));
        assert!(!same_query(&results, &query, ">A\nACGTW"));
        assert!(!same_query(
            &tmp.path().join("none.tsv"),
            &query,
            ">A\nACGT"
        ));
        fs::remove_file(&query).unwrap();
        assert!(!same_query(&results, &query, ">A\nACGT"));
    }

    #[test]
    fn inferred_ligand_inputs_cover_the_same_script_and_structure() {
        let tmp = tempdir().unwrap();
        let mol_id = tmp.path().join("mol_id.py");
        let pdb = tmp.path().join("minimal.pdb");
        fs::write(&mol_id, "print(1)").unwrap();
        fs::write(&pdb, "ATOM").unwrap();
        let inputs = InferredLigandInputs::current(&mol_id, &pdb).unwrap();
        assert!(inputs.covers(&inputs));

        // A new mol_id.py, or a new structure, is a new inference (F12)
        fs::write(&mol_id, "print(2)").unwrap();
        let new_script = InferredLigandInputs::current(&mol_id, &pdb).unwrap();
        assert!(!inputs.covers(&new_script));
        fs::write(&mol_id, "print(1)").unwrap();
        fs::write(&pdb, "HETATM").unwrap();
        let new_structure = InferredLigandInputs::current(&mol_id, &pdb).unwrap();
        assert!(!inputs.covers(&new_structure));

        // A seeded file (no structure hash) stands for any structure under
        // the same script, and for none under another
        let seeded = InferredLigandInputs {
            mol_id_sha256: inputs.mol_id_sha256.clone(),
            structure_sha256: None,
            topology_sha256: None,
        };
        assert!(seeded.covers(&inputs));
        assert!(seeded.covers(&new_structure));
        assert!(!seeded.covers(&new_script));

        // Round trip, and an unreadable file is no inputs
        let path = tmp.path().join(INFERRED_LIGAND_INPUTS_FILE);
        inputs.write(&path).unwrap();
        assert_eq!(InferredLigandInputs::read(&path), Some(inputs));
        fs::write(&path, "{").unwrap();
        assert_eq!(InferredLigandInputs::read(&path), None);
    }

    /// A folder as `standard_psfs` leaves it, with a mol_id.py that takes
    /// `--psf`
    fn topology_folder(source: &str) -> (tempfile::TempDir, PathBuf, PathBuf) {
        let tmp = tempdir().unwrap();
        let d = |f: &str| tmp.path().join(f);
        fs::write(d("mol_id.py"), "p.add_argument(\"--psf\")").unwrap();
        for f in ["minimal.mmcif", "minimal.psf", "full.psf"] {
            fs::write(d(f), f).unwrap();
        }
        fs::write(d("minimal.hydrogens.tsv"), "1\t3\n").unwrap();
        fs::write(d("bonds.json"), format!(r#"{{"source": "{source}"}}"#)).unwrap();
        let (mol_id, structure) = (d("mol_id.py"), d("minimal.mmcif"));
        (tmp, mol_id, structure)
    }

    #[test]
    fn the_topology_beside_a_structure_is_its_own_psf() {
        let (tmp, mol_id, minimal) = topology_folder("prmtop");
        let d = |f: &str| tmp.path().join(f);
        let t = LigandTopology::beside(&minimal, &mol_id).unwrap();
        assert_eq!(t.psf, d("minimal.psf"));
        assert_eq!(t.hydrogens, Some(d("minimal.hydrogens.tsv")));
        assert_eq!(
            LigandTopology::args(Some(&t)),
            [
                "--psf".to_string(),
                d("minimal.psf").display().to_string(),
                "--hydrogens".to_string(),
                d("minimal.hydrogens.tsv").display().to_string(),
            ]
        );
        // minimal.pdb has the same atoms; full.pdb has full's, and here no
        // hydrogens were written for it
        assert_eq!(
            LigandTopology::beside(&d("minimal.pdb"), &mol_id),
            Some(t.clone())
        );
        let full = LigandTopology::beside(&d("full.pdb"), &mol_id).unwrap();
        assert_eq!((full.psf, full.hydrogens), (d("full.psf"), None));
        assert!(LigandTopology::args(None).is_empty());
    }

    #[test]
    fn no_topology_where_it_would_say_nothing_new_or_not_be_understood() {
        // Bonds guessed from distances are what mol_id.py does by itself
        let (_tmp, mol_id, minimal) = topology_folder("guessed");
        assert_eq!(LigandTopology::beside(&minimal, &mol_id), None);

        let (tmp, mol_id, minimal) = topology_folder("tpr");
        assert!(LigandTopology::beside(&minimal, &mol_id).is_some());
        // a mol_id.py from before --psf would refuse to run
        fs::write(&mol_id, "print(1)").unwrap();
        assert_eq!(LigandTopology::beside(&minimal, &mol_id), None);

        let (tmp2, mol_id, minimal) = topology_folder("tpr");
        fs::remove_file(tmp2.path().join("minimal.psf")).unwrap();
        assert_eq!(LigandTopology::beside(&minimal, &mol_id), None);

        // no summary, or not a summary
        fs::remove_file(tmp.path().join("bonds.json")).unwrap();
        assert_eq!(
            LigandTopology::beside(&tmp.path().join("minimal.mmcif"), &mol_id),
            None
        );
        fs::write(tmp.path().join("bonds.json"), "{").unwrap();
        assert_eq!(
            LigandTopology::beside(&tmp.path().join("minimal.mmcif"), &mol_id),
            None
        );
    }

    #[test]
    fn a_new_topology_is_a_new_inference() {
        let (tmp, mol_id, minimal) = topology_folder("psf");
        let current = || InferredLigandInputs::current(&mol_id, &minimal).unwrap();
        let first = current();
        assert!(first.topology_sha256.is_some() && first.covers(&current()));

        fs::write(tmp.path().join("minimal.hydrogens.tsv"), "1\t2\n").unwrap();
        assert!(!first.covers(&current()));
        fs::write(tmp.path().join("minimal.hydrogens.tsv"), "1\t3\n").unwrap();
        assert!(first.covers(&current()));
        fs::write(tmp.path().join("minimal.psf"), "other").unwrap();
        assert!(!first.covers(&current()));

        // A result from before topologies was inferred without one
        let old: InferredLigandInputs = serde_json::from_value(serde_json::json!({
            "mol_id_sha256": first.mol_id_sha256,
            "structure_sha256": first.structure_sha256,
        }))
        .unwrap();
        assert!(!old.covers(&current()));
        // but a seeded one stands for any structure and its topology
        let seeded = InferredLigandInputs {
            structure_sha256: None,
            ..old
        };
        assert!(seeded.covers(&current()));
    }

    #[test]
    fn the_source_timing_verdict_survives_a_rerun() {
        // TQ-07: the run that converts writes it; one that finds the outputs
        // present reads it back, and a directory from before has none
        let tmp = tempdir().unwrap();
        assert_eq!(read_source_timing(tmp.path()), None);
        for verdict in [Some(false), Some(true), None] {
            write_source_timing(tmp.path(), verdict).unwrap();
            assert_eq!(read_source_timing(tmp.path()), verdict);
        }
        fs::write(tmp.path().join(SOURCE_TIMING_FILE), "not json").unwrap();
        assert_eq!(read_source_timing(tmp.path()), None);
    }

    /// A helper for the tests that run the resolver script.
    fn resolver_available() -> Option<(std::path::PathBuf, &'static Path)> {
        let uv = which::which("uv").ok()?;
        let script_dir = Path::new("../../simulation-processing/python");
        (script_dir.join("resolve_ligand_identity.py").is_file()
            && python_env_builds(&uv, script_dir))
        .then_some((uv, script_dir))
    }

    /// `resolver_available`, and a compare_smiles.py with the heavy-atom
    /// check (review F4): one from before passes benzene for pyridine, which
    /// is a fact about the checkout, not about this code.
    fn heavy_atom_check_available() -> Option<(std::path::PathBuf, &'static Path)> {
        let (uv, script_dir) = resolver_available()?;
        compare_smiles("c1ccccc1", "c1ccncc1", script_dir, &uv)
            .ok()?
            .same_heavy_atoms
            .is_some()
            .then_some((uv, script_dir))
    }

    /// THE REGRESSION THIS FILE EXISTS FOR.
    ///
    /// `declared_identity` records which notation the submitter supplied, and
    /// it is knowable only before resolution fills in the other one. Read it
    /// afterwards -- from the resolved values, or by calling
    /// `Ligand::declared_identity()` on a struct resolution has already
    /// touched -- and every row answers "both".
    #[test]
    fn declared_identity_survives_resolution() {
        let Some((uv, script_dir)) = resolver_available() else {
            eprintln!("skipping: no uv, resolver script or Python environment");
            return;
        };

        let given = vec![
            metadata::Ligand {
                name: "from-smiles".into(),
                smiles: Some("CC=O".into()),
                inchi: None,
                sequence: None,
                sequence_type: None,
            },
            metadata::Ligand {
                name: "from-inchi".into(),
                smiles: None,
                inchi: Some("InChI=1S/C2H4O/c1-2-3/h2H,1H3".into()),
                sequence: None,
                sequence_type: None,
            },
        ];

        let (ligands, _) = resolve_ligands(
            Some(&given),
            vec![],
            &[],
            &HashMap::new(),
            script_dir,
            &uv,
        )
        .unwrap();

        // Both now carry both notations...
        assert!(ligands.iter().all(|l| l.inchi.is_some()));
        assert!(
            ligands
                .iter()
                .all(|l| l.smiles.as_ref().is_some_and(|s| !s.is_empty()))
        );

        // ...and each still remembers which one it arrived with.
        assert_eq!(ligands[0].declared_identity.as_deref(), Some("smiles"));
        assert_eq!(ligands[1].declared_identity.as_deref(), Some("inchi"));
    }

    // --- ligand chemistry (review F4, F5; decided 2026-11-12) ---

    fn inferred_molecule(smiles: &str, resname: &str) -> InferredLigand {
        InferredLigand {
            structure: crate::types::InferredLigandStructure {
                smiles: smiles.into(),
                formula: String::new(),
                num_atoms: 0,
                num_heavy_atoms: 0,
                charge: 0,
                inchikey: String::new(),
                resname: resname.into(),
                skeleton_smiles: None,
            },
            name: crate::types::InferredLigandName {
                smiles_input: smiles.into(),
                cid: None,
                iupac_name: None,
                inchikey: None,
                wikidata_label: None,
                pubchem_title: None,
                best_name: Some(resname.into()),
                name_source: None,
                common_name: None,
                formula: None,
                charge: None,
                synonyms: None,
            },
        }
    }

    fn declared_smiles(name: &str, smiles: &str) -> metadata::Ligand {
        metadata::Ligand {
            name: name.into(),
            smiles: Some(smiles.into()),
            inchi: None,
            sequence: None,
            sequence_type: None,
        }
    }

    /// A chain as the splitter reports it
    fn splitter_chain(
        label: &str,
        polymer_type: sequence::PolymerType,
        residues: &[&str],
        first_atom: usize,
    ) -> sequence::Chain {
        sequence::Chain {
            label: label.into(),
            polymer_type,
            residues: residues.iter().map(|r| r.to_string()).collect(),
            sequence: "X".repeat(residues.len()),
            first_residue: 1,
            last_residue: residues.len() as i32,
            n_terminal_cap: None,
            c_terminal_cap: None,
            breaks: vec![],
            first_atom,
        }
    }

    fn tetrapeptide() -> InferredPeptide {
        InferredPeptide {
            sequence: "XXXX".into(),
            resnames: ["DAL", "SAR", "DAL", "MLE"].map(String::from).to_vec(),
            cyclic: false,
        }
    }

    /// `inferred_ligands.json` holds two shapes since mol_id.py reads a
    /// peptide of nonstandard residues as one ligand (review F5); a file
    /// from before has only the first.
    #[test]
    fn inferred_ligands_json_holds_small_molecules_and_peptides() {
        let (ligands, peptides) = parse_inferred_ligands(
            r#"[
              {"structure": {"smiles": "NC(=N)c1ccccc1", "formula": "C7H8N2",
                 "num_atoms": 17, "num_heavy_atoms": 9, "charge": 0,
                 "inchikey": "PXXJHWLDUBFPOL-UHFFFAOYSA-N",
                 "simulated_smiles": "NC(=[NH2+])c1ccccc1",
                 "simulated_formula": "C7H9N2+", "simulated_charge": 1,
                 "resname": "BEN"},
               "name": {"smiles_input": "NC(=N)c1ccccc1"}},
              {"peptide": {"sequence": "XXXX", "sequence_type": "protein",
                 "resnames": ["DAL", "SAR", "DAL", "MLE"],
                 "resids": [1, 2, 3, 4], "cyclic": false, "resname": "DAL"}}
            ]"#,
        )
        .unwrap();

        assert_eq!(ligands.len(), 1);
        assert_eq!(ligands[0].structure.resname, "BEN");
        assert_eq!(peptides, vec![tetrapeptide()]);
        assert!(parse_inferred_ligands("[]").unwrap().0.is_empty());

        // A malformed entry says which, and what serde found wrong with it
        let err = parse_inferred_ligands(
            r#"[{"peptide": {"sequence": "XX", "residues": ["DAL", "SAR"]}}]"#,
        )
        .unwrap_err()
        .to_string();
        assert!(err.contains("entry 0 (peptide)"), "{err}");
        assert!(err.contains("resnames"), "{err}");
    }

    /// An inferred peptide is placed by the matcher a declared one is
    /// (`place_sequence_ligands`): caps split off by name, a chain taken once,
    /// and one it cannot place left out rather than refusing the import.
    #[test]
    fn an_inferred_peptide_is_placed_like_a_declared_one() {
        use sequence::PolymerType::{Dna, Protein};
        let dir = tempfile::tempdir().unwrap();
        let pdb = complex(dir.path(), vec![]);
        let structure = vec![
            splitter_chain("A", Protein, &["MET", "ALA", "GLY"], 0),
            splitter_chain("B", Dna, &["DAL", "SAR", "DAL", "MLE"], 10),
            splitter_chain("C", Protein, &["DAL", "SAR", "DAL", "MLE"], 20),
        ];
        let place = |peptides: &[InferredPeptide]| {
            let ligands = inferred_peptide_ligands(peptides);
            place_sequence_ligands(&structure, &ligands, false, &pdb)
                .unwrap()
                .1
        };

        assert_eq!(place(&[tetrapeptide()]), HashMap::from([(0, 3)]));

        // The splitter leaves caps out of a chain's residues; mol_id.py
        // names them
        let mut capped = tetrapeptide();
        capped.resnames.insert(0, "ACE".into());
        capped.resnames.push("NME".into());
        assert_eq!(place(&[capped]), HashMap::from([(0, 3)]));

        // Only a cap is trimmed: MLE is not one, so MLE-DAL-SAR is not the
        // chain DAL-SAR (review of #107)
        let structure = vec![splitter_chain("A", Protein, &["DAL", "SAR"], 0)];
        let ligands = inferred_peptide_ligands(&[InferredPeptide {
            sequence: "XXX".into(),
            resnames: ["MLE", "DAL", "SAR"].map(String::from).to_vec(),
            cyclic: false,
        }]);
        assert_eq!(ligands[0].sequence.as_deref(), Some("(MLE)(DAL)(SAR)"));
        let (_, placed) =
            place_sequence_ligands(&structure, &ligands, false, &pdb).unwrap();
        assert!(placed.is_empty(), "{placed:?}");
        // ... which, declared, would refuse the import
        assert!(place_sequence_ligands(&structure, &ligands, true, &pdb).is_err());
    }

    /// Two entries with the same residues are one ligand: they would share
    /// a name, and `upsert_ligand` finds a row by name.
    #[test]
    fn inferred_peptides_with_the_same_residues_are_one_ligand() {
        let ligands = inferred_peptide_ligands(&[tetrapeptide(), tetrapeptide()]);
        assert_eq!(ligands.len(), 1);
        assert_eq!(ligands[0].name, "DAL-SAR-DAL-MLE");
        assert_eq!(ligands[0].sequence.as_deref(), Some("(DAL)(SAR)(DAL)(MLE)"));

        // And a declared one is not placed twice on one chain either
        use sequence::PolymerType::Protein;
        let dir = tempfile::tempdir().unwrap();
        let pdb = complex(dir.path(), vec![]);
        let structure = vec![
            splitter_chain("A", Protein, &["DAL", "SAR", "DAL", "MLE"], 0),
            splitter_chain("B", Protein, &["DAL", "SAR", "DAL", "MLE"], 20),
        ];
        let twice = [ligands[0].clone(), ligands[0].clone()];
        let (_, placed) =
            place_sequence_ligands(&structure, &twice, false, &pdb).unwrap();
        assert_eq!(placed, HashMap::from([(0, 1), (1, 2)]));
    }

    #[test]
    fn an_inferred_peptide_is_named_by_its_residues() {
        assert_eq!(peptide_name(&tetrapeptide()), "DAL-SAR-DAL-MLE");
        let long = InferredPeptide {
            sequence: "X".repeat(11),
            resnames: vec!["MLE".to_string(); 11],
            cyclic: true,
        };
        assert_eq!(peptide_name(&long), ["MLE"; 11].join("-"));
    }

    /// With nothing declared, an inferred peptide is recorded as a ligand
    /// pointing at its chain, the way a peptide declared by sequence is. One
    /// that was not placed is said, not stored.
    #[test]
    fn an_inferred_peptide_is_a_ligand_by_chain() {
        let Some((uv, script_dir)) = resolver_available() else {
            eprintln!("skipping: no uv, resolver script or Python environment");
            return;
        };
        let peptides = inferred_peptide_ligands(&[tetrapeptide()]);

        let (ligands, warnings) = resolve_ligands(
            None,
            vec![],
            &peptides,
            &HashMap::from([(0, 2)]),
            script_dir,
            &uv,
        )
        .unwrap();
        assert!(warnings.is_empty(), "{warnings:?}");
        assert_eq!(ligands.len(), 1);
        assert_eq!(ligands[0].name, "DAL-SAR-DAL-MLE");
        assert_eq!(ligands[0].chain_order, Some(2));
        assert_eq!(ligands[0].smiles, None);
        assert_eq!(ligands[0].declared_identity, None);

        let (ligands, warnings) =
            resolve_ligands(None, vec![], &peptides, &HashMap::new(), script_dir, &uv)
                .unwrap();
        assert!(ligands.is_empty());
        assert_eq!(warnings.len(), 1);
        assert!(warnings[0].contains("DAL-SAR-DAL-MLE"), "{warnings:?}");

        // A declared ligand list stands as declared: the peptide is not added
        let given = vec![declared_smiles("benzamidine", "NC(=N)c1ccccc1")];
        let (ligands, _) = resolve_ligands(
            Some(&given),
            vec![inferred_molecule("NC(=N)c1ccccc1", "BEN")],
            &peptides,
            &HashMap::new(),
            script_dir,
            &uv,
        )
        .unwrap();
        assert_eq!(ligands.len(), 1);
        assert_eq!(ligands[0].name, "benzamidine");
    }

    /// A declared SMILES is never compared with an inferred peptide, which
    /// has none. When that peptide is all mol_id.py found, the warning says
    /// so rather than "no ligand was found" (review of #107).
    #[test]
    fn a_smiles_against_a_peptide_says_a_peptide_was_found() {
        let peptides = inferred_peptide_ligands(&[tetrapeptide()]);
        let given = vec![declared_smiles("cyclosporin", "CC(C)C")];

        let warnings = unverifiable_ligands(&given, &peptides);
        assert_eq!(warnings.len(), 1);
        assert!(
            warnings[0].starts_with("Unable to verify ligand [0] (CC(C)C): the structure has a peptide ligand (DAL-SAR-DAL-MLE)"),
            "{warnings:?}"
        );
        assert!(!warnings[0].contains("no ligand was found"), "{warnings:?}");

        let warnings = unverifiable_ligands(&given, &[]);
        assert!(warnings[0].ends_with("no ligand was found in the structure"));
    }

    /// The same, through the placement `make_import_json` uses: with a
    /// ligand declared the inferred peptide is not placed, but it is still
    /// returned for the warning. It once came back empty whenever anything
    /// was declared, so the warning said "no ligand was found" (#135).
    #[test]
    fn a_declared_smiles_still_sees_the_inferred_peptide() {
        use sequence::PolymerType::Protein;
        let dir = tempfile::tempdir().unwrap();
        let pdb = complex(dir.path(), vec![]);
        let structure = vec![splitter_chain(
            "A",
            Protein,
            &["DAL", "SAR", "DAL", "MLE"],
            0,
        )];
        let given = vec![declared_smiles("cyclosporin", "CC(C)C")];

        let (_, placed, peptides) =
            place_ligand_chains(&structure, Some(&given), &[tetrapeptide()], &pdb)
                .unwrap();
        assert!(placed.is_empty(), "{placed:?}");
        let warnings = unverifiable_ligands(&given, &peptides);
        assert!(
            warnings[0]
                .contains("the structure has a peptide ligand (DAL-SAR-DAL-MLE)"),
            "{warnings:?}"
        );

        // With nothing declared, the same peptide is placed on its chain
        let (_, placed, _) =
            place_ligand_chains(&structure, None, &[tetrapeptide()], &pdb).unwrap();
        assert_eq!(placed, HashMap::from([(0, 1)]));
    }

    fn checked(exact: bool, same_connectivity: bool) -> CheckedLigand {
        CheckedLigand {
            smi1_canonical: String::new(),
            smi2_canonical: String::new(),
            formula1: "C6H12".into(),
            formula2: "C6H6".into(),
            charge1: 0,
            charge2: 0,
            exact_match: exact,
            same_connectivity,
            same_connectivity_and_stereo: false,
            same_inchi: false,
            differences: vec![],
            inchi1: String::new(),
            inchi2: String::new(),
            connectivity_layer: None,
            same_heavy_atoms: Some(same_connectivity),
            same_skeleton: Some(same_connectivity),
        }
    }

    /// Two empty InChIs (both toolkits failed) are not the same molecule
    /// (review of #107)
    #[test]
    fn two_empty_inchis_do_not_verify() {
        let mut check = checked(false, false);
        check.same_inchi = true;
        assert!(!verified(&check));

        check.inchi1 = "InChI=1S/CH4/h1H4".into();
        check.inchi2 = "InChI=1S/CH4/h1H4".into();
        assert!(verified(&check));
    }

    /// Travis's rule of 2026-11-12, end to end through compare_smiles.py: a
    /// heavy-atom mismatch is not verified; any hydrogen difference verifies
    /// in silence (team, 2026-11-19).
    #[test]
    fn a_declared_ligand_is_verified_on_heavy_atoms_alone() {
        let Some((uv, script_dir)) = heavy_atom_check_available() else {
            eprintln!(
                "skipping: no uv, resolver script or Python environment, or a \
                 compare_smiles.py from before the heavy-atom check"
            );
            return;
        };
        let run = |declared: &str, inferred: &[&str]| {
            let given = vec![declared_smiles("ligand", declared)];
            let inferred = inferred
                .iter()
                .map(|s| inferred_molecule(s, "LIG"))
                .collect();
            resolve_ligands(
                Some(&given),
                inferred,
                &[],
                &HashMap::new(),
                script_dir,
                &uv,
            )
            .unwrap()
            .1
        };

        // Benzene and pyridine, a fluoro- and a chloro-analogue: one InChI
        // /c layer each, and "verified" until the formula was compared too
        for (declared, inferred) in [
            ("c1ccccc1", "c1ccncc1"),
            ("OC(=O)c1ccccc1F", "OC(=O)c1ccccc1Cl"),
        ] {
            let warnings = run(declared, &[inferred]);
            assert_eq!(warnings.len(), 1, "{warnings:?}");
            assert!(warnings[0].starts_with("Unable to verify ligand [0]"));
        }

        // The acid declared, the carboxylate simulated
        assert!(run("CC(=O)O", &["CC(=O)[O-]"]).is_empty());

        // Octanoic acid declared, octenoic simulated: a saturation state,
        // which is hydrogens alone
        assert!(run("CCCCCCCC(=O)O", &["CCCCCC=CC(=O)O"]).is_empty());
    }

    /// An INFERRED ligand was declared by nobody, so the column must be NULL.
    ///
    /// It is synthesised with a SMILES that `mol_id.py` perceived from the
    /// coordinates, so anything asking the struct what was declared answers
    /// "smiles" -- which is what simulations 98331 and 98332 stored on
    /// 2026-09-09, on the first six rows the column ever held. Their submitter
    /// declared no `[[ligands]]` table at all.
    #[test]
    fn an_inferred_ligand_declares_nothing() {
        let Some((uv, script_dir)) = resolver_available() else {
            eprintln!("skipping: no uv, resolver script or Python environment");
            return;
        };

        let inferred = vec![InferredLigand {
            structure: crate::types::InferredLigandStructure {
                smiles: "CC=O".into(),
                formula: "C2H4O".into(),
                num_atoms: 7,
                num_heavy_atoms: 3,
                charge: 0,
                inchikey: "IKHGUXGNUITLKF-UHFFFAOYSA-N".into(),
                resname: "ACD".into(),
                skeleton_smiles: None,
            },
            name: crate::types::InferredLigandName {
                smiles_input: "CC=O".into(),
                cid: None,
                iupac_name: Some("acetaldehyde".into()),
                inchikey: None,
                wikidata_label: None,
                pubchem_title: None,
                best_name: Some("acetaldehyde".into()),
                name_source: None,
                common_name: None,
                formula: None,
                charge: None,
                synonyms: None,
            },
        }];

        let (ligands, _) =
            resolve_ligands(None, inferred, &[], &HashMap::new(), script_dir, &uv)
                .unwrap();

        assert_eq!(ligands.len(), 1);
        assert_eq!(ligands[0].name, "acetaldehyde");
        assert!(ligands[0].inchi.is_some(), "resolution still runs");
        assert_eq!(
            ligands[0].declared_identity, None,
            "nobody declared this ligand"
        );
    }

    // ── output_with_timeout (MDR-71) ──────────────────────────────────────

    #[test]
    fn output_with_timeout_returns_output_when_the_child_finishes() {
        let mut cmd = Command::new("sh");
        cmd.args(["-c", "echo out; echo err >&2"]);
        let out = output_with_timeout(&mut cmd, time::Duration::from_secs(10))
            .unwrap()
            .expect("should finish in time");
        assert!(out.status.success());
        assert_eq!(out.stdout, b"out\n");
        assert_eq!(out.stderr, b"err\n");
    }

    #[test]
    fn output_with_timeout_kills_the_whole_group() {
        // The shape of the hang: a wrapper waiting on a child that never
        // finishes. Both have to be gone afterwards, not just the wrapper.
        let dir = tempdir().unwrap();
        let pidfile = dir.path().join("grandchild.pid");
        let mut cmd = Command::new("sh");
        cmd.arg("-c")
            .arg(format!("sleep 300 & echo $! > {}; wait", pidfile.display()));

        let start = Instant::now();
        let out = output_with_timeout(&mut cmd, time::Duration::from_secs(1)).unwrap();
        assert!(out.is_none(), "should time out");
        assert!(start.elapsed() < time::Duration::from_secs(10));

        let pid = fs::read_to_string(&pidfile).unwrap();
        let alive = Command::new("kill")
            .args(["-0", pid.trim()])
            .stderr(Stdio::null())
            .status()
            .unwrap()
            .success();
        assert!(!alive, "the grandchild (pid {}) survived", pid.trim());
    }

    #[test]
    fn output_with_timeout_lets_the_group_clean_up_first() {
        // Xvfb's shape: a grandchild that removes its lock on SIGTERM. Sent
        // SIGKILL alone it never could (simulation-processing#33).
        let dir = tempdir().unwrap();
        let lock = dir.path().join("X150-lock");
        let mut cmd = Command::new("sh");
        cmd.arg("-c").arg(format!(
            "sh -c 'trap \"rm -f {0}; exit 0\" TERM; touch {0}; \
             while :; do sleep 1; done' & wait",
            lock.display()
        ));

        let out = output_with_timeout(&mut cmd, time::Duration::from_secs(1)).unwrap();
        assert!(out.is_none(), "should time out");
        assert!(
            !lock.exists(),
            "the lock was left: the group got no SIGTERM"
        );
    }

    #[test]
    fn stop_group_kills_what_ignores_sigterm() {
        // The cpptraj wrapper's shape: something that outlives SIGTERM still
        // has to be gone once the grace period is over.
        let dir = tempdir().unwrap();
        let pidfile = dir.path().join("stubborn.pid");
        let mut child = Command::new("sh")
            .arg("-c")
            .arg(format!(
                "sh -c 'trap \"\" TERM; while :; do sleep 1; done' & \
                 echo $! > {}; wait",
                pidfile.display()
            ))
            .process_group(0)
            .spawn()
            .unwrap();
        while !pidfile.exists() {
            thread::sleep(time::Duration::from_millis(20));
        }
        thread::sleep(time::Duration::from_millis(200)); // let the trap be set

        let start = Instant::now();
        stop_group(&mut child, time::Duration::from_secs(1));
        assert!(start.elapsed() < time::Duration::from_secs(5));

        // SIGKILL is delivered at once, but the pid lingers until it is
        // reaped, and its parent (the group leader) is dead too, so init
        // reaps it whenever it gets to it. `kill -0` succeeds on a zombie, so
        // wait briefly for the pid to be gone or a zombie: either is dead.
        let pid = fs::read_to_string(&pidfile).unwrap();
        let pid = pid.trim();
        let deadline = Instant::now() + time::Duration::from_secs(2);
        let mut dead = false;
        while Instant::now() < deadline {
            let out = Command::new("ps")
                .args(["-o", "stat=", "-p", pid])
                .output()
                .unwrap();
            let stat = String::from_utf8_lossy(&out.stdout);
            if stat.trim().is_empty() || stat.trim_start().starts_with('Z') {
                dead = true;
                break;
            }
            thread::sleep(time::Duration::from_millis(20));
        }
        assert!(dead, "pid {pid} outlived the grace period");
    }

    // ── helper-script time limit ──────────────────────────────────────────
    #[test]
    fn timeout_from_env_uses_the_default_when_unset() {
        let limit = timeout_from_env("MDR_TEST_TIMEOUT_UNSET", 42).unwrap();
        assert_eq!(limit, time::Duration::from_secs(42));
    }

    #[test]
    fn run_helper_reports_a_failing_script() {
        let mut cmd = Command::new("sh");
        cmd.args(["-c", "echo boom >&2; exit 3"]);
        let err = run_helper(&mut cmd, "Test helper").unwrap_err().to_string();
        assert!(err.contains("Command failed"), "{err}");
        assert!(err.contains("boom"), "{err}");
    }

    #[test]
    fn run_helper_succeeds_on_a_clean_exit() {
        let mut cmd = Command::new("true");
        run_helper(&mut cmd, "Test helper").unwrap();
    }

    // ---- place_chains: ligands declared by sequence ----

    /// One PDB line with an element, in the standard columns
    fn pdb_atom(
        serial: usize,
        name: &str,
        res: &str,
        num: i32,
        x: f64,
        el: &str,
    ) -> String {
        format!(
            "ATOM  {serial:>5} {name:<4} {res:>3} A{num:>4}    {x:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {el:>2}  ",
            0.0, 0.0
        )
    }

    /// MET-ALA bonded, then `ligand` lines; written to a temp full.pdb
    fn complex(dir: &Path, ligand: Vec<String>) -> PathBuf {
        let mut lines = vec![];
        let mut serial = 0;
        for (i, res) in ["MET", "ALA"].iter().enumerate() {
            for (name, dx, el) in [("N", 0.0, "N"), ("CA", 1.2, "C"), ("C", 2.47, "C")]
            {
                serial += 1;
                lines.push(pdb_atom(
                    serial,
                    name,
                    res,
                    i as i32 + 1,
                    3.8 * i as f64 + dx,
                    el,
                ));
            }
        }
        lines.extend(ligand);
        let path = dir.join("full.pdb");
        fs::write(&path, lines.join("\n") + "\nEND\n").unwrap();
        path
    }

    fn sequence_ligand(seq: &str) -> metadata::Ligand {
        metadata::Ligand {
            name: "peptide".to_string(),
            smiles: None,
            inchi: None,
            sequence: Some(seq.to_string()),
            sequence_type: Some(metadata::SequenceType::Protein),
        }
    }

    #[test]
    fn a_declared_peptide_is_matched_to_its_blob_by_composition() {
        // Gly-Gly as one residue LIG, as DDD writes a peptide
        let dir = tempfile::tempdir().unwrap();
        let blob = [
            ("N", "N"),
            ("CA", "C"),
            ("C", "C"),
            ("O", "O"),
            ("N1", "N"),
            ("CA1", "C"),
            ("C1", "C"),
            ("O1", "O"),
            ("OXT", "O"),
        ]
        .iter()
        .enumerate()
        .map(|(i, (n, el))| pdb_atom(100 + i, n, "LIG", 120, 40.0 + i as f64, el))
        .collect();
        let pdb = complex(dir.path(), blob);
        let structure = sequence::chains_from_pdb(&pdb).unwrap();
        assert_eq!(structure.len(), 1, "LIG is not a chain by itself");

        let ligands = vec![sequence_ligand("GG")];
        let (chains, by_ligand) =
            place_chains(&structure, Some(&ligands), &pdb).unwrap();
        assert_eq!(chains.len(), 2);
        assert_eq!(
            (chains[0].chain_order, chains[0].source.as_str()),
            (1, "structure")
        );
        assert_eq!(
            (chains[1].chain_order, chains[1].source.as_str()),
            (2, "declared")
        );
        assert_eq!(chains[1].residues, ["GLY", "GLY"]);
        assert_eq!(chains[1].first_residue, None);
        assert_eq!(by_ligand.get(&0), Some(&2));

        let wrong = vec![sequence_ligand("GA")];
        let err = place_chains(&structure, Some(&wrong), &pdb)
            .unwrap_err()
            .to_string();
        assert!(err.contains("C5 N2 O3"), "{err}");
    }

    fn nucleic_ligand(seq: &str, kind: metadata::SequenceType) -> metadata::Ligand {
        metadata::Ligand {
            name: "strand".to_string(),
            smiles: None,
            inchi: None,
            sequence: Some(seq.to_string()),
            sequence_type: Some(kind),
        }
    }

    /// LIG lines of `formula` (element, count), as DDD writes a ligand.
    /// Consecutive lines of one residue name read as one molecule
    /// (`find_blobs`), so a second molecule beside it needs another name
    fn blob_lines(formula: &[(&str, usize)], first: usize, num: i32) -> Vec<String> {
        named_blob_lines("LIG", formula, first, num)
    }

    fn named_blob_lines(
        res: &str,
        formula: &[(&str, usize)],
        first: usize,
        num: i32,
    ) -> Vec<String> {
        let mut out = vec![];
        let mut serial = first;
        for (el, n) in formula {
            for i in 0..*n {
                out.push(pdb_atom(
                    serial,
                    &format!("{el}{i}"),
                    res,
                    num,
                    40.0 + serial as f64,
                    el,
                ));
                serial += 1;
            }
        }
        out
    }

    #[test]
    fn a_declared_dna_strand_is_matched_to_its_blob() {
        // DA-DG with its 5' phosphate: C20 N10 O12 P2
        let dir = tempfile::tempdir().unwrap();
        let pdb = complex(
            dir.path(),
            blob_lines(&[("C", 20), ("N", 10), ("O", 12), ("P", 2)], 100, 200),
        );
        let structure = sequence::chains_from_pdb(&pdb).unwrap();
        let ligands = vec![nucleic_ligand("AG", metadata::SequenceType::Dna)];
        let (chains, by_ligand) =
            place_chains(&structure, Some(&ligands), &pdb).unwrap();
        assert_eq!(chains.len(), 2);
        assert_eq!(chains[1].polymer_type, "dna");
        assert_eq!(chains[1].residues, ["DA", "DG"]);
        assert_eq!(chains[1].source, "declared");
        assert_eq!(by_ligand.get(&0), Some(&2));
    }

    #[test]
    fn a_dna_strand_without_its_5_prime_phosphate_is_matched_too() {
        // 3bbb: DA-DG, no 5' phosphate, C20 N10 O9 P1
        let dir = tempfile::tempdir().unwrap();
        let pdb = complex(
            dir.path(),
            blob_lines(&[("C", 20), ("N", 10), ("O", 9), ("P", 1)], 100, 200),
        );
        let structure = sequence::chains_from_pdb(&pdb).unwrap();
        let ligands = vec![nucleic_ligand("(DA)(DG)", metadata::SequenceType::Dna)];
        let (chains, _) = place_chains(&structure, Some(&ligands), &pdb).unwrap();
        assert_eq!(chains[1].residues, ["DA", "DG"]);
    }

    #[test]
    fn a_declared_rna_strand_is_matched_to_its_blob() {
        // 6p7q: A-A with its 5' phosphate, C20 N10 O13 P2
        let dir = tempfile::tempdir().unwrap();
        let pdb = complex(
            dir.path(),
            blob_lines(&[("C", 20), ("N", 10), ("O", 13), ("P", 2)], 100, 200),
        );
        let structure = sequence::chains_from_pdb(&pdb).unwrap();
        let ligands = vec![nucleic_ligand("AA", metadata::SequenceType::Rna)];
        let (chains, _) = place_chains(&structure, Some(&ligands), &pdb).unwrap();
        assert_eq!(chains[1].polymer_type, "rna");
        assert_eq!(chains[1].residues, ["A", "A"]);
    }

    #[test]
    fn the_same_letters_as_dna_do_not_match_an_rna_blob() {
        // A-A RNA atoms; declared as DNA (two O fewer) it must be refused
        let dir = tempfile::tempdir().unwrap();
        let pdb = complex(
            dir.path(),
            blob_lines(&[("C", 20), ("N", 10), ("O", 13), ("P", 2)], 100, 200),
        );
        let structure = sequence::chains_from_pdb(&pdb).unwrap();
        let ligands = vec![nucleic_ligand("AA", metadata::SequenceType::Dna)];
        assert!(place_chains(&structure, Some(&ligands), &pdb).is_err());
    }

    #[test]
    fn a_strand_with_no_matching_blob_names_both_formulas() {
        let dir = tempfile::tempdir().unwrap();
        let pdb = complex(
            dir.path(),
            blob_lines(&[("C", 5), ("N", 1), ("O", 2)], 100, 200),
        );
        let structure = sequence::chains_from_pdb(&pdb).unwrap();
        let ligands = vec![nucleic_ligand("AG", metadata::SequenceType::Dna)];
        let err = place_chains(&structure, Some(&ligands), &pdb)
            .unwrap_err()
            .to_string();
        assert!(err.contains("C20 N10 O12 P2"), "{err}");
        assert!(err.contains(" or "), "{err}");
        assert!(err.contains("C20 N10 O9 P1"), "{err}");
        assert!(!err.contains("not supported yet"), "{err}");
    }

    #[test]
    fn two_strands_take_two_different_blobs() {
        // Two identical A-A blobs, two declared strands: one each
        let dir = tempfile::tempdir().unwrap();
        let mut lig =
            blob_lines(&[("C", 20), ("N", 10), ("O", 13), ("P", 2)], 100, 200);
        lig.extend(named_blob_lines(
            "LI2",
            &[("C", 20), ("N", 10), ("O", 13), ("P", 2)],
            200,
            201,
        ));
        let pdb = complex(dir.path(), lig);
        let structure = sequence::chains_from_pdb(&pdb).unwrap();
        let ligands = vec![
            nucleic_ligand("AA", metadata::SequenceType::Rna),
            nucleic_ligand("AA", metadata::SequenceType::Rna),
        ];
        let (chains, by_ligand) =
            place_chains(&structure, Some(&ligands), &pdb).unwrap();
        assert_eq!(chains.len(), 3);
        assert_ne!(by_ligand.get(&0), by_ligand.get(&1));
        // A third strand finds no unused blob
        let three = vec![
            nucleic_ligand("AA", metadata::SequenceType::Rna),
            nucleic_ligand("AA", metadata::SequenceType::Rna),
            nucleic_ligand("AA", metadata::SequenceType::Rna),
        ];
        assert!(place_chains(&structure, Some(&three), &pdb).is_err());
    }

    #[test]
    fn a_peptide_and_a_strand_in_one_structure_each_find_theirs() {
        let dir = tempfile::tempdir().unwrap();
        let mut lig = blob_lines(&[("C", 4), ("N", 2), ("O", 3)], 100, 200); // Gly-Gly
        lig.extend(named_blob_lines(
            "LI2",
            &[("C", 20), ("N", 10), ("O", 13), ("P", 2)],
            200,
            201,
        )); // A-A RNA
        let pdb = complex(dir.path(), lig);
        let structure = sequence::chains_from_pdb(&pdb).unwrap();
        let ligands = vec![
            nucleic_ligand("AA", metadata::SequenceType::Rna),
            sequence_ligand("GG"),
        ];
        let (chains, by_ligand) =
            place_chains(&structure, Some(&ligands), &pdb).unwrap();
        assert_eq!(chains.len(), 3);
        let rna = &chains[*by_ligand.get(&0).unwrap() as usize - 1];
        let pep = &chains[*by_ligand.get(&1).unwrap() as usize - 1];
        assert_eq!(rna.polymer_type, "rna");
        assert_eq!(pep.residues, ["GLY", "GLY"]);
    }

    #[test]
    fn a_declared_peptide_the_splitter_found_is_that_chain() {
        let dir = tempfile::tempdir().unwrap();
        let pdb = complex(dir.path(), vec![]);
        let structure = sequence::chains_from_pdb(&pdb).unwrap();
        let ligands = vec![sequence_ligand("MA")];
        let (chains, by_ligand) =
            place_chains(&structure, Some(&ligands), &pdb).unwrap();
        assert_eq!(chains.len(), 1);
        assert_eq!(by_ligand.get(&0), Some(&1));
    }

    #[test]
    fn declared_caps_and_codes() {
        let c = declared_chain("(ACE)S(SEP)A(NH2)", metadata::SequenceType::Protein)
            .unwrap();
        assert_eq!(c.residues, ["SER", "SEP", "ALA"]);
        assert_eq!(c.sequence, "SSA");
        assert_eq!(c.n_terminal_cap.as_deref(), Some("ACE"));
        assert_eq!(c.c_terminal_cap.as_deref(), Some("NH2"));
        assert!(declared_chain("SXA", metadata::SequenceType::Protein).is_err());
    }

    /// The file set's identifier is a fixed-size digest of the sorted MD5s,
    /// the same whatever order the files come in and the same length for
    /// 3 files or 300.
    #[test]
    fn unique_file_hash_is_a_digest_of_the_sorted_md5s() {
        let a = "0cc175b9c0f1b6a831c399e269772661".to_string();
        let b = "92eb5ffee6ae2fec3ad71c777531578f".to_string();
        let few = vec![a.clone(), b.clone()];
        let digest = unique_file_hash(&few);
        assert_eq!(digest.len(), 64);
        assert!(digest.chars().all(|c| c.is_ascii_hexdigit()));

        // `printf '%s' "$a,$b" | sha256sum`: independent of sha2, so a
        // dependency bump cannot change the stored strings unnoticed
        assert_eq!(
            digest,
            "ba0bc0b28b19a838dda280b5223690ccfd4a1bd50361c416dcff46e60a6fed5a"
        );

        let many: Vec<String> = (0..100).map(|i| format!("{i:032x}")).collect();
        assert_eq!(unique_file_hash(&many).len(), 64);
        assert!(many.join(",").len() > 2704);
        assert_ne!(unique_file_hash(&many), digest);
    }

    /// The three SHA-256 strings the database keys on, pinned to
    /// `sha256sum`'s output: `md_simulation.unique_file_hash_string`
    /// (`unique_file_hash`, above), `md_polymer.residues_hash`
    /// (`import::residues_hash`) and file checksums (`sha256_of_file`). If
    /// one changes, an import no longer finds the rows it made before and
    /// writes duplicates.
    #[test]
    fn sha256_strings_match_sha256sum() {
        let codes = |s: &[&str]| s.iter().map(|c| c.to_string()).collect::<Vec<_>>();
        assert_eq!(
            crate::import::residues_hash(&codes(&["ALA", "GLY", "SER"])),
            "63b3cf80d5e087c26e9c9bea0ba797ae59489bf46ae4996ab8b53175bcb9c59a"
        );
        assert_eq!(
            crate::import::residues_hash(&[]),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );

        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("abc.txt");
        fs::write(&file, "abc").unwrap();
        assert_eq!(
            sha256_of_file(&file).unwrap(),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
    }
}

// --------------------------------------------------
/// `place_ligands`: InChIKey, first block, then InChI connectivity
/// (Ken's decision of 2026-11-05 on the 52 unplaced staging ligands)
#[cfg(test)]
mod place_ligands_tests {
    use super::{
        InferredLigandStructure, LigandResidues, MmcifImportInput, Placement,
        StoredLigand, ligand_copies, mmcif_writer, place_ligands, same_connectivity,
    };
    use anyhow::{Result, bail};
    use std::{cell::RefCell, collections::HashMap, path::PathBuf};

    const NADP_KEY: &str = "XJLXINKUBYWONI-NNYOXOHSSA-N";
    const NAP_KEY: &str = "SNZSFAQYVLPEBZ-GUKBWVDBSA-N";

    fn stored(name: &str, smiles: Option<&str>, key: Option<&str>) -> StoredLigand {
        StoredLigand {
            id: 0,
            name: name.to_string(),
            smiles: smiles.map(String::from),
            inchikey: key.map(String::from),
        }
    }

    fn residues(found: &[(&str, &str, &str)]) -> LigandResidues {
        let mut r = LigandResidues::default();
        for (key, resname, smiles) in found {
            r.resname_of.insert(key.to_string(), resname.to_string());
            r.smiles_of.insert(key.to_string(), smiles.to_string());
        }
        r
    }

    /// A comparator that answers from a fixed list and records its calls
    struct Stub {
        same: Vec<(&'static str, &'static str)>,
        calls: RefCell<Vec<(String, String)>>,
    }

    impl Stub {
        fn new(same: &[(&'static str, &'static str)]) -> Self {
            Self {
                same: same.to_vec(),
                calls: RefCell::new(vec![]),
            }
        }
        fn call(&self, a: &str, b: &str) -> Result<bool> {
            self.calls.borrow_mut().push((a.to_string(), b.to_string()));
            Ok(self.same.iter().any(|(x, y)| *x == a && *y == b))
        }
    }

    fn place(stored: Vec<StoredLigand>, r: &LigandResidues, stub: &Stub) -> Placement {
        place_ligands(stored, r, &mut |a, b| stub.call(a, b))
    }

    #[test]
    fn the_whole_key_places_without_comparing() {
        let r = residues(&[(NAP_KEY, "NAP", "nap-smiles")]);
        let stub = Stub::new(&[]);
        let out = place(vec![stored("NADP", Some("s"), Some(NAP_KEY))], &r, &stub);
        assert_eq!(out.ligands.len(), 1);
        assert_eq!(out.ligands[0].resname, "NAP");
        assert!(out.unplaced.is_empty() && out.by_connectivity.is_empty());
        assert!(stub.calls.borrow().is_empty());
    }

    #[test]
    fn the_first_block_places_without_comparing() {
        let r = residues(&[("SNZSFAQYVLPEBZ-XXXXXXXXXX-N", "NAP", "nap")]);
        let stub = Stub::new(&[]);
        let out = place(vec![stored("NADP", Some("s"), Some(NAP_KEY))], &r, &stub);
        assert_eq!(out.ligands[0].resname, "NAP");
        assert!(stub.calls.borrow().is_empty());
    }

    #[test]
    fn connectivity_places_what_the_keys_miss() {
        let r = residues(&[(NAP_KEY, "NAP", "nap-protonated")]);
        let stub = Stub::new(&[("nadp-neutral", "nap-protonated")]);
        let out = place(
            vec![stored("NADP", Some("nadp-neutral"), Some(NADP_KEY))],
            &r,
            &stub,
        );
        assert_eq!(out.ligands.len(), 1);
        assert_eq!(out.ligands[0].resname, "NAP");
        assert_eq!(
            out.by_connectivity,
            vec![("NADP".to_string(), "NAP".to_string())]
        );
        assert!(out.unplaced.is_empty());
    }

    #[test]
    fn a_placed_ligand_keeps_its_own_smiles_and_key() {
        let r = residues(&[(NAP_KEY, "NAP", "nap-protonated")]);
        let stub = Stub::new(&[("nadp-neutral", "nap-protonated")]);
        let out = place(
            vec![stored("NADP", Some("nadp-neutral"), Some(NADP_KEY))],
            &r,
            &stub,
        );
        assert_eq!(out.ligands[0].smiles.as_deref(), Some("nadp-neutral"));
        assert_eq!(out.ligands[0].inchikey.as_deref(), Some(NADP_KEY));
        assert_eq!(out.ligands[0].name, "NADP");
    }

    #[test]
    fn no_match_is_unplaced() {
        let r = residues(&[(NAP_KEY, "NAP", "nap")]);
        let stub = Stub::new(&[]);
        let out = place(vec![stored("X", Some("x"), Some(NADP_KEY))], &r, &stub);
        assert!(out.ligands.is_empty());
        assert_eq!(out.unplaced, vec!["X"]);
        assert_eq!(stub.calls.borrow().len(), 1);
    }

    #[test]
    fn two_residue_names_matching_is_ambiguous_and_unplaced() {
        let r = residues(&[
            ("AAAAAAAAAAAAAA-A-N", "LIG", "a"),
            ("BBBBBBBBBBBBBB-B-N", "UNK", "b"),
        ]);
        let stub = Stub::new(&[("x", "a"), ("x", "b")]);
        let out = place(vec![stored("X", Some("x"), Some(NADP_KEY))], &r, &stub);
        assert!(out.ligands.is_empty());
        assert_eq!(out.unplaced, vec!["X"]);
        assert!(out.by_connectivity.is_empty());
    }

    #[test]
    fn two_matches_with_one_residue_name_place() {
        // two copies of one cofactor, perceived with different protonation
        let r = residues(&[
            ("AAAAAAAAAAAAAA-A-N", "NAP", "a"),
            ("BBBBBBBBBBBBBB-B-N", "NAP", "b"),
        ]);
        let stub = Stub::new(&[("x", "a"), ("x", "b")]);
        let out = place(vec![stored("X", Some("x"), Some(NADP_KEY))], &r, &stub);
        assert_eq!(out.ligands[0].resname, "NAP");
    }

    #[test]
    fn a_ligand_without_a_key_is_not_compared() {
        // its SMILES could not be read: a data fix, not a placement
        let r = residues(&[(NAP_KEY, "NAP", "nap")]);
        let stub = Stub::new(&[("bad", "nap")]);
        let out = place(vec![stored("unknown", Some("bad"), None)], &r, &stub);
        assert_eq!(out.unplaced, vec!["unknown"]);
        assert!(stub.calls.borrow().is_empty());
    }

    #[test]
    fn a_ligand_with_neither_key_nor_smiles_is_skipped() {
        let stub = Stub::new(&[]);
        let out = place(
            vec![stored("peptide", None, None)],
            &LigandResidues::default(),
            &stub,
        );
        assert_eq!(out, Placement::default());
    }

    #[test]
    fn a_key_without_smiles_cannot_be_compared() {
        let r = residues(&[(NAP_KEY, "NAP", "nap")]);
        let stub = Stub::new(&[]);
        let out = place(vec![stored("X", None, Some(NADP_KEY))], &r, &stub);
        assert_eq!(out.unplaced, vec!["X"]);
        assert!(stub.calls.borrow().is_empty());
    }

    #[test]
    fn a_failed_comparison_counts_as_no_match() {
        let r = residues(&[(NAP_KEY, "NAP", "nap")]);
        let out = place_ligands(
            vec![stored("X", Some("x"), Some(NADP_KEY))],
            &r,
            &mut |_, _| bail!("compare_smiles.py crashed"),
        );
        assert_eq!(out.unplaced, vec!["X"]);
    }

    #[test]
    fn residues_are_compared_in_key_order() {
        let r = residues(&[
            ("CCCCCCCCCCCCCC-C-N", "C", "c"),
            ("AAAAAAAAAAAAAA-A-N", "A", "a"),
        ]);
        let stub = Stub::new(&[]);
        place(vec![stored("X", Some("x"), Some(NADP_KEY))], &r, &stub);
        let seen: Vec<String> =
            stub.calls.borrow().iter().map(|(_, b)| b.clone()).collect();
        assert_eq!(seen, vec!["a", "c"]);
    }

    #[test]
    fn placed_ligands_carry_their_row_ids_and_unplaced_do_not() {
        let r = residues(&[(NAP_KEY, "NAP", "nap")]);
        let stub = Stub::new(&[]);
        let mut nadp = stored("NADP", Some("s"), Some(NAP_KEY));
        nadp.id = 104462;
        let mut other = stored("other", Some("x"), Some("NOMATCHNOMATCH-UHFFFAOYSA-N"));
        other.id = 104463;
        let out = place(vec![nadp, other], &r, &stub);
        assert_eq!(out.placed_ids, vec![(104462, "NAP".to_string())]);
        assert_eq!(out.unplaced, vec!["other".to_string()]);
    }

    #[test]
    fn ligand_copies_come_from_the_residues_of_the_placed_name() {
        let counts = mmcif_writer::MmcifCounts {
            num_atoms: 0,
            num_entities: 0,
            num_chains: 0,
            num_links: 0,
            residues_by_comp: std::collections::BTreeMap::from([
                ("BNZ".to_string(), 21),
                ("LI0".to_string(), 21),
                ("NA".to_string(), 4),
            ]),
        };
        let placed = vec![
            (1, "BNZ".to_string()),
            (2, "LI0".to_string()),
            // Placed on a name the full structure lacks: left uncounted
            (3, "XXX".to_string()),
        ];
        assert_eq!(
            ligand_copies(&placed, &counts),
            vec![(1, Some(21)), (2, Some(21)), (3, None)]
        );
    }

    #[test]
    fn old_residue_maps_without_smiles_place_by_key_only() {
        let mut r = LigandResidues::default();
        r.resname_of.insert(NAP_KEY.into(), "NAP".into());
        let stub = Stub::new(&[]);
        let out = place(
            vec![
                stored("NADP", Some("s"), Some(NAP_KEY)),
                stored("Y", Some("y"), Some(NADP_KEY)),
            ],
            &r,
            &stub,
        );
        assert_eq!(out.ligands.len(), 1);
        assert_eq!(out.unplaced, vec!["Y"]);
        assert!(stub.calls.borrow().is_empty());
    }

    #[test]
    fn several_ligands_keep_their_order() {
        let r = residues(&[
            (NAP_KEY, "NAP", "nap"),
            ("ZZZZZZZZZZZZZZ-Z-N", "ATP", "atp"),
        ]);
        let stub = Stub::new(&[("atp-stored", "atp")]);
        let out = place(
            vec![
                stored("NADP", Some("s"), Some(NAP_KEY)),
                stored("lost", Some("l"), Some("LLLLLLLLLLLLLL-L-N")),
                stored("ATP", Some("atp-stored"), Some("YYYYYYYYYYYYYY-Y-N")),
            ],
            &r,
            &stub,
        );
        let names: Vec<&str> = out.ligands.iter().map(|l| l.name.as_str()).collect();
        assert_eq!(names, vec!["NADP", "ATP"]);
        assert_eq!(out.unplaced, vec!["lost"]);
        assert_eq!(
            out.by_connectivity,
            vec![("ATP".to_string(), "ATP".to_string())]
        );
    }

    // --- the topology's skeleton ---

    fn with_skeleton(
        mut r: LigandResidues,
        key: &str,
        skeleton: &str,
    ) -> LigandResidues {
        r.skeleton_of.insert(key.into(), skeleton.into());
        r
    }

    #[test]
    fn a_misread_residue_is_placed_by_its_skeleton() {
        let r = with_skeleton(residues(&[("K1", "MOL", "misread")]), "K1", "skeleton");
        let stub = Stub::new(&[("right", "skeleton")]);
        let out = place(vec![stored("LIG", Some("right"), Some("K2"))], &r, &stub);
        assert_eq!(out.ligands[0].resname, "MOL");
        assert_eq!(out.ligands[0].smiles.as_deref(), Some("right"));
        assert_eq!(
            out.by_connectivity,
            [("LIG".to_string(), "MOL".to_string())]
        );
    }

    #[test]
    fn a_skeleton_that_differs_does_not_place() {
        let r = with_skeleton(residues(&[("K1", "MOL", "misread")]), "K1", "skeleton");
        let out = place(
            vec![stored("LIG", Some("wrong"), Some("K2"))],
            &r,
            &Stub::new(&[]),
        );
        assert_eq!(out.unplaced, ["LIG"]);
        assert!(out.ligands.is_empty());
    }

    #[test]
    fn a_skeleton_is_not_asked_about_when_the_smiles_matches() {
        let r = with_skeleton(residues(&[("K1", "MOL", "found")]), "K1", "skeleton");
        let stub = Stub::new(&[("right", "found")]);
        place(vec![stored("LIG", Some("right"), Some("K2"))], &r, &stub);
        assert_eq!(stub.calls.borrow().len(), 1);
    }

    #[test]
    fn a_skeleton_answers_when_the_smiles_cannot_be_compared() {
        let r = with_skeleton(residues(&[("K1", "MOL", "broken")]), "K1", "skeleton");
        let out = place_ligands(
            vec![stored("LIG", Some("right"), Some("K2"))],
            &r,
            &mut |_, b| if b == "broken" { bail!("no") } else { Ok(true) },
        );
        assert_eq!(out.ligands.len(), 1);
    }

    #[test]
    fn one_skeleton_on_two_residue_names_does_not_place() {
        let r = residues(&[("K1", "AAA", "m1"), ("K3", "BBB", "m2")]);
        let r = with_skeleton(with_skeleton(r, "K1", "s"), "K3", "s");
        let stub = Stub::new(&[("right", "s")]);
        let out = place(vec![stored("LIG", Some("right"), Some("K2"))], &r, &stub);
        assert_eq!(out.unplaced, ["LIG"]);
    }

    // --- the residue maps and mmcif-input.json ---

    fn found(key: &str, resname: &str, smiles: &str) -> InferredLigandStructure {
        InferredLigandStructure {
            smiles: smiles.into(),
            formula: String::new(),
            num_atoms: 0,
            num_heavy_atoms: 0,
            charge: 0,
            inchikey: key.into(),
            resname: resname.into(),
            skeleton_smiles: None,
        }
    }

    #[test]
    fn residues_from_found_keep_name_and_smiles() {
        let list = [found("K1", "LIG", "C"), found("K2", "NAP", "CC")];
        let r = LigandResidues::from_found(&list);
        assert_eq!(
            r.resname_of,
            HashMap::from([("K1".into(), "LIG".into()), ("K2".into(), "NAP".into())])
        );
        assert_eq!(
            r.smiles_of,
            HashMap::from([("K1".into(), "C".into()), ("K2".into(), "CC".into())])
        );
    }

    #[test]
    fn residues_from_found_keep_a_skeleton_where_there_is_one() {
        let mut one = found("K1", "LIG", "C");
        one.skeleton_smiles = Some("[C]".into());
        let r = LigandResidues::from_found(&[one, found("K2", "NAP", "CC")]);
        assert_eq!(
            r.skeleton_of,
            HashMap::from([("K1".to_string(), "[C]".to_string())])
        );
        // and mmcif-input.json is as before without any
        let plain = LigandResidues::from_found(&[found("K2", "NAP", "CC")]);
        let value = serde_json::to_value(&plain).unwrap();
        assert!(value.get("skeleton_of").is_none());
    }

    #[test]
    fn mmcif_input_written_before_smiles_still_loads() {
        let old = r#"{"title": "t", "resname_of": {"K1": "LIG"}}"#;
        let input: MmcifImportInput = serde_json::from_str(old).unwrap();
        assert_eq!(input.residues.resname_of["K1"], "LIG");
        assert!(input.residues.smiles_of.is_empty());
    }

    #[test]
    fn mmcif_input_keeps_its_flat_keys() {
        let input = MmcifImportInput {
            title: "t".into(),
            residues: LigandResidues::from_found(&[found("K1", "LIG", "C")]),
        };
        let value = serde_json::to_value(&input).unwrap();
        assert_eq!(value["resname_of"]["K1"], "LIG");
        assert_eq!(value["smiles_of"]["K1"], "C");
        assert!(value.get("residues").is_none());
    }

    // --- the real comparison on the staging cases ---

    /// The 21 staging cases (tests/inputs/mmcif/connectivity-pairs.tsv)
    /// through simulation-processing's compare_smiles.py. Needs SCRIPT_DIR
    /// (simulation-processing/python) and uv:
    /// SCRIPT_DIR=... cargo test -p mdr-process -- --ignored connectivity
    #[test]
    #[ignore = "needs compare_smiles.py: SCRIPT_DIR=... cargo test -p mdr-process -- --ignored connectivity"]
    fn connectivity_of_the_staging_cases() {
        let script_dir =
            PathBuf::from(std::env::var("SCRIPT_DIR").expect("SCRIPT_DIR"));
        let uv = which::which("uv").expect("uv");
        let text = std::fs::read_to_string(
            PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                .join("tests/inputs/mmcif/connectivity-pairs.tsv"),
        )
        .unwrap();
        let mut checked = 0;
        for line in text.lines().filter(|l| !l.starts_with('#')).skip(1) {
            let f: Vec<&str> = line.split('\t').collect();
            let got = same_connectivity(f[2], f[4], &script_dir, &uv).unwrap();
            assert_eq!(got, f[5] == "true", "sim {} {} vs {}", f[0], f[1], f[3]);
            checked += 1;
        }
        assert_eq!(checked, 21);
    }

    /// A stored SMILES against a skeleton, through the real script
    #[test]
    #[ignore = "needs compare_smiles.py: SCRIPT_DIR=... cargo test -p mdr-process -- --ignored connectivity"]
    fn connectivity_of_a_skeleton() {
        let script_dir =
            PathBuf::from(std::env::var("SCRIPT_DIR").expect("SCRIPT_DIR"));
        let uv = which::which("uv").expect("uv");
        let same =
            |a: &str, b: &str| same_connectivity(a, b, &script_dir, &uv).unwrap();
        // methanesulfonamide; MDR00008187's nitrogen of four bonds
        assert!(same("CS(=O)(=O)N", "[C]-[S](-[O])(-[O])-[N]"));
        assert!(same("C[NH]1CCOCC1", "[C]-[N]1-[C]-[C]-[O]-[C]-[C]-1"));
        assert!(!same("CS(=O)(=O)N", "[C]-[S](-[O])-[O]-[N]"));
    }

    // --- ligand_residues_min_or_full -----------------------------------------

    /// A finder answering per file name, recording what it was asked
    fn finder<'a>(
        answers: &'a [(&'a str, Result<LigandResidues, &'a str>)],
        asked: &'a RefCell<Vec<String>>,
    ) -> impl FnMut(&std::path::Path) -> Result<LigandResidues> + 'a {
        move |p| {
            let name = p.file_name().unwrap().to_string_lossy().to_string();
            asked.borrow_mut().push(name.clone());
            match answers.iter().find(|(n, _)| *n == name) {
                Some((_, Ok(r))) => Ok(r.clone()),
                Some((_, Err(e))) => bail!("{e}"),
                None => bail!("no such file"),
            }
        }
    }

    fn mol() -> LigandResidues {
        residues(&[(NAP_KEY, "MOL", "c1ccccc1")])
    }

    fn min_or_full(
        answers: &[(&str, Result<LigandResidues, &str>)],
    ) -> (LigandResidues, &'static str, Vec<String>) {
        let asked = RefCell::new(vec![]);
        let mut f = finder(answers, &asked);
        let (r, from) = super::ligand_residues_min_or_full(
            &PathBuf::from("minimal.pdb"),
            &PathBuf::from("full.pdb"),
            &mut f,
        );
        drop(f);
        (r, from, asked.into_inner())
    }

    #[test]
    fn residues_from_minimal_when_it_has_the_ligand() {
        let (r, from, asked) =
            min_or_full(&[("minimal.pdb", Ok(mol())), ("full.pdb", Ok(mol()))]);
        assert_eq!((from, r), ("minimal", mol()));
        assert_eq!(asked, vec!["minimal.pdb"]); // full.pdb not read
    }

    #[test]
    fn residues_from_full_when_minimal_lost_the_ligand() {
        // MISATO: MOL stripped from minimal.pdb, present in full.pdb
        let (r, from, asked) = min_or_full(&[
            ("minimal.pdb", Ok(LigandResidues::default())),
            ("full.pdb", Ok(mol())),
        ]);
        assert_eq!((from, r), ("full", mol()));
        assert_eq!(asked, vec!["minimal.pdb", "full.pdb"]);
    }

    #[test]
    fn residues_from_full_when_minimal_fails() {
        // mol_id.py exits non-zero on a structure with no ligand-like residue
        let (r, from, _) = min_or_full(&[
            ("minimal.pdb", Err("No ligand-like residue found")),
            ("full.pdb", Ok(mol())),
        ]);
        assert_eq!((from, r), ("full", mol()));
    }

    #[test]
    fn residues_none_when_neither_has_a_ligand() {
        let (r, from, asked) = min_or_full(&[
            ("minimal.pdb", Err("No ligand-like residue found")),
            ("full.pdb", Ok(LigandResidues::default())),
        ]);
        assert_eq!((from, r), ("none", LigandResidues::default()));
        assert_eq!(asked.len(), 2);
    }

    #[test]
    fn residues_none_when_both_fail() {
        let (r, from, _) =
            min_or_full(&[("minimal.pdb", Err("boom")), ("full.pdb", Err("boom"))]);
        assert_eq!((from, r), ("none", LigandResidues::default()));
    }

    #[test]
    fn residues_from_full_place_the_ligand() {
        // the fallback's names place a stored ligand by its InChIKey, as
        // minimal's would have
        let (r, from, _) = min_or_full(&[
            ("minimal.pdb", Ok(LigandResidues::default())),
            ("full.pdb", Ok(mol())),
        ]);
        assert_eq!(from, "full");
        let out = place(
            vec![stored("lig", Some("c1ccccc1"), Some(NAP_KEY))],
            &r,
            &Stub::new(&[]),
        );
        assert!(out.unplaced.is_empty(), "{:?}", out.unplaced);
        assert_eq!(out.ligands.len(), 1);
    }
}

// --------------------------------------------------
#[cfg(test)]
mod convert_env_tests {
    use super::*;
    use tempfile::tempdir;

    // ----------------------------------------------------------------
    // 0.34.0: the conversion script's cpptraj and interpreter, in place of
    // the simproc conda env.

    #[test]
    fn cpptraj_from_the_environment_variable() {
        let tmp = tempdir().unwrap();
        let fake = fake_tool(
            tmp.path(),
            "cpptraj",
            "echo 'CPPTRAJ: Version V6.4.4 (GitHub)'",
        );
        let found = find_cpptraj(Some(fake.clone().into_os_string())).unwrap();
        assert_eq!(found, fake);
    }

    #[test]
    fn cpptraj_variable_naming_a_missing_file_is_refused() {
        let err = find_cpptraj(Some("/no/such/dir/cpptraj".into()))
            .unwrap_err()
            .to_string();
        assert!(err.contains(CPPTRAJ_ENV), "{err}");
        assert!(err.contains("/no/such/dir/cpptraj"), "{err}");
    }

    #[test]
    fn cpptraj_that_fails_its_version_check_is_refused() {
        let tmp = tempdir().unwrap();
        let fake = fake_tool(
            tmp.path(),
            "cpptraj",
            "echo 'libnetcdf.so.19: cannot open' >&2; exit 127",
        );
        let err = find_cpptraj(Some(fake.into_os_string()))
            .unwrap_err()
            .to_string();
        assert!(err.contains("--version failed"), "{err}");
        assert!(err.contains("libnetcdf"), "{err}");
    }

    #[test]
    fn cpptraj_that_cannot_be_executed_is_refused() {
        let tmp = tempdir().unwrap();
        let not_exec = tmp.path().join("cpptraj");
        fs::write(&not_exec, "not a program").unwrap();
        let err = find_cpptraj(Some(not_exec.into_os_string()))
            .unwrap_err()
            .to_string();
        assert!(err.contains("Could not run cpptraj"), "{err}");
    }

    #[test]
    fn an_empty_cpptraj_variable_means_look_on_path() {
        // Either PATH has one (and it runs), or the message says how to get one.
        match find_cpptraj(Some("".into())) {
            Ok(path) => assert_eq!(path, which("cpptraj").unwrap()),
            Err(e) => {
                let e = e.to_string();
                assert!(e.contains("Failed to find cpptraj"), "{e}");
                assert!(e.contains("github.com/Amber-MD/cpptraj"), "{e}");
                assert!(e.contains(CPPTRAJ_ENV), "{e}");
            }
        }
    }

    /// The real cpptraj named by MDREPO_CPPTRAJ, when the host has one
    #[test]
    fn a_real_cpptraj_passes_the_check() {
        let Some(real) = env::var_os(CPPTRAJ_ENV).filter(|v| !v.is_empty()) else {
            eprintln!("skipping: {CPPTRAJ_ENV} not set");
            return;
        };
        assert_eq!(
            find_cpptraj(Some(real.clone())).unwrap(),
            PathBuf::from(real)
        );
    }

    #[test]
    fn path_puts_cpptraj_directory_first() {
        let path = path_with_cpptraj(
            Path::new("/opt/cpptraj-6.4.4/bin/cpptraj"),
            Some("/usr/local/bin:/usr/bin".into()),
        )
        .unwrap();
        let dirs: Vec<_> = env::split_paths(&path).collect();
        assert_eq!(
            dirs,
            [
                PathBuf::from("/opt/cpptraj-6.4.4/bin"),
                PathBuf::from("/usr/local/bin"),
                PathBuf::from("/usr/bin")
            ]
        );
    }

    #[test]
    fn path_with_no_path_variable_is_just_cpptraj_directory() {
        let path =
            path_with_cpptraj(Path::new("/opt/cpptraj/bin/cpptraj"), None).unwrap();
        let dirs: Vec<_> = env::split_paths(&path)
            .filter(|d| !d.as_os_str().is_empty())
            .collect();
        assert_eq!(dirs, [PathBuf::from("/opt/cpptraj/bin")]);
    }

    #[test]
    fn a_relative_cpptraj_directory_is_made_absolute() {
        // The script runs with its own working directory; a relative entry
        // would point somewhere else there.
        let path =
            path_with_cpptraj(Path::new("tools/cpptraj"), Some("/usr/bin".into()))
                .unwrap();
        let first = env::split_paths(&path).next().unwrap();
        assert!(first.is_absolute(), "{first:?}");
        assert!(first.ends_with("tools"), "{first:?}");
        let bare = path_with_cpptraj(Path::new("cpptraj"), None).unwrap();
        assert!(env::split_paths(&bare).next().unwrap().is_absolute());
    }

    #[test]
    fn convert_python_is_the_path_uv_prints() {
        let tmp = tempdir().unwrap();
        let python = fake_tool(tmp.path(), "python3.14", "exit 0");
        let uv = fake_tool(
            tmp.path(),
            "uv",
            &format!(
                "echo 'warning: some uv chatter' ; echo '{}'",
                python.display()
            ),
        );
        assert_eq!(find_convert_python(&uv, tmp.path()).unwrap(), python);
    }

    #[test]
    fn convert_python_probe_asks_for_parmed() {
        // The probe is what makes a host without ParmEd fail up front.
        assert!(CONVERT_PYTHON_PROBE.contains("import sys, parmed"));
        let tmp = tempdir().unwrap();
        let args_file = tmp.path().join("args");
        let python = fake_tool(tmp.path(), "python", "exit 0");
        let uv = fake_tool(
            tmp.path(),
            "uv",
            &format!(
                "echo \"$@\" > '{}'; echo '{}'",
                args_file.display(),
                python.display()
            ),
        );
        find_convert_python(&uv, tmp.path()).unwrap();
        let args = fs::read_to_string(args_file).unwrap();
        assert!(args.starts_with("run --quiet python -c "), "{args}");
        assert!(args.contains("parmed"), "{args}");
    }

    #[test]
    fn convert_python_runs_in_the_script_directory() {
        // uv finds the project (and so the venv with ParmEd) from its cwd.
        let tmp = tempdir().unwrap();
        let script_dir = tmp.path().join("scripts");
        fs::create_dir(&script_dir).unwrap();
        let cwd_file = tmp.path().join("cwd");
        let python = fake_tool(tmp.path(), "python", "exit 0");
        let uv = fake_tool(
            tmp.path(),
            "uv",
            &format!(
                "pwd > '{}'; echo '{}'",
                cwd_file.display(),
                python.display()
            ),
        );
        find_convert_python(&uv, &script_dir).unwrap();
        let cwd = fs::read_to_string(cwd_file).unwrap();
        assert_eq!(
            fs::canonicalize(cwd.trim()).unwrap(),
            fs::canonicalize(&script_dir).unwrap()
        );
    }

    #[test]
    fn convert_python_without_parmed_says_how_to_fix_it() {
        let tmp = tempdir().unwrap();
        let uv = fake_tool(
            tmp.path(),
            "uv",
            "echo \"ModuleNotFoundError: No module named 'parmed'\" >&2; exit 1",
        );
        let err = find_convert_python(&uv, tmp.path())
            .unwrap_err()
            .to_string();
        assert!(err.contains("needs ParmEd"), "{err}");
        assert!(err.contains("uv sync"), "{err}");
        assert!(err.contains("No module named 'parmed'"), "{err}");
    }

    #[test]
    fn convert_python_that_does_not_exist_is_refused() {
        let tmp = tempdir().unwrap();
        let uv = fake_tool(tmp.path(), "uv", "echo /no/such/python");
        let err = find_convert_python(&uv, tmp.path())
            .unwrap_err()
            .to_string();
        assert!(err.contains("/no/such/python"), "{err}");
    }

    #[test]
    fn convert_python_with_no_output_is_refused() {
        let tmp = tempdir().unwrap();
        let uv = fake_tool(tmp.path(), "uv", "exit 0");
        let err = find_convert_python(&uv, tmp.path())
            .unwrap_err()
            .to_string();
        assert!(err.contains("no interpreter path"), "{err}");
    }

    #[test]
    fn convert_python_with_a_missing_uv_is_refused() {
        let tmp = tempdir().unwrap();
        let err = find_convert_python(&tmp.path().join("uv"), tmp.path())
            .unwrap_err()
            .to_string();
        assert!(err.contains("Could not run"), "{err}");
    }

    /// The real uv over the sibling simulation-processing checkout: Ok exactly
    /// when that environment can import ParmEd (after simulation-processing
    /// drops pytraj and adds ParmEd 4.3.1), refused with the fix otherwise.
    #[test]
    fn real_uv_environment_answers_for_parmed() {
        let Ok(uv) = which("uv") else {
            eprintln!("skipping: no uv");
            return;
        };
        let script_dir = Path::new("../../simulation-processing/python");
        if !script_dir.join("pyproject.toml").is_file() {
            eprintln!("skipping: no simulation-processing checkout");
            return;
        }
        let has_parmed = Command::new(&uv)
            .current_dir(script_dir)
            .args(["run", "--quiet", "python", "-c", "import parmed"])
            .output()
            .is_ok_and(|o| o.status.success());
        match find_convert_python(&uv, script_dir) {
            Ok(python) => {
                assert!(has_parmed);
                assert!(python.is_file(), "{python:?}");
            }
            Err(e) => {
                assert!(!has_parmed, "{e}");
                assert!(e.to_string().contains("needs ParmEd"), "{e}");
            }
        }
    }
}

// --------------------------------------------------
/// The output checks inside `process`: labels, the pass or stop, and every
/// replicate checked against its own source (crate::output_checks has the
/// checks' own tests).
#[cfg(test)]
mod output_check_tests {
    use super::*;

    fn write_xtc(path: &Path, boxvec: [f32; 9], times: &[f32]) {
        let mut w = molly::XTCWriter::create(path).unwrap();
        for (i, t) in times.iter().enumerate() {
            w.write_frame(&molly::Frame {
                step: i as u32,
                time: *t,
                boxvec,
                precision: 1000.0,
                positions: vec![0.1, 0.2, 0.3, 0.24, 0.21, 0.3, 0.5, 0.48, 0.34],
            })
            .unwrap();
        }
    }

    const CELL: [f32; 9] = [5.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 5.0];
    const INF_BOX: [f32; 9] = [
        f32::INFINITY,
        f32::INFINITY,
        0.0,
        2.06,
        f32::NEG_INFINITY,
        f32::NEG_INFINITY,
        0.0,
        0.0,
        0.0,
    ];

    #[test]
    fn findings_are_split_by_level_and_labelled() {
        use output_checks::{Finding, Level};
        let f = |check, level, file: &str, m: &str| Finding {
            check,
            level,
            file: file.into(),
            message: m.into(),
        };
        let got = output_check_from(
            &[
                f("box", Level::Fail, "full.xtc", "bad box"),
                f("time", Level::Warn, "sampled.xtc", "no time axis"),
                f("atoms", Level::Info, "", "files agree"),
                f("time", Level::Warn, "", "x"),
            ],
            "rep_2",
        );
        assert_eq!(
            got,
            OutputCheck {
                fails: vec!["rep_2/full.xtc (box): bad box".into()],
                warns: vec![
                    "rep_2/sampled.xtc (time): no time axis".into(),
                    "rep_2 (time): x".into()
                ],
            }
        );
    }

    #[test]
    fn passing_folders_give_their_warns_once() {
        let w = |s: &str| OutputCheck {
            fails: vec![],
            warns: vec![s.into()],
        };
        let got =
            require_outputs_pass(vec![w("a"), w("b"), w("a"), OutputCheck::default()])
                .unwrap();
        assert_eq!(got, vec!["Output check: a", "Output check: b"]);
    }

    #[test]
    fn any_failure_stops_and_every_failure_is_listed() {
        let f = |s: &str| OutputCheck {
            fails: vec![s.into()],
            warns: vec!["w".into()],
        };
        let e = require_outputs_pass(vec![
            f("rep_1/full.xtc: one"),
            OutputCheck::default(),
            f("rep_3/minimal.pdb: two"),
        ])
        .unwrap_err()
        .to_string();
        assert!(e.contains("failed 2 output check(s)"), "{e}");
        assert!(e.contains("nothing was imported or pushed"), "{e}");
        assert!(
            e.contains("rep_1/full.xtc: one") && e.contains("rep_3/minimal.pdb: two"),
            "{e}"
        );
        assert!(e.contains("--skip-output-checks"), "{e}");
    }

    #[test]
    fn a_folder_with_the_105222_box_fails() {
        let d = tempfile::tempdir().unwrap();
        write_xtc(&d.path().join("full.xtc"), INF_BOX, &[0.0, 10.0, 20.0]);
        let got = check_folder(d.path(), None, "rep_1").unwrap();
        assert_eq!(got.fails.len(), 1, "{got:?}");
        assert!(
            got.fails[0].starts_with(
                "rep_1/full.xtc (box): 3 of 3 frames have a non-finite box"
            ),
            "{got:?}"
        );
    }

    #[test]
    fn an_unreadable_file_fails_the_folder_rather_than_erroring() {
        let d = tempfile::tempdir().unwrap();
        fs::write(d.path().join("full.xtc"), b"not an xtc").unwrap();
        let got = check_folder(d.path(), None, "rep_1").unwrap();
        assert!(
            got.fails.iter().any(|f| f.contains("cannot be read")),
            "{got:?}"
        );
    }

    #[test]
    fn every_replicate_is_checked_against_its_own_source() {
        let input = tempfile::tempdir().unwrap();
        let processed = tempfile::tempdir().unwrap();
        let mut trajectories = vec![];
        // rep_1 matches its source; rep_2's times were stamped over a source
        // that skipped time, and rep_3 has the 105222 box.
        for (n, boxvec, times, src) in [
            (1, CELL, [0.0, 10.0, 20.0], [100.0, 110.0, 120.0]),
            (2, CELL, [0.0, 10.0, 20.0], [0.0, 10.0, 90.0]),
            (3, INF_BOX, [0.0, 10.0, 20.0], [0.0, 10.0, 20.0]),
        ] {
            let rep = processed.path().join(format!("rep_{n}"));
            fs::create_dir(&rep).unwrap();
            write_xtc(&rep.join("full.xtc"), boxvec, &times);
            write_xtc(&input.path().join(format!("t{n}.xtc")), CELL, &src);
            trajectories.push(ProcessedTrajectory {
                directory_name: rep.to_string_lossy().to_string(),
                trajectory_file_name: format!("t{n}.xtc"),
                ..ProcessedTrajectory::default()
            });
        }
        let e = check_replicate_outputs(input.path(), &trajectories)
            .unwrap_err()
            .to_string();
        assert!(!e.contains("rep_1/"), "{e}");
        assert!(
            e.contains("rep_2/full.xtc (time): 1 frame times differ from the source's"),
            "{e}"
        );
        assert!(e.contains("rep_3/full.xtc (box)"), "{e}");
    }

    #[test]
    fn a_missing_source_is_not_compared() {
        let processed = tempfile::tempdir().unwrap();
        let rep = processed.path().join("rep_1");
        fs::create_dir(&rep).unwrap();
        write_xtc(&rep.join("full.xtc"), CELL, &[0.0, 10.0]);
        let t = vec![ProcessedTrajectory {
            directory_name: rep.to_string_lossy().to_string(),
            trajectory_file_name: "gone.xtc".into(),
            ..ProcessedTrajectory::default()
        }];
        assert_eq!(
            check_replicate_outputs(processed.path(), &t).unwrap(),
            Vec::<String>::new()
        );
    }
}

// --------------------------------------------------
/// mdrepo-rs#141: pdbs that cannot hold the coordinates are set aside, and
/// every step takes the atoms from the topology's tables instead
#[cfg(test)]
mod unfit_pdb_tests {
    use super::*;
    use crate::mmcif_writer::tests::{dimer, dimer_min, processed, run_together};

    fn names(dir: &Path) -> Vec<String> {
        let mut v: Vec<String> = fs::read_dir(dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().to_string())
            .collect();
        v.sort();
        v
    }

    fn set_aside(dir: &Path) -> Result<Option<String>> {
        set_aside_unfit_pdbs(dir, &dir.join("full.pdb"), &dir.join("minimal.pdb"))
    }

    #[test]
    fn pdbs_that_fit_are_kept() {
        let d = processed(&dimer(), &dimer_min(), true);
        assert_eq!(set_aside(d.path()).unwrap(), None);
        let n = names(d.path());
        assert!(n.contains(&"full.pdb".into()) && n.contains(&"minimal.pdb".into()));
        assert!(!n.contains(&PDBS_UNPUBLISHED.into()), "{n:?}");
    }

    #[test]
    fn pdbs_that_fit_need_no_tables() {
        let d = processed(&dimer(), &dimer_min(), false);
        assert_eq!(set_aside(d.path()).unwrap(), None);
    }

    #[test]
    fn an_unfit_full_pdb_sets_both_aside() {
        let d = processed(&run_together(&dimer()), &dimer_min(), true);
        let why = set_aside(d.path()).unwrap().unwrap();
        assert!(why.starts_with("full.pdb and minimal.pdb were not published"));
        assert!(why.contains("full.pdb: 1 of"), "{why}");
        assert!(why.contains("10508.68"), "the line is quoted: {why}");
        let n = names(d.path());
        for gone in ["full.pdb", "minimal.pdb"] {
            assert!(!n.contains(&gone.into()), "{n:?}");
        }
        for kept in [
            "full.pdb.unpublished",
            "minimal.pdb.unpublished",
            PDBS_UNPUBLISHED,
        ] {
            assert!(n.contains(&kept.into()), "{kept}: {n:?}");
        }
        // the set-aside pdb is kept as it was
        assert_eq!(
            fs::read_to_string(d.path().join("full.pdb.unpublished")).unwrap(),
            run_together(&dimer())
        );
    }

    #[test]
    fn an_unfit_minimal_pdb_sets_both_aside() {
        let d = processed(&dimer(), &run_together(&dimer_min()), true);
        let why = set_aside(d.path()).unwrap().unwrap();
        assert!(why.contains("minimal.pdb: 1 of"), "{why}");
        assert!(!why.contains("full.pdb: "), "full.pdb fits: {why}");
        assert!(!d.path().join("full.pdb").exists());
    }

    #[test]
    fn asterisks_set_both_aside() {
        let full: String = dimer()
            .lines()
            .enumerate()
            .map(|(i, l)| {
                let mut l = l.to_string();
                if i == 4 {
                    l.replace_range(46..54, "********");
                }
                l + "\n"
            })
            .collect();
        let d = processed(&full, &dimer_min(), true);
        let why = set_aside(d.path()).unwrap().unwrap();
        assert!(why.contains(r#"columns 47-54 hold "********""#), "{why}");
    }

    #[test]
    fn a_second_run_reads_the_reason_kept() {
        let d = processed(&run_together(&dimer()), &dimer_min(), true);
        let first = set_aside(d.path()).unwrap();
        // the pdbs are gone now: the reason comes from the marker
        assert_eq!(set_aside(d.path()).unwrap(), first);
    }

    #[test]
    fn pdbs_written_again_that_fit_clear_the_marker() {
        let d = processed(&run_together(&dimer()), &dimer_min(), true);
        set_aside(d.path()).unwrap().unwrap();
        fs::write(d.path().join("full.pdb"), dimer()).unwrap();
        fs::write(d.path().join("minimal.pdb"), dimer_min()).unwrap();
        assert_eq!(set_aside(d.path()).unwrap(), None);
        assert!(!d.path().join(PDBS_UNPUBLISHED).exists());
    }

    #[test]
    fn without_tables_an_unfit_pdb_stops_processing() {
        let d = processed(&run_together(&dimer()), &dimer_min(), false);
        let e = set_aside(d.path()).unwrap_err().to_string();
        assert!(e.contains("no topology atom tables"), "{e}");
        assert!(e.contains(".tpr"), "says what would let it through: {e}");
        assert!(e.contains("full.pdb: 1 of"), "{e}");
        // nothing moved
        assert!(d.path().join("full.pdb").exists());
        assert!(!d.path().join(PDBS_UNPUBLISHED).exists());
    }

    #[test]
    fn one_table_is_not_the_tables() {
        let d = processed(&run_together(&dimer()), &dimer_min(), true);
        fs::remove_file(d.path().join("minimal.atoms.tsv")).unwrap();
        assert!(!has_atom_tables(d.path()));
        assert!(set_aside(d.path()).is_err());
    }

    #[test]
    fn a_missing_pdb_is_an_error_not_unfit() {
        let d = processed(&dimer(), &dimer_min(), true);
        fs::remove_file(d.path().join("minimal.pdb")).unwrap();
        let e = set_aside(d.path()).unwrap_err().to_string();
        assert!(e.contains("minimal.pdb"), "{e}");
    }

    #[test]
    fn the_unpublished_name_keeps_the_folder() {
        assert_eq!(
            unpublished_name(Path::new("/a/rep_1/full.pdb")),
            PathBuf::from("/a/rep_1/full.pdb.unpublished")
        );
    }

    #[test]
    fn the_working_mmcif_is_written_from_the_tables_after_set_aside() {
        let d = processed(&run_together(&dimer()), &dimer_min(), true);
        set_aside(d.path()).unwrap().unwrap();
        let (full, min) = write_work_mmcifs(
            d.path(),
            &d.path().join("full.pdb"),
            &d.path().join("minimal.pdb"),
        )
        .unwrap();
        let (f, m) = (
            fs::read_to_string(&full).unwrap(),
            fs::read_to_string(&min).unwrap(),
        );
        assert!(!f.contains("10508.68"), "{f}");
        let atoms = |t: &str| {
            t.lines()
                .filter(|l| l.starts_with("ATOM") || l.starts_with("HETATM"))
                .count()
        };
        assert_eq!(
            atoms(&f),
            crate::atoms::read_pdb(&dimer()).unwrap().atoms.len()
        );
        assert_eq!(
            atoms(&m),
            crate::atoms::read_pdb(&dimer_min()).unwrap().atoms.len()
        );
    }

    #[test]
    fn the_working_mmcif_is_written_when_the_pdbs_fit() {
        let d = processed(&dimer(), &dimer_min(), true);
        let (full, min) = write_work_mmcifs(
            d.path(),
            &d.path().join("full.pdb"),
            &d.path().join("minimal.pdb"),
        )
        .unwrap();
        assert!(full.is_file() && min.is_file());
    }

    #[test]
    fn the_working_mmcif_is_written_from_the_pdbs_without_tables() {
        let d = processed(&dimer(), &dimer_min(), false);
        let (full, _) = write_work_mmcifs(
            d.path(),
            &d.path().join("full.pdb"),
            &d.path().join("minimal.pdb"),
        )
        .unwrap();
        assert!(fs::read_to_string(full).unwrap().contains("data_"));
    }

    #[test]
    fn the_full_structure_comes_from_the_tables_after_set_aside() {
        let d = processed(&run_together(&dimer()), &dimer_min(), true);
        set_aside(d.path()).unwrap().unwrap();
        let s = full_structure(&d.path().join("full.pdb")).unwrap();
        let want = crate::atoms::read_pdb(&dimer()).unwrap();
        assert_eq!(s.atoms.len(), want.atoms.len());
        for (a, b) in s.atoms.iter().zip(&want.atoms) {
            assert_eq!((&a.name, &a.resname), (&b.name, &b.resname));
            for (x, y) in a.xyz.iter().zip(b.xyz) {
                assert!((x - y).abs() < 0.006, "{x} vs {y}");
            }
        }
    }

    #[test]
    fn the_full_structure_comes_from_the_pdb_without_tables() {
        let d = processed(&dimer(), &dimer_min(), false);
        let s = full_structure(&d.path().join("full.pdb")).unwrap();
        assert_eq!(
            s.atoms.len(),
            crate::atoms::read_pdb(&dimer()).unwrap().atoms.len()
        );
    }

    #[test]
    fn chains_come_from_the_tables_after_set_aside() {
        let d = processed(&run_together(&dimer()), &dimer_min(), true);
        let before = structure_chains(
            d.path(),
            &d.path().join("full.pdb"),
            &d.path().join("minimal.pdb"),
        )
        .unwrap();
        set_aside(d.path()).unwrap().unwrap();
        let after = structure_chains(
            d.path(),
            &d.path().join("full.pdb"),
            &d.path().join("minimal.pdb"),
        )
        .unwrap();
        assert_eq!(before, after);
        assert_eq!(after.len(), 2);
    }
}
