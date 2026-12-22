use clap::Parser;
use libmdrepo::metadata::{self, Meta};
use serde::{Deserialize, Deserializer, Serialize};
use std::path::{Path, PathBuf};

/// Default `-num_threads` passed to each `blastp` search. Overridable per run
/// via `--blast-num-threads` on the process and ticket subcommands.
pub const DEFAULT_BLAST_NUM_THREADS: usize = 2;

/// Default `--transfer-threads` passed to `push_sim_files.py`: streams
/// python-irodsclient may open for a single `put`. Overridable per run via
/// `--transfer-threads`, and worth overriding per host -- this value was
/// measured on the processing VM only.
///
/// 3 matches what python-irodsclient picks on its own, but it is set
/// explicitly because it was measured rather than inherited.
///
/// Measured on md-process-2 2026-08-20 at the concurrency this host actually
/// runs -- eight concurrent puts of 300 MB, being two ingest jobs of four
/// upload workers -- alternating the setting between rounds so link drift
/// falls on both sides:
///
/// ```text
/// threads   mean MB/s   median   paired rounds won
/// 2          64.8        67.2     0 of 8
/// 3          88.5        89.3     7 of 8 (8th a tie)
/// ```
///
/// 3 never lost a paired round. It costs 25 IRODS connections at that
/// concurrency (8 workers x 3 + 1 control) against 17 for 2 threads, and the
/// 1.37x throughput is worth the 8 sockets.
///
/// An earlier revision of this constant was 2, on a run at *four* concurrent
/// puts where 2 and 3 were inside run-to-run noise of each other (42.8 against
/// 47.1 MB/s). That did not survive being re-measured at eight. Concurrency
/// changes the answer, so re-measure before moving this rather than
/// extrapolating -- extrapolating across regimes is what produced both this
/// error and the `num_threads=1` regression it followed.
///
/// 1 remains the setting to avoid outright: it fails
/// `should_parallelize_transfer()` and drops the put into a synchronous
/// chunked write over one connection.
pub const DEFAULT_PUSH_TRANSFER_THREADS: usize = 3;

// --------------------------------------------------
/// The version and the commit it was built from, e.g. `0.2.0 (048d03d)`.
/// The commit comes from build.rs.
pub const VERSION: &str = concat!(
    env!("CARGO_PKG_VERSION"),
    " (",
    env!("MDR_PROCESS_COMMIT"),
    ")"
);

#[derive(Parser, Debug)]
#[command(arg_required_else_help = true, version = VERSION, about)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Command,

    /// Log level
    #[arg(short, long)]
    pub log: Option<LogLevel>,

    /// Log file
    #[arg(long)]
    pub log_file: Option<String>,

    /// Number of threads
    #[arg(short('t'), long)]
    pub num_threads: Option<usize>,
}

// --------------------------------------------------
#[derive(Debug, Clone, clap::ValueEnum)]
pub enum LogLevel {
    Info,
    Debug,
}

// --------------------------------------------------
#[derive(Parser, Debug)]
pub enum Command {
    /// Validate simulation directory
    Validate(ValidateArgs),

    /// Check metadata
    MetaCheck(MetaCheckArgs),

    /// Process simulation directory
    Process(ProcessArgs),

    /// Reprocess an existing simulation
    Reprocess(ReprocessArgs),

    /// Replace an existing simulation's metadata text (description, run
    /// commands, force field and its comments, protonation method) in the
    /// database and its uploaded mdrepo-metadata.toml, without reprocessing;
    /// a difference from the uploaded file in any other field (including the
    /// short description, which is the mmCIF title, and the alias) is refused
    UpdateMetadata(UpdateMetadataArgs),

    /// Publish staging simulations on production under new ids: copy their
    /// rows, move their iRODS collection and previews, write the new id
    /// into their mmCIFs and mark them promoted on staging
    /// (MD-Repo/mdrepo-agent#138). Rerun to finish one that stopped half
    /// way. Prints the staging-to-production id mapping as JSON on stdout;
    /// the log goes to stderr
    Promote(PromoteArgs),

    /// Use ticket ID to download and process
    Ticket(TicketArgs),

    /// Print the polymer chains in structure files (read only)
    Sequence(SequenceArgs),

    /// Set the chain IDs of PDB files by the MDR-106 rule, writing the
    /// results to another directory; the inputs are not changed
    LabelChains(LabelChainsArgs),

    /// Bring one existing simulation's full.pdb/minimal.pdb, psf pair and
    /// thumbnail up to what an import writes now, into another directory
    /// (MDR-106 + psf backfill); the inputs are not changed
    Standardize(StandardizeArgs),

    /// Write full.mmcif and minimal.mmcif from full.pdb and minimal.pdb
    /// (MDR-110), without the database: chains, entities, sequences, box,
    /// and the links in --bonds
    WriteMmcif(WriteMmcifArgs),

    /// Fill md_chain, md_polymer and the polymers' UniProt references for
    /// simulations imported before mdr-process wrote them
    BackfillChains(BackfillArgs),

    /// Rewrite the UniProt references of polymers looked up before a fused
    /// chain could have one per part (SIFTS's parts; pdb and none only)
    BackfillPolymerUniprot(BackfillPolymerUniprotArgs),

    /// Check md_simulation_uniprot's links against the simulations' chains,
    /// add those that pass to the polymers, and report those that do not
    BackfillDeclaredUniprot(BackfillDeclaredUniprotArgs),

    /// Recompute RMSD and RMSF, with each RMSF value's residue, for
    /// simulations imported before 0.56.0 (#169), from their processed
    /// minimal.pdb and minimal.xtc; writes md_simulation_rmsd_rmsf only
    BackfillRmsf(BackfillRmsfArgs),

    /// Add chemical components to the residue-formula table
    /// (mdr-process/data/residue-formulas.tsv) from the PDB's CCD; rebuild
    /// afterwards. Codes already in the table are left as they are
    CcdFormula(CcdFormulaArgs),

    /// Check that a simulation's processed files agree with each other:
    /// the box, the frame times and the atoms (read-only; exit 1 on a
    /// failure). `process` runs the same checks before importing
    CheckOutputs(CheckOutputsArgs),

    /// Set every frame's box to zero in an XTC, or in each .xtc inside a
    /// tar, for a simulation with no box whose files carry junk boxes
    /// (cpptraj before simulation-processing #44). Without --output, only
    /// reports. Never writes IN; refuses a file with a real cell
    ZeroXtcBox(ZeroXtcBoxArgs),
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct ZeroXtcBoxArgs {
    /// An .xtc, or a .tar of .xtc files (full.tar, minimal.tar, ...)
    #[arg(value_name = "IN")]
    pub input: PathBuf,

    /// Where to write the patched copy (must not exist). Without it,
    /// nothing is written
    #[arg(short, long, value_name = "FILE")]
    pub output: Option<PathBuf>,

    /// Write the per-XTC report as JSON
    #[arg(long, value_name = "FILE")]
    pub json: Option<PathBuf>,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct CheckOutputsArgs {
    /// One replicate's folder of processed files (full/minimal .xtc .pdb
    /// .psf .mmcif, sampled.xtc). Check each replicate with its own call
    #[arg(value_name = "DIR")]
    pub dir: PathBuf,

    /// The pipeline found a periodic box
    #[arg(long = "box", conflicts_with = "no_box")]
    pub has_box: bool,

    /// The pipeline found no periodic box
    #[arg(long)]
    pub no_box: bool,

    /// The source trajectory full.xtc came from (its stored times are
    /// compared when it is an XTC)
    #[arg(long, value_name = "FILE")]
    pub source_traj: Option<PathBuf>,

    /// Write the findings as JSON
    #[arg(long, value_name = "OUT")]
    pub json: Option<PathBuf>,

    /// Print failures and warnings only
    #[arg(short, long)]
    pub quiet: bool,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct CcdFormulaArgs {
    /// Chemical component codes, e.g. TPO SEP ASJ
    #[arg(value_name = "CODE", required = true)]
    pub codes: Vec<String>,

    /// The table to update (in a mdrepo-rs checkout)
    #[arg(
        short,
        long,
        value_name = "TSV",
        default_value = "mdr-process/data/residue-formulas.tsv"
    )]
    pub table: PathBuf,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct BackfillArgs {
    /// TSV with a header: simulation_id, pdb_id (may be blank), structure
    /// (a local copy of the processed PDB), and optionally uniprot_ids
    /// (the declared UniProt IDs, comma-separated)
    #[arg(value_name = "TSV")]
    pub input: PathBuf,

    /// Server to write to; required unless --dry-run
    #[arg(short, long, value_name = "SERVER")]
    pub server: Option<Server>,

    /// Look everything up and write the report, but read and write no
    /// database
    #[arg(short, long)]
    pub dry_run: bool,

    /// The report: one row per chain
    #[arg(short, long, value_name = "FILE")]
    pub out: PathBuf,

    /// Directory for the BLAST files and the UniProt and UniRef cache
    /// (`uniprot/`); give the real run its dry run's, to reuse both
    #[arg(short, long, value_name = "DIR")]
    pub work_dir: PathBuf,

    /// BLAST databases and PDB index (default: $MDREPO_WORK_DIR/blast)
    #[arg(long, value_name = "DIR")]
    pub blast_dir: Option<PathBuf>,

    /// Threads for each `blastp` search (`-num_threads`)
    #[arg(long, value_name = "N", default_value_t = DEFAULT_BLAST_NUM_THREADS)]
    pub blast_num_threads: usize,

    /// A simulation that already has chains: if its structure chains differ
    /// from the structure file's, replace them (keeping its declared
    /// chains) as an import of that file would write them
    #[arg(long)]
    pub replace_chains: bool,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct BackfillRmsfArgs {
    /// Simulation IDs, one per line (106496 or MDR00106496); blank lines
    /// and # comments are skipped
    #[arg(value_name = "IDS")]
    pub input: PathBuf,

    /// Server whose database and iRODS release folder to use
    #[arg(short, long, value_name = "SERVER")]
    pub server: Server,

    /// Recompute and compare, write the report, but write no database
    #[arg(short, long)]
    pub dry_run: bool,

    /// The report: one row per simulation
    #[arg(short, long, value_name = "FILE")]
    pub out: PathBuf,

    /// Where to download each simulation's files (default:
    /// $MDREPO_WORK_DIR/backfill-rmsf)
    #[arg(short, long, value_name = "DIR")]
    pub work_dir: Option<PathBuf>,

    /// Script directory (default: $SCRIPT_DIR)
    #[arg(long, value_name = "DIR")]
    pub script_dir: Option<PathBuf>,

    /// Skip a simulation whose minimal trajectory is larger than this
    #[arg(long, value_name = "BYTES",
          default_value_t = crate::backfill_rmsf::DEFAULT_MAX_BYTES)]
    pub max_bytes: u64,

    /// Write the new values even when they do not agree with the stored
    /// ones (by default those are reported and left alone)
    #[arg(long)]
    pub allow_changed: bool,

    /// Keep each simulation's downloads and rmsd_rmsf.json, so a later run
    /// over the same --work-dir reuses them
    #[arg(long)]
    pub keep_files: bool,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct BackfillPolymerUniprotArgs {
    /// TSV with a header: polymer_id, pdb_ids (comma-separated, lower
    /// case), match_method, num_residues, sequence; built by
    /// mdr-process/sql/backfill-polymer-uniprot-candidates.sql
    #[arg(value_name = "TSV")]
    pub input: PathBuf,

    /// Server to read, and unless --dry-run to write
    #[arg(short, long, value_name = "SERVER")]
    pub server: Server,

    /// Look everything up and write the reports, reading the database but
    /// writing nothing to it
    #[arg(short, long)]
    pub dry_run: bool,

    /// The report: one row per polymer, current and proposed rows, flags
    #[arg(short, long, value_name = "FILE")]
    pub out: PathBuf,

    /// The second report: every pair of a polymer's SIFTS rows that
    /// overlap, by how much, and whether the lower was trimmed or dropped
    #[arg(long, value_name = "FILE")]
    pub overlaps_out: PathBuf,

    /// Directory for the BLAST files and the UniProt and UniRef cache
    /// (`uniprot/`); give the real run its dry run's, so it writes the
    /// entries the dry run reported
    #[arg(short, long, value_name = "DIR")]
    pub work_dir: PathBuf,

    /// BLAST dir holding the PDB index (default: $MDREPO_WORK_DIR/blast)
    #[arg(long, value_name = "DIR")]
    pub blast_dir: Option<PathBuf>,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct BackfillDeclaredUniprotArgs {
    /// TSV with a header: simulation_id, accession, polymer_id,
    /// num_residues, sequence, match_method (the last four blank for a
    /// simulation with no protein polymer to compare); built by
    /// mdr-process/sql/backfill-declared-uniprot-candidates.sql
    #[arg(value_name = "TSV")]
    pub input: PathBuf,

    /// Server to write to; required unless --dry-run
    #[arg(short, long, value_name = "SERVER")]
    pub server: Option<Server>,

    /// Compare everything and write the report, but touch no database
    #[arg(short, long)]
    pub dry_run: bool,

    /// The report: one row per link (simulation, accession)
    #[arg(short, long, value_name = "FILE")]
    pub out: PathBuf,

    /// Directory for the BLAST files and the UniProt cache (`uniprot/`);
    /// give the real run its dry run's, so it compares the same entries
    #[arg(short, long, value_name = "DIR")]
    pub work_dir: PathBuf,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct WriteMmcifArgs {
    /// full.pdb
    #[arg(long, value_name = "PDB")]
    pub full: PathBuf,

    /// minimal.pdb
    #[arg(long, value_name = "PDB")]
    pub minimal: PathBuf,

    /// extract_bonds.py's bonds.tsv for full.pdb
    #[arg(long, value_name = "TSV")]
    pub bonds: Option<PathBuf>,

    /// _entry.id, e.g. MDR00105918
    #[arg(long, default_value = "")]
    pub id: String,

    /// A folder with full.atoms.tsv, minimal.atoms.tsv, full.xtc and
    /// minimal.xtc: take the atoms from them when they agree with the pdbs,
    /// as processing does (mdrepo-rs#141)
    #[arg(long, value_name = "DIR")]
    pub tables: Option<PathBuf>,

    /// Where full.mmcif and minimal.mmcif go
    #[arg(short, long, value_name = "DIR")]
    pub out_dir: PathBuf,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct StandardizeArgs {
    /// Holds full.pdb, minimal.pdb, the upload topology to take bonds from
    /// (.tpr, .psf, .prmtop, .parm7 or .top; none means guessed bonds) and
    /// optionally sampled.xtc (for the thumbnail)
    #[arg(short, long, value_name = "DIR")]
    pub input_dir: PathBuf,

    /// Where the changed and new files go, with report.json
    #[arg(short, long, value_name = "DIR")]
    pub out_dir: PathBuf,

    /// Script directory (simulation-processing/python); default $SCRIPT_DIR
    #[arg(short('S'), long, value_name = "SCRIPT_DIR")]
    pub script_dir: Option<PathBuf>,

    /// Also write the mmCIF pair for this simulation, its references and
    /// ligands read (read-only) from --server's database
    #[arg(long, value_name = "SIM_ID", requires = "server")]
    pub simulation_id: Option<i64>,

    /// The database to read for --simulation-id
    #[arg(short, long, value_name = "SERVER")]
    pub server: Option<Server>,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct LabelChainsArgs {
    /// Either one PDB, or a full.pdb then its minimal.pdb (lettered together:
    /// both or neither, and their chains must read back the same)
    #[arg(value_name = "PDB", required = true, num_args = 1..=2)]
    pub files: Vec<PathBuf>,

    /// Where the lettered files go, under the input names (a pair as
    /// full.pdb and minimal.pdb). Nothing is written when a file is left as
    /// it is
    #[arg(short, long, value_name = "DIR")]
    pub out_dir: PathBuf,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct SequenceArgs {
    /// Structure files (PDB)
    #[arg(value_name = "PDB", required = true)]
    pub files: Vec<PathBuf>,

    /// Print the FASTA that BLAST gets instead of one row per chain
    #[arg(long)]
    pub fasta: bool,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
#[command(alias = "pr")]
pub struct ProcessArgs {
    /// Input directory
    #[arg(value_name = "IN_DIR")]
    pub input_dir: PathBuf,

    /// Server
    #[arg(short, long, value_name = "SERVER", default_value = "staging")]
    pub server: Server,

    /// Script directory
    #[arg(short('S'), long, value_name = "SCRIPT_DIR")]
    pub script_dir: Option<PathBuf>,

    /// Working directory
    #[arg(short, long, value_name = "WORK_DIR")]
    pub work_dir: Option<PathBuf>,

    /// Output directory for processed files
    #[arg(short, long, value_name = "OUT_DIR")]
    pub out_dir: Option<PathBuf>,

    /// Simulation ID
    #[arg(long, value_name = "SIMULATION_ID")]
    pub reprocess_simulation_id: Option<u64>,

    /// Add this upload's trajectories to an existing simulation as more
    /// replicates, keeping the ones it has. The upload must have the
    /// simulation's topology, timestep, sampling frequency and temperature;
    /// its other metadata and files are not used. The simulation is then
    /// reprocessed with all of its trajectories.
    #[arg(
        long,
        value_name = "SIMULATION_ID",
        conflicts_with_all = ["reprocess_simulation_id", "replace_original_files", "out_dir"]
    )]
    pub add_replicates_simulation_id: Option<u64>,

    /// Allow missing PDB/Uniprot IDs in metadata
    #[arg(short, long)]
    pub no_id: bool,

    /// The submission was assembled by an AI agent (mdrepo-agent): mark the
    /// simulation is_agent_imported, file it under mdrepo_admin, and accept
    /// metadata without a lead contributor ORCID, temperature or software,
    /// and with formats that do not fit the declared engine where processing
    /// can still read them (warnings). A reprocess with it sets the flag; one
    /// without it leaves the flag as it is.
    #[arg(long)]
    pub agent_imported: bool,

    /// Force removal of any existing "processed" directory
    #[arg(short, long)]
    pub force: bool,

    /// Process files/create import JSON but do not import/push
    #[arg(short, long)]
    pub dry_run: bool,

    /// Do not run the output checks (box, time, atoms; as `check-outputs`)
    /// on the processed files before the import and the push. For a
    /// simulation whose findings
    /// were looked at and accepted; the skip is recorded as a warning.
    #[arg(long)]
    pub skip_output_checks: bool,

    /// Replace original files
    #[arg(long)]
    pub replace_original_files: bool,

    /// Threads for each `blastp` search (`-num_threads`)
    #[arg(long, value_name = "N", default_value_t = DEFAULT_BLAST_NUM_THREADS)]
    pub blast_num_threads: usize,

    /// Streams python-irodsclient may open for a single `put`
    #[arg(long, value_name = "N", default_value_t = DEFAULT_PUSH_TRANSFER_THREADS)]
    pub transfer_threads: usize,

    /// The upload ticket this landing belongs to, recorded on the imported
    /// simulation so the ticket view can count its simulations. Set by the
    /// ticket flow; `None` for direct/reprocess runs that have no ticket.
    #[arg(skip)]
    pub ticket_id: Option<i64>,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
#[command(alias = "ti")]
pub struct TicketArgs {
    /// Ticket ID
    #[arg(
        short,
        long,
        value_name = "ID",
        value_parser = clap::value_parser!(u64).range(1..)
    )]
    pub ticket_id: u64,

    /// Server
    #[arg(short, long, value_name = "SERVER", default_value = "staging")]
    pub server: Server,

    /// Script directory
    #[arg(short('S'), long, value_name = "SCRIPT_DIR")]
    pub script_dir: Option<PathBuf>,

    /// Root working directory for MDRepo
    #[arg(short, long, value_name = "WORK_DIR")]
    pub work_dir: Option<PathBuf>,

    /// Force removal of any existing "processed" directory
    #[arg(short, long)]
    pub force: bool,

    /// Process files/create import JSON but do not import/push
    #[arg(short, long)]
    pub dry_run: bool,

    /// Skip file download
    #[arg(long)]
    pub skip_download: bool,

    /// Preserve the ticket's downloaded/processed files on success
    #[arg(long)]
    pub preserve: bool,

    /// Threads for each `blastp` search (`-num_threads`)
    #[arg(long, value_name = "N", default_value_t = DEFAULT_BLAST_NUM_THREADS)]
    pub blast_num_threads: usize,

    /// Streams python-irodsclient may open for a single `put`
    #[arg(long, value_name = "N", default_value_t = DEFAULT_PUSH_TRANSFER_THREADS)]
    pub transfer_threads: usize,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
#[command(alias = "re")]
pub struct ReprocessArgs {
    /// Simulation ID
    #[arg(value_name = "SIM_ID")]
    pub simulation_id: String,

    /// Server
    #[arg(short, long, value_name = "SERVER", default_value = "staging")]
    pub server: Server,

    /// Script directory
    #[arg(short('S'), long, value_name = "SCRIPT_DIR")]
    pub script_dir: Option<PathBuf>,

    /// Output directory for processed files
    #[arg(short, long, value_name = "WORK_DIR")]
    pub work_dir: Option<PathBuf>,

    /// Preserve working directory
    #[arg(long)]
    pub preserve: bool,

    /// Force removal of any existing "processed" directory
    #[arg(short, long)]
    pub force: bool,

    /// Process files/create import JSON but do not import/push
    #[arg(short, long)]
    pub dry_run: bool,

    /// Threads for each `blastp` search (`-num_threads`)
    #[arg(long, value_name = "N", default_value_t = DEFAULT_BLAST_NUM_THREADS)]
    pub blast_num_threads: usize,

    /// Streams python-irodsclient may open for a single `put`
    #[arg(long, value_name = "N", default_value_t = DEFAULT_PUSH_TRANSFER_THREADS)]
    pub transfer_threads: usize,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct UpdateMetadataArgs {
    /// Simulation ID
    #[arg(value_name = "SIM_ID")]
    pub simulation_id: String,

    /// The corrected mdrepo-metadata.toml
    #[arg(short, long, value_name = "META")]
    pub meta: PathBuf,

    /// Server
    #[arg(short, long, value_name = "SERVER", default_value = "staging")]
    pub server: Server,

    /// Check the metadata as an agent import's (see `process --agent-imported`)
    #[arg(long)]
    pub agent_imported: bool,

    /// Allow metadata with no PDB or UniProt IDs
    #[arg(long)]
    pub no_id: bool,

    /// Say what would change and write nothing
    #[arg(short, long)]
    pub dry_run: bool,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
pub struct PromoteArgs {
    /// Staging simulation ids, e.g. 4934 or MDR00004934
    #[arg(
        value_name = "SIM_ID",
        required = true,
        value_parser = crate::promote::parse_simulation_id
    )]
    pub simulation_ids: Vec<i64>,

    /// Make the production simulations public, once their files are in
    /// place; they are private without it
    #[arg(long)]
    pub public: bool,

    /// Read staging and production and say what would be done; change
    /// nothing
    #[arg(short, long)]
    pub dry_run: bool,

    /// simulation-processing's python directory, whose `.env` reaches the
    /// media host [default: $SCRIPT_DIR]
    #[arg(short('S'), long, value_name = "SCRIPT_DIR")]
    pub script_dir: Option<PathBuf>,

    /// Where the mmCIFs are rewritten [default: the system temp directory]
    #[arg(short, long, value_name = "WORK_DIR")]
    pub work_dir: Option<PathBuf>,
}

// --------------------------------------------------
#[derive(Debug, Clone, clap::ValueEnum, strum_macros::Display)]
pub enum Server {
    #[value(name = "prod")]
    #[strum(serialize = "prod")]
    Production,
    #[strum(serialize = "staging")]
    Staging,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
#[command(alias = "va")]
pub struct ValidateArgs {
    /// Input directory
    #[arg(value_name = "DIR", num_args = 1..)]
    pub dirnames: Vec<PathBuf>,

    /// Allow missing PDB/Uniprot IDs in metadata
    #[arg(short, long)]
    pub no_id: bool,

    /// Check by the rules for an AI agent's submission (see `process
    /// --agent-imported`)
    #[arg(long)]
    pub agent_imported: bool,
}

// --------------------------------------------------
#[derive(Debug, Parser)]
#[command(alias = "ch")]
pub struct MetaCheckArgs {
    /// Input file
    #[arg(value_name = "FILE")]
    pub filename: PathBuf,

    /// Allow missing PDB/Uniprot IDs in metadata
    #[arg(short, long)]
    pub no_id: bool,

    /// Check by the rules for an AI agent's submission (see `process
    /// --agent-imported`)
    #[arg(long)]
    pub agent_imported: bool,

    /// Print the findings as one JSON object, {"ok", "errors", "warnings"},
    /// each finding with its level, field, code and message, for programs
    /// (mdrepo-agent). Without it: the error messages, one per line, as
    /// before; warnings go to the log. Exits 0 either way.
    #[arg(long)]
    pub json: bool,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SubmissionCompleteJson {
    pub total_filenum: u32,
    pub total_filesize: u64,
    pub token: Option<String>,
    pub status: String,
    pub files: Vec<SubmissionCompleteFile>,
    pub time: Option<String>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SubmissionCompleteFile {
    pub irods_path: String,
    pub size: u64,
    pub md5_hash: String,
}

// --------------------------------------------------
#[derive(Debug)]
pub struct ProcessTrajectoryArgs<'a> {
    pub trajectory_num: usize,
    pub trajectory_file_name: &'a str,
    pub structure_file_name: &'a str,
    pub topology_file_name: &'a str,
    pub input_dir: &'a Path,
    pub processed_dir: &'a Path,
    pub script_dir: &'a Path,
    pub uv: &'a Path,
    /// SCRIPT_DIR's uv interpreter (find_convert_python), invoked directly.
    pub convert_python: &'a Path,
    /// The cpptraj binary (find_cpptraj); its directory goes first on PATH.
    pub cpptraj: &'a Path,
}

// --------------------------------------------------
#[derive(Debug)]
#[cfg_attr(test, derive(Default))]
pub struct ProcessedTrajectory {
    pub full_pdb: PathBuf,
    /// The standard topology beside full.pdb and minimal.pdb (graph only);
    /// None for coarse-grained systems, or when it could not be written
    pub full_psf: Option<PathBuf>,
    pub min_psf: Option<PathBuf>,
    pub full_xtc: PathBuf,
    pub min_pdb: PathBuf,
    /// The working minimal.mmcif this run wrote (`process::write_work_mmcifs`,
    /// mdrepo-rs#141); None when it could not be written
    pub min_mmcif: Option<PathBuf>,
    pub min_xtc: PathBuf,
    pub sampled_xtc: PathBuf,
    pub thumbnail_png: PathBuf,
    pub full_xtc_size: u64,
    pub trajectory_file_name: String,
    pub trajectory_file_stem: String,
    pub directory_name: String,

    /// Whether the SOURCE trajectory carried a time axis, as reported by
    /// cpptraj before conversion. `None` means unknown -- either the report
    /// could not be parsed, or the converted files already existed and the
    /// conversion was skipped, so nothing read the source this run.
    ///
    /// This cannot be recovered later: converting to XTC stamps cpptraj's
    /// default 1 ps/frame onto the output, so by the time anything measures
    /// full.xtc a fabricated spacing is indistinguishable from a real one.
    pub source_has_time_axis: Option<bool>,
    pub is_coarse_grained: bool,

    /// mdrepo-rs#141: why full.pdb and minimal.pdb were set aside and are
    /// not published (`process::set_aside_unfit_pdbs`), or None when they
    /// are
    pub pdbs_unpublished: Option<String>,

    /// For the submitter: what this replicate's processing could not do
    /// and left as it was, e.g. a `.psf` whose elements could not be read.
    pub warnings: Vec<String>,
}

// --------------------------------------------------
#[derive(Debug)]
pub struct ProcessedTarball {
    pub path: PathBuf,
    pub file_type: String,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RmsdRmsf {
    pub rmsd: Vec<f64>,
    pub rmsf: Vec<f64>,

    /// The residue of each `rmsf` value. Absent from an `rmsd_rmsf.json`
    /// written before mdrepo-rs#169, whose RMSF may also be thinned.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rmsf_residues: Option<RmsfResidues>,
}

// --------------------------------------------------
/// The residue each RMSF value was measured on, as `get_rmsd_rmsf.py`
/// writes it: four lists parallel to the values (mdrepo-rs#169). The site
/// uses them to tie a point on the RMSF chart to a residue in the viewer.
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RmsfResidues {
    /// chainID, else segid, else empty
    pub chains: Vec<String>,
    /// The residue number as the topology states it
    pub numbers: Vec<i32>,
    pub insertion_codes: Vec<String>,
    pub names: Vec<String>,
}

impl RmsfResidues {
    /// One entry in every list for each of `num_values` RMSF values
    pub fn fits(&self, num_values: usize) -> bool {
        [
            self.chains.len(),
            self.numbers.len(),
            self.insertion_codes.len(),
            self.names.len(),
        ]
        .iter()
        .all(|&n| n == num_values)
    }
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Duration {
    pub totaltime_ns: f64,
    pub sampling_frequency_ns: f32,
}

// --------------------------------------------------
#[derive(Debug, Clone, Default, Deserialize, Serialize, PartialEq)]
pub struct UniprotEntry {
    pub uniprot_id: String,
    pub name: String,
    pub sequence: String,

    /// UniProt's JSON for the entry, untrimmed, its `entryAudit.entryVersion`,
    /// and when it was fetched: md_uniprot's `response`, `entry_version` and
    /// `fetched_at` (md-repo-app 0287). None keeps what is stored.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub response: Option<serde_json::Value>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub entry_version: Option<i32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fetched_at: Option<chrono::DateTime<chrono::Utc>>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct UniprotResponse {
    #[serde(alias = "proteinDescription")]
    pub protein_description: UniprotProteinDesc,

    pub sequence: UniprotProteinSequence,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct UniprotProteinDesc {
    #[serde(alias = "recommendedName")]
    pub recommended_name: Option<UniprotProteinFullName>,

    #[serde(alias = "submissionNames")]
    pub submission_names: Option<Vec<UniprotProteinFullName>>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct UniprotProteinFullName {
    #[serde(alias = "fullName")]
    pub full_name: UniprotProteinFullNameValue,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct UniprotProteinFullNameValue {
    pub value: String,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct UniprotProteinSequence {
    pub value: String,
}

// --------------------------------------------------
#[derive(Debug, Clone, Default, Deserialize, Serialize)]
pub struct PdbEntry {
    pub pdb_id: String,
    pub title: String,
    pub classification: String,

    /// PDBe's responses for the entry, untrimmed (Ken, 2026-10-09): the
    /// molecules (md_pdb.response) and the SIFTS UniProt mappings
    /// (md_pdb.entities_response), and when they were fetched. RCSB's entry,
    /// which gives the title and classification, is not kept. None keeps what
    /// is stored.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub response: Option<serde_json::Value>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub entities_response: Option<serde_json::Value>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fetched_at: Option<chrono::DateTime<chrono::Utc>>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct PdbResponse {
    #[serde(alias = "struct")]
    pub struct_: PdbStruct,

    pub struct_keywords: PdbStructKeywords,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct PdbStruct {
    pub title: String,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct PdbStructKeywords {
    pub pdbx_keywords: String,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct PdbData {
    pub entry: PdbDataEntry,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct PdbDataEntry {
    pub polymer_entities: Vec<PdbPolymerEntities>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct PdbPolymerEntities {
    pub uniprots: Vec<PdbUniprot>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct PdbUniprot {
    pub rcsb_id: String,
    pub rcsb_uniprot_protein: RcsbUniprotProtein,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct RcsbUniprotProtein {
    pub name: RcsbUniprotProteinName,
    pub sequence: String,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct RcsbUniprotProteinName {
    pub value: String,
}

// --------------------------------------------------
/// The `import.json` payload. Kept on disk as the audit artifact of a run and
/// read by `push_sim_files.py`, which wants the `simulation` key.
#[derive(Debug, Deserialize, Serialize)]
pub struct Export {
    pub simulation: ExportSimulation,
}

// --------------------------------------------------
/// A ligand as it will be STORED, which is not the same shape as a ligand as it
/// was DECLARED.
///
/// `metadata::Ligand` is the TOML model: a name and whichever of `smiles` and
/// `inchi` the submitter chose to write, with `deny_unknown_fields` and a
/// round trip back out to a file. `md_ligand` holds four more columns that no
/// TOML has ever carried, so putting them on that struct would mean the
/// submitter's document model growing fields the document cannot express.
///
/// `declared_identity` is the field this type exists for. It records which
/// notation came from the submitter, and it is ONLY knowable before resolution
/// fills in the other one -- afterwards every ligand carries both and the
/// distinction is gone. Crucially it is not derivable from the resolved values
/// either, which is the bug this type fixes: an INFERRED ligand is synthesised
/// with a SMILES that `mol_id.py` perceived from coordinates, and asking that
/// synthetic struct what was declared answers "smiles" when the submitter
/// declared nothing at all. Simulations 98331 and 98332 recorded exactly that
/// on 2026-09-09, on the first six rows the column ever held.
#[derive(Debug, Clone, Deserialize, Serialize, PartialEq)]
pub struct ResolvedLigand {
    pub name: String,

    /// Present for a small molecule, derived from the InChI when the
    /// submitter gave only that. None for a polymer ligand, which has
    /// `chain_order` instead; `md_ligand` requires exactly one (md-repo-app
    /// 0286).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smiles: Option<String>,

    /// For a peptide, DNA or RNA ligand declared by sequence: the
    /// `chain_order` of its entry in `ExportSimulation::chains`
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chain_order: Option<u32>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub inchi: Option<String>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub inchikey: Option<String>,

    /// `"smiles"`, `"inchi"`, `"both"`, or None when the ligand was inferred
    /// rather than declared.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub declared_identity: Option<String>,

    /// The toolkit behind a value WE produced, so it is None when the
    /// submitter supplied both notations and nothing was derived.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub identity_software: Option<String>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct ExportSimulation {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub simulation_id: Option<u64>,

    pub lead_contributor_orcid: String,

    pub unique_file_hash_string: String,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub alias: Option<String>,

    pub short_description: String,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,

    /// None only for an agent import that found no software (stored as no
    /// md_software row; the site shows "Unknown"). Name and version come as
    /// a pair (Meta::findings).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub software_name: Option<String>,

    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub software_version: Option<String>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub run_commands: Option<String>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub pdb: Option<PdbEntry>,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub external_links: Vec<metadata::ExternalLink>,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub collections: Vec<String>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub forcefield: Option<String>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub forcefield_comments: Option<String>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub protonation_method: Option<String>,

    pub rmsd_values: Vec<f64>,

    pub rmsf_values: Vec<f64>,

    /// The residue of each `rmsf_values` entry; None for RMSF computed
    /// before mdrepo-rs#169, which then stores no residues
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rmsf_residues: Option<RmsfResidues>,

    pub duration: f64,

    pub sampling_frequency: f32,

    /// The submitter's DECLARED frame spacing in picoseconds, straight from
    /// the TOML. Distinct from `sampling_frequency` above, which is measured
    /// from the converted trajectory and is in nanoseconds. Absent for almost
    /// every simulation, which is correct: a trajectory carrying its own time
    /// axis needs no declaration and this stays None.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sampling_frequency_ps: Option<f64>,

    pub integration_timestep_fs: f64,

    /// None only for an agent import that found no temperature
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature_kelvin: Option<u32>,

    pub num_replicates: u32,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub water_type: Option<String>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub water_density: Option<f64>,

    pub structure_hash: String,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub creators: Vec<metadata::Creator>,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub original_files: Vec<MdFile>,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub processed_files: Vec<MdFile>,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub replicates: Vec<String>,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub ligands: Vec<ResolvedLigand>,

    /// Polymer chains for `md_chain`/`md_polymer`, in `chain_order`. Absent
    /// in import files written before 2026-10-01.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub chains: Vec<ImportChain>,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub solutes: Vec<metadata::Solute>,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub papers: Vec<metadata::Paper>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub is_embargoed: Option<bool>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub is_coarse_grained: Option<bool>,

    /// `mdr-process --agent-imported`: sets md_simulation.is_agent_imported.
    /// Absent (None) from payloads written before it and from every person's
    /// upload. A reprocess never clears the column, only sets it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub is_agent_imported: Option<bool>,
}

// --------------------------------------------------
/// One polymer chain as the import writes it: an `md_chain` row and the
/// `md_polymer` row it points at
#[derive(Debug, Clone, Deserialize, Serialize, PartialEq)]
pub struct ImportChain {
    /// 1, 2, 3, ... in file order, a declared chain in the place of its atoms
    pub chain_order: u32,

    /// The chain letter as written, possibly blank
    pub chain_label: String,

    /// `structure`: cut from full.pdb by the splitter. `declared`: a blob
    /// residue matched to a ligand's declared sequence by composition.
    pub source: String,

    /// `protein`, `dna` or `rna`
    pub polymer_type: String,

    /// One letter per residue
    pub sequence: String,

    /// Chemical-component codes, caps excluded
    pub residues: Vec<String>,

    /// Residue numbers as written; None for a declared chain
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_residue: Option<i32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub last_residue: Option<i32>,

    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub n_terminal_cap: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub c_terminal_cap: Option<String>,

    /// Where the backbone is broken inside the chain, as indexes in
    /// `residues` (`sequence::Chain::breaks`). Empty for a declared chain.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub breaks: Vec<usize>,

    /// This simulation's UniProt lookup for the chain's polymer (see
    /// `reference.rs`). None: not looked up, and the polymer is left for a
    /// later run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference: Option<PolymerLookup>,
}

// --------------------------------------------------
/// What one polymer's UniProt lookup found: its `hits` are written once, to
/// md_polymer.match_method and an md_polymer_uniprot row per hit
/// (`ops::set_polymer_reference`); declared ones are added to a polymer
/// looked up before (`import::add_declared_references`)
#[derive(Debug, Clone, Deserialize, Serialize, PartialEq)]
pub struct PolymerLookup {
    /// `pdb`, `declared`, `aligned` or `none`; with several hits, the first
    /// part's
    pub match_method: String,

    /// One per part, in the polymer's order: several for a fused chain's
    /// SIFTS parts (0.17.0, `reference::sifts_parts`), else one; empty when
    /// `match_method` is `none`. (Before 0.17.0 `import.json` had a single
    /// `hit`; nothing reads the file back.)
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub hits: Vec<PolymerHit>,

    /// The simulation's other declared UniProt IDs that pass over the chain
    /// (`reference::passes`), not among `hits`: two entries with the same
    /// sequence, say. Each is another `declared` md_polymer_uniprot row
    /// (`ops::add_polymer_uniprots`), even on a polymer looked up before.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub other_declared: Vec<PolymerHit>,
}

// --------------------------------------------------
/// A polymer's UniProt reference: 1-based positions in the polymer's sequence
/// (`query_*`) and in the UniProt one (`reference_*`), and the percent
/// identity of the two over them
#[derive(Debug, Clone, Deserialize, Serialize, PartialEq)]
pub struct PolymerHit {
    pub uniprot: UniprotEntry,
    pub query_start: i32,
    pub query_end: i32,
    pub reference_start: i32,
    pub reference_end: i32,
    pub identity: f64,
}

// --------------------------------------------------
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct MdFile {
    pub name: String,

    pub file_type: String,

    pub size: u64,

    pub md5_sum: String,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,

    #[serde(skip_serializing_if = "Option::is_none")]
    pub is_primary: Option<bool>,
}

// --------------------------------------------------
#[derive(Debug)]
pub struct RunImportArgs<'a> {
    pub simulation: &'a ExportSimulation,
    pub server: &'a Server,
    pub reprocess_simulation_id: Option<u64>,
    pub replace_original_files: bool,
    pub ticket_id: Option<i64>,
}

// --------------------------------------------------
/// What the importer hands to `push_sim_files.py`.
#[derive(Debug)]
pub struct ImportResult {
    /// The `import.json` the push script re-reads the simulation from.
    pub filename: String,
    pub simulation_id: u32,
}

// --------------------------------------------------
#[derive(Debug)]
pub struct ProcessResult {
    /// The imported simulation's ID. `None` on a dry run (nothing imported).
    pub simulation_id: Option<u32>,

    /// Non-fatal errors/warnings collected during processing.
    pub warnings: Vec<String>,

    /// Wall-clock time spent in the parallel trajectory-processing step.
    pub trajectory_processing_elapsed: std::time::Duration,

    /// Wall-clock time spent on the chains' UniProt lookup
    /// (`reference::lookup_chains`).
    pub blast_elapsed: std::time::Duration,

    /// Wall-clock time spent pushing processed files to iRODS
    /// (`run_push`). `None` on a dry run, which skips the push.
    pub push_elapsed: Option<std::time::Duration>,
}

// --------------------------------------------------
/// What `push_sim_files.py` writes to `pushed.json`: the per-file verification
/// results plus `complete`, the AND of every file being present on its remote
/// with a matching MD5. Drives the `is_placeholder` flip.
#[derive(Debug, Deserialize, Serialize)]
pub struct PushOutcome {
    pub simulation_id: u32,
    pub complete: bool,
    pub files: Vec<PushedFile>,
    #[serde(default)]
    pub errors: Vec<String>,
}

#[derive(Debug, Deserialize, Serialize)]
pub struct PushedFile {
    /// "media" or "irods".
    pub location: String,
    pub src: String,
    pub dest: String,
    pub size: u64,
    pub expected_md5: String,
    #[serde(default)]
    pub remote_md5: Option<String>,
    pub present: bool,
    pub verified: bool,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct DoiPaper {
    #[serde(deserialize_with = "de_text")]
    pub title: String,

    #[serde(default)]
    pub author: Vec<DoiAuthor>,

    #[serde(default, deserialize_with = "de_opt_text")]
    pub publisher: Option<String>,

    #[serde(rename = "URL")]
    pub url: Option<String>,

    #[serde(default, deserialize_with = "de_opt_text")]
    pub journal: Option<String>,

    #[serde(rename = "container-title", default, deserialize_with = "de_opt_text")]
    pub container_title: Option<String>,

    pub volume: Option<String>,

    #[serde(default, deserialize_with = "de_opt_text")]
    pub page: Option<String>,

    /// Journals that number articles rather than paginating them (Scientific
    /// Data, Nature Communications, Scientific Reports, ...) report an
    /// `article-number` and carry no `page` at all.
    #[serde(rename = "article-number", default, deserialize_with = "de_opt_text")]
    pub article_number: Option<String>,

    #[serde(default, deserialize_with = "de_opt_text")]
    pub issue: Option<String>,

    /// Some records report the issue only here, not at the top level.
    #[serde(rename = "journal-issue")]
    pub journal_issue: Option<DoiJournalIssue>,

    pub published: Option<DoiDateParts>,

    pub issued: Option<DoiDateParts>,

    #[serde(rename = "published-print")]
    pub published_print: Option<DoiDateParts>,

    #[serde(rename = "published-online")]
    pub published_online: Option<DoiDateParts>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct DoiJournalIssue {
    #[serde(default, deserialize_with = "de_opt_text")]
    pub issue: Option<String>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct DoiAuthor {
    #[serde(default, deserialize_with = "de_opt_text")]
    pub family: Option<String>,

    #[serde(default, deserialize_with = "de_opt_text")]
    pub given: Option<String>,

    /// Consortium and organization authors carry a single `name` and neither a
    /// `given` nor a `family`.
    #[serde(default, deserialize_with = "de_opt_text")]
    pub name: Option<String>,
}

impl DoiAuthor {
    /// "Given Family", or whichever half the record has; a consortium author
    /// falls back to its `name`. `None` when the entry names nobody, so that
    /// such an entry drops out of the author list rather than joining it as an
    /// empty string.
    pub fn display_name(&self) -> Option<String> {
        let parts: Vec<&str> = [self.given.as_deref(), self.family.as_deref()]
            .into_iter()
            .flatten()
            .collect();

        if parts.is_empty() {
            self.name.clone()
        } else {
            Some(parts.join(" "))
        }
    }
}

// --------------------------------------------------
/// A DOI text field arrives as either a string or a list of strings; Crossref
/// sends `title` and `container-title` both ways.
#[derive(Deserialize)]
#[serde(untagged)]
enum DoiText {
    One(String),
    Many(Vec<String>),
}

// --------------------------------------------------
/// Normalize a DOI text field: take the first value of a list, undo Crossref's
/// XML escaping ("Nature Structural &amp; Molecular Biology") and collapse the
/// whitespace it uses to pretty-print titles that contain markup across several
/// indented lines. Both have to be undone here or the escaped, ragged form is
/// what lands in `md_pub`.
fn clean_text(text: DoiText) -> Option<String> {
    let value = match text {
        DoiText::One(val) => Some(val),
        DoiText::Many(vals) => vals.into_iter().next(),
    }?;

    let collapsed = unescape_entities(&value)
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ");

    (!collapsed.is_empty()).then_some(collapsed)
}

// --------------------------------------------------
/// Replace the XML entities Crossref escapes with the characters they stand
/// for. Anything that is not a known entity is left as written, so a bare `&`
/// survives intact.
fn unescape_entities(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;

    while let Some(start) = rest.find('&') {
        out.push_str(&rest[..start]);
        rest = &rest[start..];

        let decoded = rest
            .find(';')
            .and_then(|semi| Some((decode_entity(&rest[1..semi])?, semi)));

        match decoded {
            Some((ch, semi)) => {
                out.push(ch);
                rest = &rest[semi + 1..];
            }
            _ => {
                out.push('&');
                rest = &rest[1..];
            }
        }
    }

    out.push_str(rest);

    out
}

// --------------------------------------------------
/// Decode the body of an entity -- the part between `&` and `;` -- whether it
/// is named (`amp`) or numeric (`#39`, `#x27`).
fn decode_entity(body: &str) -> Option<char> {
    match body {
        "amp" => Some('&'),
        "lt" => Some('<'),
        "gt" => Some('>'),
        "quot" => Some('"'),
        "apos" => Some('\''),
        "nbsp" => Some(' '),
        _ => {
            let digits = body.strip_prefix('#')?;
            let code = match digits.strip_prefix(['x', 'X']) {
                Some(hex) => u32::from_str_radix(hex, 16).ok()?,
                _ => digits.parse().ok()?,
            };
            char::from_u32(code)
        }
    }
}

// --------------------------------------------------
fn de_text<'de, D>(deserializer: D) -> Result<String, D::Error>
where
    D: Deserializer<'de>,
{
    Ok(clean_text(DoiText::deserialize(deserializer)?).unwrap_or_default())
}

// --------------------------------------------------
fn de_opt_text<'de, D>(deserializer: D) -> Result<Option<String>, D::Error>
where
    D: Deserializer<'de>,
{
    Ok(Option::<DoiText>::deserialize(deserializer)?.and_then(clean_text))
}

// --------------------------------------------------
/// Crossref/DOI dates arrive as `{"date-parts": [[year, month, day]]}`: a list
/// of date tuples (usually one), each `[year]`, `[year, month]`, or a full date.
/// Used for both the `published` and `issued` fields, which share this shape.
#[derive(Debug, Deserialize, Serialize)]
pub struct DoiDateParts {
    #[serde(alias = "date-parts")]
    pub date_parts: Vec<Vec<u32>>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct TicketInfo {
    pub first_name: String,
    pub last_name: Option<String>,
    pub email: String,
    pub institution: Option<String>,
    pub orcid: String,
    // Older ticket.json files predate this field; default to empty rather
    // than fail to deserialize (this struct is read on the failure-reporting
    // path, so it must tolerate tickets fetched before this field existed).
    #[serde(default)]
    pub username: String,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct InferredLigand {
    pub structure: InferredLigandStructure,
    pub name: InferredLigandName,
}

// --------------------------------------------------
/// A peptide ligand `mol_id.py` found: residues with no standard name,
/// peptide-bonded to each other and to no chain (cyclosporin's). It has a
/// sequence and no SMILES.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct InferredPeptide {
    /// One letter per residue, `X` for one with no one-letter code; the caps
    /// are left out
    pub sequence: String,

    /// The residue names in chain order, caps included
    pub resnames: Vec<String>,

    #[serde(default)]
    pub cyclic: bool,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct InferredLigandName {
    pub smiles_input: String,
    pub cid: Option<u32>,
    pub iupac_name: Option<String>,
    pub inchikey: Option<String>,
    pub wikidata_label: Option<String>,
    pub pubchem_title: Option<String>,
    pub best_name: Option<String>,
    pub name_source: Option<String>,
    pub common_name: Option<String>,
    pub formula: Option<String>,
    pub charge: Option<i32>,
    pub synonyms: Option<Vec<String>>,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct InferredLigandStructure {
    pub smiles: String,
    pub formula: String,
    pub num_atoms: u32,
    pub num_heavy_atoms: u32,
    pub charge: i32,
    pub inchikey: String,
    pub resname: String,
}

// --------------------------------------------------
#[derive(Debug, Deserialize, Serialize)]
pub struct CheckedLigand {
    pub smi1_canonical: String,
    pub smi2_canonical: String,
    pub formula1: String,
    pub formula2: String,
    pub charge1: i32,
    pub charge2: i32,
    pub exact_match: bool,
    pub same_connectivity: bool,
    pub same_connectivity_and_stereo: bool,
    pub same_inchi: bool,
    pub differences: Vec<String>,
    pub inchi1: String,
    pub inchi2: String,
    pub connectivity_layer: Option<String>,

    /// Whether the two have the same heavy atoms, element by element; part
    /// of `same_connectivity` since review F4. `None` from a
    /// compare_smiles.py from before that, whose `same_connectivity` is the
    /// InChI /c layer alone (`compare_smiles` logs it).
    #[serde(default)]
    pub same_heavy_atoms: Option<bool>,
}

// --------------------------------------------------
#[derive(Debug, strum_macros::Display)]
pub enum UniprotDb {
    Swissprot,
    Trembl,
}

// --------------------------------------------------
#[derive(Debug, strum_macros::EnumIter, strum_macros::Display)]
pub enum ProcessedTrajectoryType {
    Full,
    Minimal,
    Sampled,
}

// --------------------------------------------------
#[derive(Debug)]
pub struct ImportJsonArgs<'a> {
    pub meta: Meta,
    pub import_json: &'a Path,
    pub processed_dir: &'a Path,
    pub meta_path: &'a Path,
    pub input_dir: &'a Path,
    pub script_dir: &'a Path,
    pub blast_dir: &'a Path,
    pub uv: &'a Path,
    pub example_trajectory: &'a ProcessedTrajectory,
    pub all_trajectories: &'a [ProcessedTrajectory],
    pub trajectory_tarballs: &'a [ProcessedTarball],
    pub reprocess_simulation_id: Option<u64>,
    pub replicates: &'a [String],
    pub replace_original_files: bool,
    pub blast_num_threads: usize,
    /// `process --agent-imported`
    pub agent_imported: bool,
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::{DoiAuthor, DoiPaper, UniprotResponse};
    use anyhow::Result;
    use std::fs;

    #[test]
    fn test_doi_paper() -> Result<()> {
        let text = fs::read_to_string("tests/inputs/doi.json")?;
        let paper: DoiPaper = serde_json::from_str(&text)?;
        assert_eq!(paper.publisher, Some("arXiv".to_string()));
        Ok(())
    }

    // Regression: a Crossref/DOI response (10.1038/s41597-024-04140-z) where
    // `volume` is a string ("11") and `published.date-parts` is nested
    // ([[2024,11,28]]). Both used to fail to deserialize into DoiPaper.
    #[test]
    fn test_doi_paper_crossref_string_volume_and_nested_dates() -> Result<()> {
        let text = fs::read_to_string("tests/inputs/doi-crossref.json")?;
        let paper: DoiPaper = serde_json::from_str(&text)?;
        assert_eq!(paper.volume, Some("11".to_string()));
        assert_eq!(
            paper.published.unwrap().date_parts,
            vec![vec![2024, 11, 28]]
        );
        assert_eq!(paper.issued.unwrap().date_parts, vec![vec![2024, 11, 28]]);
        // The journal is `container-title`, not the publisher.
        assert_eq!(paper.container_title, Some("Scientific Data".to_string()));
        assert_eq!(
            paper.publisher,
            Some("Springer Science and Business Media LLC".to_string())
        );
        Ok(())
    }

    // The same record is also the article-number case: Scientific Data numbers
    // articles instead of paginating them, so it has no `page` at all.
    #[test]
    fn test_doi_paper_issue_and_article_number() -> Result<()> {
        let text = fs::read_to_string("tests/inputs/doi-crossref.json")?;
        let paper: DoiPaper = serde_json::from_str(&text)?;
        assert_eq!(paper.issue, Some("1".to_string()));
        assert_eq!(paper.journal_issue.unwrap().issue, Some("1".to_string()));
        assert_eq!(paper.page, None);
        assert_eq!(paper.article_number, Some("1299".to_string()));
        Ok(())
    }

    // Crossref sends `title` and `container-title` as either a string or a
    // list, escapes markup, and pretty-prints titles that contain markup across
    // several indented lines. All three used to reach `md_pub` as written -- or,
    // for the list, to fail to deserialize and drop the paper entirely.
    #[test]
    fn test_doi_paper_list_fields_and_escapes() -> Result<()> {
        let text = r#"{
            "title": [
                "Structure of the\n                 protein &amp; its ligand"
            ],
            "container-title": ["Nature Structural &amp; Molecular Biology"],
            "author": []
        }"#;
        let paper: DoiPaper = serde_json::from_str(text)?;
        assert_eq!(paper.title, "Structure of the protein & its ligand");
        assert_eq!(
            paper.container_title,
            Some("Nature Structural & Molecular Biology".to_string())
        );
        Ok(())
    }

    // An empty list is as good as an absent field, and a bare `&` is not an
    // entity: it has to survive unescaping untouched.
    #[test]
    fn test_doi_paper_empty_list_and_bare_ampersand() -> Result<()> {
        let text = r#"{
            "title": "Ligand binding in AT&T's assay (&#37; bound)",
            "container-title": [],
            "author": []
        }"#;
        let paper: DoiPaper = serde_json::from_str(text)?;
        assert_eq!(paper.title, "Ligand binding in AT&T's assay (% bound)");
        assert_eq!(paper.container_title, None);
        Ok(())
    }

    // A consortium author carries a `name` and neither `given` nor `family`,
    // and an author may carry only one of the two halves. Both used to fail to
    // deserialize, taking the whole record with them.
    #[test]
    fn test_doi_author_partial_names() -> Result<()> {
        let text = r#"{
            "title": "A collaborative study",
            "author": [
                {"given": "Ada", "family": "Lovelace"},
                {"family": "Hopper"},
                {"given": "Grace"},
                {"name": "The MDRepo Consortium"},
                {"ORCID": "https://orcid.org/0000-0000-0000-0000"}
            ]
        }"#;
        let paper: DoiPaper = serde_json::from_str(text)?;
        let names: Vec<Option<String>> =
            paper.author.iter().map(DoiAuthor::display_name).collect();
        assert_eq!(
            names,
            vec![
                Some("Ada Lovelace".to_string()),
                Some("Hopper".to_string()),
                Some("Grace".to_string()),
                Some("The MDRepo Consortium".to_string()),
                None,
            ]
        );
        Ok(())
    }

    // Regression: UniProt sends `submissionNames` as a list, not an object,
    // for entries with no `recommendedName` (e.g. TrEMBL-only, such as
    // B1AL40). This used to fail to deserialize and drop the entry entirely.
    #[test]
    fn test_uniprot_response_submission_names_list() -> Result<()> {
        let text = fs::read_to_string("tests/inputs/uniprot-trembl.json")?;
        let uniprot: UniprotResponse = serde_json::from_str(&text)?;
        assert!(uniprot.protein_description.recommended_name.is_none());
        let submission_names = uniprot
            .protein_description
            .submission_names
            .expect("submission names");
        assert_eq!(
            submission_names[0].full_name.value,
            "Zinc finger protein 248"
        );
        Ok(())
    }
}
