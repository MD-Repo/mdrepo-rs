#![allow(dead_code)]

use chrono::{DateTime, Utc};
use diesel::prelude::*;
use serde::{Deserialize, Serialize};
use utoipa::ToSchema;
use uuid::Uuid;

use crate::schema::*;

// ── md_collection ─────────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_collection)]
#[diesel(belongs_to(User))]
pub struct Collection {
    pub id: i64,
    pub name: String,
    pub description: Option<String>,
    pub user_id: i64,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_collection)]
pub struct NewCollection {
    pub name: String,
    pub description: Option<String>,
    pub user_id: i64,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_collection)]
pub struct CollectionUpdate {
    pub name: Option<String>,
    pub description: Option<Option<String>>,
    pub user_id: Option<i64>,
}

// ── md_creator ────────────────────────────────────────────────────────────────
//
// One row per distinct person, rather than the one row per
// (person, simulation) that the dropped `md_contribution` held.

#[derive(
    Debug, Queryable, Selectable, Identifiable, Serialize, Deserialize, ToSchema,
)]
#[diesel(table_name = md_creator)]
pub struct Creator {
    pub id: i64,
    pub name: Option<String>,
    pub orcid: Option<String>,
    pub email: Option<String>,
    pub institution: Option<String>,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_creator)]
pub struct NewCreator {
    pub name: Option<String>,
    pub orcid: Option<String>,
    pub email: Option<String>,
    pub institution: Option<String>,
}

// ── md_simulation_creator ─────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_simulation_creator)]
#[diesel(primary_key(simulation_id, creator_id))]
#[diesel(belongs_to(Simulation))]
#[diesel(belongs_to(Creator))]
pub struct SimulationCreator {
    pub simulation_id: i64,
    pub creator_id: i64,
    pub rank: i32,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_simulation_creator)]
pub struct NewSimulationCreator {
    pub simulation_id: i64,
    pub creator_id: i64,
    pub rank: i32,
}

// ── md_external_link ──────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_external_link)]
#[diesel(belongs_to(Simulation))]
pub struct ExternalLink {
    pub id: i64,
    pub url: String,
    pub label: Option<String>,
    pub simulation_id: i64,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_external_link)]
pub struct NewExternalLink {
    pub url: String,
    pub label: Option<String>,
    pub simulation_id: i64,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_external_link)]
pub struct ExternalLinkUpdate {
    pub url: Option<String>,
    pub label: Option<Option<String>>,
    pub simulation_id: Option<i64>,
}

// ── md_feature_switch ─────────────────────────────────────────────────────────

#[derive(
    Debug, Queryable, Selectable, Identifiable, Serialize, Deserialize, ToSchema,
)]
#[diesel(table_name = md_feature_switch)]
pub struct FeatureSwitch {
    pub id: i64,
    pub irods_service_available: bool,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_feature_switch)]
pub struct NewFeatureSwitch {
    pub irods_service_available: bool,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_feature_switch)]
pub struct FeatureSwitchUpdate {
    pub irods_service_available: Option<bool>,
}

// ── md_frontend_download_instance ────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_frontend_download_instance)]
#[diesel(belongs_to(Simulation))]
#[diesel(belongs_to(User))]
pub struct DownloadInstance {
    pub id: i64,
    pub created_on: DateTime<Utc>,
    pub used: bool,
    pub simulation_id: i64,
    pub user_id: Option<i64>,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_frontend_download_instance)]
pub struct NewDownloadInstance {
    pub created_on: DateTime<Utc>,
    pub used: bool,
    pub simulation_id: i64,
    pub user_id: Option<i64>,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_frontend_download_instance)]
pub struct DownloadInstanceUpdate {
    pub used: Option<bool>,
    pub simulation_id: Option<i64>,
    pub user_id: Option<Option<i64>>,
}

// ── md_frontend_download_instance_processed_files ────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_frontend_download_instance_processed_files)]
#[diesel(belongs_to(DownloadInstance, foreign_key = frontenddownloadinstance_id))]
#[diesel(belongs_to(ProcessedFile, foreign_key = simulationprocessedfile_id))]
pub struct DownloadProcessedFile {
    pub id: i64,
    pub frontenddownloadinstance_id: i64,
    pub simulationprocessedfile_id: i64,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_frontend_download_instance_processed_files)]
pub struct NewDownloadProcessedFile {
    pub frontenddownloadinstance_id: i64,
    pub simulationprocessedfile_id: i64,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_frontend_download_instance_processed_files)]
pub struct DownloadProcessedFileUpdate {
    pub frontenddownloadinstance_id: Option<i64>,
    pub simulationprocessedfile_id: Option<i64>,
}

// ── md_frontend_download_instance_uploaded_files ─────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_frontend_download_instance_uploaded_files)]
#[diesel(belongs_to(DownloadInstance, foreign_key = frontenddownloadinstance_id))]
#[diesel(belongs_to(UploadedFile, foreign_key = simulationuploadedfile_id))]
pub struct DownloadUploadedFile {
    pub id: i64,
    pub frontenddownloadinstance_id: i64,
    pub simulationuploadedfile_id: i64,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_frontend_download_instance_uploaded_files)]
pub struct NewDownloadUploadedFile {
    pub frontenddownloadinstance_id: i64,
    pub simulationuploadedfile_id: i64,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_frontend_download_instance_uploaded_files)]
pub struct DownloadUploadedFileUpdate {
    pub frontenddownloadinstance_id: Option<i64>,
    pub simulationuploadedfile_id: Option<i64>,
}

// ── md_ligand ─────────────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_ligand)]
#[diesel(belongs_to(Simulation))]
pub struct Ligand {
    pub id: i64,
    pub name: String,
    /// Null for a polymer ligand, which has `chain_id` instead (md-repo-app
    /// 0286; exactly one of the two is set).
    pub smiles: Option<String>,
    pub inchi: Option<String>,
    pub inchikey: Option<String>,
    pub declared_identity: Option<String>,
    pub identity_software: Option<String>,
    pub simulation_id: i64,
    pub chain_id: Option<i64>,
    /// How many copies of the molecule the simulation's structure holds
    /// (md-repo-app 0303, mdrepo-rs#105). Null is "not counted", never one:
    /// set after the import from the residues the ligand was placed on.
    pub num_copies: Option<i32>,
}

/// Not `num_copies`: it is counted after the ligand is placed, so an insert
/// leaves it null
#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_ligand)]
pub struct NewLigand {
    pub name: String,
    pub smiles: Option<String>,
    pub inchi: Option<String>,
    pub inchikey: Option<String>,
    pub declared_identity: Option<String>,
    pub identity_software: Option<String>,
    pub simulation_id: i64,
    pub chain_id: Option<i64>,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_ligand)]
pub struct LigandUpdate {
    pub name: Option<String>,
    pub smiles: Option<String>,
    pub inchi: Option<String>,
    pub inchikey: Option<String>,
    pub declared_identity: Option<String>,
    pub identity_software: Option<String>,
    pub simulation_id: Option<i64>,
}

// ── md_polymer ────────────────────────────────────────────────────────────────

/// Each distinct protein, DNA or RNA sequence, once (md-repo-app 0283).
/// Unique on (`polymer_type`, `residues_hash`).
#[derive(
    Debug, Queryable, Selectable, Identifiable, Serialize, Deserialize, ToSchema,
)]
#[diesel(table_name = md_polymer)]
pub struct Polymer {
    pub id: i64,
    pub polymer_type: String,
    pub sequence: String,
    pub residues: Vec<String>,
    pub residues_hash: String,
    pub num_residues: i32,
    /// The outcome of the UniProt search for the whole polymer: null not yet
    /// tried, `none` nothing found, else the method of its first
    /// `md_polymer_uniprot` row (lowest `query_start`)
    pub match_method: Option<String>,
}

/// A new polymer has not been looked up yet; `ops::set_polymer_reference`
/// records the result.
#[derive(Debug, Insertable)]
#[diesel(table_name = md_polymer)]
pub struct NewPolymer {
    pub polymer_type: String,
    pub sequence: String,
    pub residues: Vec<String>,
    pub residues_hash: String,
    pub num_residues: i32,
}

/// A polymer's UniProt hit, one part of it, as the lookup hands it to
/// `ops::set_polymer_reference` (or the backfill to
/// `ops::replace_polymer_uniprots`), which writes it as an
/// `md_polymer_uniprot` row (it lived on md_polymer from md-repo-app 0289
/// until 0294). The row's
/// CHECKs want all of it, so there are no optional fields. `match_method` is
/// how it was found: `pdb` (an entry SIFTS lists for the declared PDB ID;
/// 0290), `declared` (a declared UniProt ID; 0292) or `aligned` (the search),
/// each passing the same BLAST rule. `query_*` are 1-based positions in the
/// polymer's sequence, `reference_*` in the UniProt one; `identity` is a
/// percent.
#[derive(Debug, Clone, PartialEq)]
pub struct PolymerReference {
    pub match_method: String,
    pub uniprot_id: i64,
    pub query_start: i32,
    pub query_end: i32,
    pub reference_start: i32,
    pub reference_end: i32,
    pub identity: f64,
}

// ── md_polymer_uniprot ────────────────────────────────────────────────────────

/// One UniProt reference of a polymer, i.e. of one part of it (md-repo-app
/// 0293): most polymers have one, a fused one (receptor + T4 lysozyme/BRIL)
/// one per part. Unique on (`polymer_id`, `query_start`); `query_end` cannot
/// pass the polymer's `num_residues` (a trigger, since that crosses tables).
#[derive(
    Debug,
    Clone,
    PartialEq,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_polymer_uniprot)]
#[diesel(belongs_to(Polymer))]
#[diesel(belongs_to(Uniprot))]
pub struct PolymerUniprot {
    pub id: i64,
    pub polymer_id: i64,
    pub uniprot_id: i64,
    pub match_method: String,
    pub query_start: i32,
    pub query_end: i32,
    pub reference_start: i32,
    pub reference_end: i32,
    pub identity: f64,
}

#[derive(Debug, Insertable)]
#[diesel(table_name = md_polymer_uniprot)]
pub struct NewPolymerUniprot<'a> {
    pub polymer_id: i64,
    pub uniprot_id: i64,
    pub match_method: &'a str,
    pub query_start: i32,
    pub query_end: i32,
    pub reference_start: i32,
    pub reference_end: i32,
    pub identity: f64,
}

// ── md_chain ──────────────────────────────────────────────────────────────────

/// One polymer molecule in one simulation (md-repo-app 0283)
#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_chain)]
#[diesel(belongs_to(Simulation))]
#[diesel(belongs_to(Polymer))]
pub struct Chain {
    pub id: i64,
    pub chain_order: i32,
    pub chain_label: String,
    pub source: String,
    pub first_residue: Option<i32>,
    pub last_residue: Option<i32>,
    pub n_terminal_cap: Option<String>,
    pub c_terminal_cap: Option<String>,
    pub simulation_id: i64,
    pub polymer_id: i64,
}

#[derive(Debug, Insertable)]
#[diesel(table_name = md_chain)]
pub struct NewChain {
    pub chain_order: i32,
    pub chain_label: String,
    pub source: String,
    pub first_residue: Option<i32>,
    pub last_residue: Option<i32>,
    pub n_terminal_cap: Option<String>,
    pub c_terminal_cap: Option<String>,
    pub simulation_id: i64,
    pub polymer_id: i64,
}

// ── md_pdb ────────────────────────────────────────────────────────────────────

#[derive(
    Debug, Queryable, Selectable, Identifiable, Serialize, Deserialize, ToSchema,
)]
#[diesel(table_name = md_pdb)]
pub struct Pdb {
    pub id: i64,
    pub pdb_id: String,
    pub classification: Option<String>,
    pub title: Option<String>,
    /// PDBe's molecules response, raw (POST /pdb/entry/molecules/)
    pub response: Option<serde_json::Value>,
    /// PDBe's SIFTS UniProt mappings, raw (GET /mappings/uniprot/<id>)
    pub entities_response: Option<serde_json::Value>,
    pub fetched_at: Option<DateTime<Utc>>,
}

/// `upsert_pdb` keeps the stored responses when these are `None`.
#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_pdb)]
pub struct NewPdb {
    pub pdb_id: String,
    pub classification: Option<String>,
    pub title: Option<String>,
    pub response: Option<serde_json::Value>,
    pub entities_response: Option<serde_json::Value>,
    pub fetched_at: Option<DateTime<Utc>>,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_pdb)]
pub struct PdbUpdate {
    pub pdb_id: Option<String>,
    pub classification: Option<Option<String>>,
    pub title: Option<Option<String>>,
}

// ── md_processed_file ─────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_processed_file)]
#[diesel(belongs_to(Simulation))]
pub struct ProcessedFile {
    pub id: i64,
    pub file_type: String,
    pub local_file_path: String,
    pub filename: String,
    pub simulation_id: i64,
    pub file_size_bytes: Option<i64>,
    pub description: Option<String>,
    pub md5_hash: Option<String>,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_processed_file)]
pub struct NewProcessedFile {
    pub file_type: String,
    pub local_file_path: String,
    pub filename: String,
    pub simulation_id: i64,
    pub file_size_bytes: Option<i64>,
    pub description: Option<String>,
    pub md5_hash: Option<String>,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_processed_file)]
pub struct ProcessedFileUpdate {
    pub file_type: Option<String>,
    pub local_file_path: Option<String>,
    pub filename: Option<String>,
    pub simulation_id: Option<i64>,
    pub file_size_bytes: Option<Option<i64>>,
    pub description: Option<Option<String>>,
    pub md5_hash: Option<Option<String>>,
}

// ── md_replicate ──────────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_replicate)]
#[diesel(belongs_to(Simulation))]
pub struct Replicate {
    pub id: i64,
    pub trajectory_file_name: String,
    pub simulation_id: i64,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_replicate)]
pub struct NewReplicate {
    pub trajectory_file_name: String,
    pub simulation_id: i64,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_replicate)]
pub struct ReplicateUpdate {
    pub trajectory_file_name: Option<String>,
    pub simulation_id: Option<i64>,
}

// ── md_pub ────────────────────────────────────────────────────────────────────

#[derive(
    Debug, Queryable, Selectable, Identifiable, Serialize, Deserialize, ToSchema,
)]
#[diesel(table_name = md_pub)]
pub struct Pub {
    pub id: i64,
    pub title: String,
    pub authors: String,
    pub journal: String,
    pub volume: i32,
    pub number: Option<String>,
    pub year: i32,
    pub pages: Option<String>,
    pub doi: Option<String>,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_pub)]
pub struct NewPub {
    pub title: String,
    pub authors: String,
    pub journal: String,
    pub volume: i32,
    pub number: Option<String>,
    pub year: i32,
    pub pages: Option<String>,
    pub doi: Option<String>,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_pub)]
pub struct PubUpdate {
    pub title: Option<String>,
    pub authors: Option<String>,
    pub journal: Option<String>,
    pub volume: Option<i32>,
    pub number: Option<Option<String>>,
    pub year: Option<i32>,
    pub pages: Option<Option<String>>,
    pub doi: Option<Option<String>>,
}

// ── md_simulation ─────────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_simulation)]
#[diesel(belongs_to(Software))]
#[diesel(belongs_to(Ticket, foreign_key = md_repo_ticket_id))]
#[diesel(belongs_to(User, foreign_key = contributor_id))]
#[diesel(belongs_to(Pdb))]
pub struct Simulation {
    pub id: i64,
    pub description: Option<String>,
    pub run_commands: Option<String>,
    pub water_type: Option<String>,
    pub water_density: Option<f64>,
    pub duration: Option<f64>,
    pub sampling_frequency: Option<f64>,
    /// The submitter's DECLARED frame spacing, in picoseconds. Distinct from
    /// `sampling_frequency` above, which is in nanoseconds and is measured
    /// from the converted trajectory: this is what was asserted, that is what
    /// was observed.
    pub sampling_frequency_ps: Option<f64>,
    pub creation_date: DateTime<Utc>,
    pub software_id: Option<i64>,
    pub md_repo_ticket_id: Option<i64>,
    pub is_placeholder: bool,
    pub contributor_id: Option<i64>,
    pub unique_file_hash_string: Option<String>,
    pub forcefield: Option<String>,
    pub forcefield_comments: Option<String>,
    pub temperature: Option<i32>,
    pub is_deprecated: bool,
    pub protonation_method: Option<String>,
    pub integration_timestep_fs: Option<f64>,
    pub short_description: String,
    pub pdb_id: Option<i64>,
    pub is_public: bool,
    pub alias: Option<String>,
    pub is_embargoed: bool,
    pub is_coarse_grained: bool,
    pub num_replicates: Option<i32>,
    pub irods_ticket: Option<String>,
    pub superseding_simulation_id: Option<i32>,
    /// Imported or prepared by an AI agent (`mdr-process --agent-imported`);
    /// Django migration 0302.
    pub is_agent_imported: bool,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_simulation)]
pub struct NewSimulation {
    pub description: Option<String>,
    pub short_description: String,
    pub run_commands: Option<String>,
    pub water_type: Option<String>,
    pub water_density: Option<f64>,
    pub duration: Option<f64>,
    pub sampling_frequency: Option<f64>,
    pub sampling_frequency_ps: Option<f64>,
    pub integration_timestep_fs: Option<f64>,
    pub creation_date: DateTime<Utc>,
    pub software_id: Option<i64>,
    pub contributor_id: Option<i64>,
    pub unique_file_hash_string: Option<String>,
    pub forcefield: Option<String>,
    pub forcefield_comments: Option<String>,
    pub temperature: Option<i32>,
    pub is_placeholder: bool,
    pub is_deprecated: bool,
    pub is_public: bool,
    pub protonation_method: Option<String>,
    pub alias: Option<String>,
    pub pdb_id: Option<i64>,
    pub is_embargoed: bool,
    pub is_coarse_grained: bool,
    pub num_replicates: Option<i32>,
    pub irods_ticket: Option<String>,
    pub superseding_simulation_id: Option<i32>,
    pub md_repo_ticket_id: Option<i64>,
    pub is_agent_imported: bool,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_simulation)]
pub struct SimulationUpdate {
    pub description: Option<Option<String>>,
    pub short_description: Option<String>,
    pub run_commands: Option<Option<String>>,
    pub water_type: Option<Option<String>>,
    pub water_density: Option<Option<f64>>,
    pub duration: Option<Option<f64>>,
    pub sampling_frequency: Option<Option<f64>>,
    pub sampling_frequency_ps: Option<Option<f64>>,
    pub integration_timestep_fs: Option<Option<f64>>,
    pub software_id: Option<Option<i64>>,
    pub contributor_id: Option<Option<i64>>,
    pub unique_file_hash_string: Option<Option<String>>,
    pub forcefield: Option<Option<String>>,
    pub forcefield_comments: Option<Option<String>>,
    pub temperature: Option<Option<i32>>,
    pub is_placeholder: Option<bool>,
    pub is_deprecated: Option<bool>,
    pub is_public: Option<bool>,
    pub protonation_method: Option<Option<String>>,
    pub alias: Option<Option<String>>,
    pub pdb_id: Option<Option<i64>>,
    pub is_embargoed: Option<bool>,
    pub is_coarse_grained: Option<bool>,
    pub num_replicates: Option<Option<i32>>,
    pub irods_ticket: Option<Option<String>>,
    pub superseding_simulation_id: Option<Option<i32>>,
    pub md_repo_ticket_id: Option<Option<i64>>,
    pub is_agent_imported: Option<bool>,
}

// ── md_simulation_rmsd_rmsf ───────────────────────────────────────────────────

/// A simulation's RMSD (one value per frame) and RMSF (one value per
/// residue), and the residue each RMSF value was measured on: four lists
/// parallel to `rmsf_values`, null for a simulation processed before
/// mdrepo-rs#169. One row per simulation; Django migration 0314 moved the
/// two arrays here from md_simulation. A CHECK requires the four lists to
/// be all null, or all as long as `rmsf_values`.
///
/// The same struct is inserted and, on conflict, set: `treat_none_as_null`
/// so a run without residues clears the earlier ones instead of leaving
/// them paired with new values.
#[derive(
    Debug,
    Clone,
    PartialEq,
    Queryable,
    Selectable,
    Identifiable,
    Insertable,
    AsChangeset,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_simulation_rmsd_rmsf)]
#[diesel(primary_key(simulation_id))]
#[diesel(belongs_to(Simulation))]
#[diesel(treat_none_as_null = true)]
pub struct SimulationRmsdRmsf {
    pub simulation_id: i64,
    pub rmsd_values: Vec<f64>,
    pub rmsf_values: Vec<f64>,
    pub chain_labels: Option<Vec<String>>,
    pub residue_numbers: Option<Vec<i32>>,
    pub insertion_codes: Option<Vec<String>>,
    pub residue_names: Option<Vec<String>>,
}

// ── md_simulation_pub ─────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_simulation_pub)]
#[diesel(belongs_to(Simulation))]
#[diesel(belongs_to(Pub))]
pub struct SimulationPub {
    pub id: i64,
    pub simulation_id: i64,
    pub pub_id: i64,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_simulation_pub)]
pub struct NewSimulationPub {
    pub simulation_id: i64,
    pub pub_id: i64,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_simulation_pub)]
pub struct SimulationPubUpdate {
    pub simulation_id: Option<i64>,
    pub pub_id: Option<i64>,
}

// ── md_simulation_collection ──────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_simulation_collection)]
#[diesel(belongs_to(Simulation))]
#[diesel(belongs_to(Collection))]
pub struct SimulationCollection {
    pub id: i64,
    pub simulation_id: i64,
    pub collection_id: i64,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_simulation_collection)]
pub struct NewSimulationCollection {
    pub simulation_id: i64,
    pub collection_id: i64,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_simulation_collection)]
pub struct SimulationCollectionUpdate {
    pub simulation_id: Option<i64>,
    pub collection_id: Option<i64>,
}

// ── md_software ───────────────────────────────────────────────────────────────

#[derive(
    Debug, Queryable, Selectable, Identifiable, Serialize, Deserialize, ToSchema,
)]
#[diesel(table_name = md_software)]
pub struct Software {
    pub id: i64,
    pub name: String,
    pub version: Option<String>,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_software)]
pub struct NewSoftware {
    pub name: String,
    pub version: Option<String>,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_software)]
pub struct SoftwareUpdate {
    pub name: Option<String>,
    pub version: Option<Option<String>>,
}

// ── md_solute ────────────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_solute)]
#[diesel(belongs_to(Simulation))]
pub struct Solute {
    pub id: i64,
    pub name: String,
    pub concentration: f64,
    pub simulation_id: i64,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_solute)]
pub struct NewSolute {
    pub name: String,
    pub concentration: f64,
    pub simulation_id: i64,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_solute)]
pub struct SoluteUpdate {
    pub name: Option<String>,
    pub concentration: Option<f64>,
    pub simulation_id: Option<i64>,
}

// ── md_submission_completed_event ─────────────────────────────────────────────

#[derive(
    Debug, Queryable, Selectable, Identifiable, Serialize, Deserialize, ToSchema,
)]
#[diesel(table_name = md_submission_completed_event)]
pub struct SubmissionEvent {
    pub id: i64,
    pub created_at: DateTime<Utc>,
    pub path: String,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_submission_completed_event)]
pub struct NewSubmissionEvent {
    pub created_at: DateTime<Utc>,
    pub path: String,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_submission_completed_event)]
pub struct SubmissionEventUpdate {
    pub path: Option<String>,
}

// ── md_ticket ─────────────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_ticket)]
#[diesel(belongs_to(User, foreign_key = created_by_id))] // md_ticket keeps created_by_id
pub struct Ticket {
    pub id: i64,
    pub created_at: DateTime<Utc>,
    pub token: String,
    pub full_token: String,
    pub irods_tickets: Option<String>,
    pub guid: Uuid,
    pub n_submissions: i32,
    pub created_by_id: i64,
    pub used_for_upload: bool,
    pub irods_creation_error: bool,
    pub ticket_type: String,
    pub no_files_found: bool,
    pub finished_generating: bool,
    pub orcid: Option<String>,
    pub upload_notification_sent: bool,
    pub processing_complete: bool,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_ticket)]
pub struct NewTicket {
    pub created_at: DateTime<Utc>,
    pub token: String,
    pub full_token: String,
    pub irods_tickets: Option<String>,
    pub guid: Uuid,
    pub n_submissions: i32,
    pub created_by_id: i64,
    pub used_for_upload: bool,
    pub irods_creation_error: bool,
    pub ticket_type: String,
    pub no_files_found: bool,
    pub finished_generating: bool,
    pub orcid: Option<String>,
    pub upload_notification_sent: bool,
    pub processing_complete: bool,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_ticket)]
pub struct TicketUpdate {
    pub token: Option<String>,
    pub full_token: Option<String>,
    pub irods_tickets: Option<Option<String>>,
    pub n_submissions: Option<i32>,
    pub used_for_upload: Option<bool>,
    pub irods_creation_error: Option<bool>,
    pub ticket_type: Option<String>,
    pub no_files_found: Option<bool>,
    pub finished_generating: Option<bool>,
    pub orcid: Option<Option<String>>,
    pub upload_notification_sent: Option<bool>,
    pub processing_complete: Option<bool>,
}

// ── md_uniprot ────────────────────────────────────────────────────────────────

#[derive(
    Debug, Queryable, Selectable, Identifiable, Serialize, Deserialize, ToSchema,
)]
#[diesel(table_name = md_uniprot)]
pub struct Uniprot {
    pub id: i64,
    pub uniprot_id: String,
    pub name: String,
    pub amino_length: i32,
    pub sequence: String,
    /// UniProt's entry, raw
    pub response: Option<serde_json::Value>,
    pub entry_version: Option<i32>,
    pub fetched_at: Option<DateTime<Utc>>,
}

/// `upsert_uniprot` keeps the stored response when these are `None`.
#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_uniprot)]
pub struct NewUniprot {
    pub uniprot_id: String,
    pub name: String,
    pub amino_length: i32,
    pub sequence: String,
    pub response: Option<serde_json::Value>,
    pub entry_version: Option<i32>,
    pub fetched_at: Option<DateTime<Utc>>,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_uniprot)]
pub struct UniprotUpdate {
    pub uniprot_id: Option<String>,
    pub name: Option<String>,
    pub amino_length: Option<i32>,
    pub sequence: Option<String>,
}

// ── md_upload_instance ────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_upload_instance)]
#[diesel(belongs_to(Simulation))]
#[diesel(belongs_to(User))]
#[diesel(belongs_to(Ticket))]
pub struct UploadInstance {
    pub id: i64,
    pub created_on: DateTime<Utc>,
    pub simulation_id: Option<i64>,
    pub user_id: Option<i64>,
    pub successful: Option<bool>,
    pub lead_contributor_orcid: String,
    pub filenames: Option<String>,
    pub ticket_id: Option<i64>,
    pub landing_id: Option<String>,
    /// An administrator's record that this landing will never be reprocessed.
    /// Read here, never written: NewUploadInstance deliberately omits it so
    /// Postgres supplies false, which is what the column's db_default is for.
    pub is_abandoned: bool,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_upload_instance)]
pub struct NewUploadInstance {
    pub created_on: DateTime<Utc>,
    pub simulation_id: Option<i64>,
    pub user_id: Option<i64>,
    pub successful: Option<bool>,
    pub lead_contributor_orcid: String,
    pub filenames: Option<String>,
    pub ticket_id: Option<i64>,
    pub landing_id: Option<String>,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_upload_instance)]
pub struct UploadInstanceUpdate {
    pub simulation_id: Option<Option<i64>>,
    pub user_id: Option<Option<i64>>,
    pub successful: Option<Option<bool>>,
    pub lead_contributor_orcid: Option<String>,
    pub filenames: Option<Option<String>>,
    pub ticket_id: Option<Option<i64>>,
    pub landing_id: Option<Option<String>>,
}

// ── md_upload_instance_message ────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_upload_instance_message)]
#[diesel(belongs_to(UploadInstance, foreign_key = simulation_upload_id))]
pub struct UploadMessage {
    pub id: i64,
    pub timestamp: DateTime<Utc>,
    pub message: String,
    pub simulation_upload_id: i64,
    pub is_error: bool,
    pub is_warning: bool,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_upload_instance_message)]
pub struct NewUploadMessage {
    pub timestamp: DateTime<Utc>,
    pub message: String,
    pub simulation_upload_id: i64,
    pub is_error: bool,
    pub is_warning: bool,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_upload_instance_message)]
pub struct UploadMessageUpdate {
    pub message: Option<String>,
    pub is_error: Option<bool>,
    pub is_warning: Option<bool>,
}

// ── md_uploaded_file ──────────────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = md_uploaded_file)]
#[diesel(belongs_to(Simulation))]
pub struct UploadedFile {
    pub id: i64,
    pub filename: String,
    pub file_type: String,
    pub simulation_id: i64,
    pub description: Option<String>,
    pub local_file_path: String,
    pub file_size_bytes: Option<i64>,
    pub md5_hash: Option<String>,
    pub is_primary: bool,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_uploaded_file)]
pub struct NewUploadedFile {
    pub filename: String,
    pub file_type: String,
    pub simulation_id: i64,
    pub description: Option<String>,
    pub local_file_path: String,
    pub file_size_bytes: Option<i64>,
    pub md5_hash: Option<String>,
    pub is_primary: bool,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_uploaded_file)]
pub struct UploadedFileUpdate {
    pub filename: Option<String>,
    pub file_type: Option<String>,
    pub simulation_id: Option<i64>,
    pub description: Option<Option<String>>,
    pub local_file_path: Option<String>,
    pub file_size_bytes: Option<Option<i64>>,
    pub md5_hash: Option<Option<String>>,
    pub is_primary: Option<bool>,
}

// ── md_user ───────────────────────────────────────────────────────────────────

#[derive(
    Debug, Queryable, Selectable, Identifiable, Serialize, Deserialize, ToSchema,
)]
#[diesel(table_name = md_user)]
pub struct User {
    pub id: i64,
    pub password: String,
    pub last_login: Option<DateTime<Utc>>,
    pub is_superuser: bool,
    pub username: String,
    pub is_staff: bool,
    pub date_joined: DateTime<Utc>,
    pub first_name: String,
    pub last_name: String,
    pub registered: bool,
    pub email: String,
    pub institution: Option<String>,
    pub is_active: bool,
    pub can_contribute: bool,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = md_user)]
pub struct NewUser {
    pub password: String,
    pub is_superuser: bool,
    pub username: String,
    pub is_staff: bool,
    pub date_joined: DateTime<Utc>,
    pub first_name: String,
    pub last_name: String,
    pub registered: bool,
    pub email: String,
    pub institution: Option<String>,
    pub is_active: bool,
    pub can_contribute: bool,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = md_user)]
pub struct UserUpdate {
    pub password: Option<String>,
    pub is_superuser: Option<bool>,
    pub username: Option<String>,
    pub is_staff: Option<bool>,
    pub first_name: Option<String>,
    pub last_name: Option<String>,
    pub registered: Option<bool>,
    pub email: Option<String>,
    pub institution: Option<Option<String>>,
    pub is_active: Option<bool>,
    pub can_contribute: Option<bool>,
}

// ── socialaccount_socialaccount ────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = socialaccount_socialaccount)]
#[diesel(belongs_to(User))]
pub struct SocialAccount {
    pub id: i32,
    pub provider: String,
    pub uid: String,
    pub last_login: DateTime<Utc>,
    pub date_joined: DateTime<Utc>,
    pub extra_data: serde_json::Value,
    pub user_id: i64,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = socialaccount_socialaccount)]
pub struct NewSocialAccount {
    pub provider: String,
    pub uid: String,
    pub last_login: DateTime<Utc>,
    pub date_joined: DateTime<Utc>,
    pub extra_data: serde_json::Value,
    pub user_id: i64,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = socialaccount_socialaccount)]
pub struct SocialAccountUpdate {
    pub provider: Option<String>,
    pub uid: Option<String>,
    pub last_login: Option<DateTime<Utc>>,
    pub date_joined: Option<DateTime<Utc>>,
    pub extra_data: Option<serde_json::Value>,
    pub user_id: Option<i64>,
}

// ── socialaccount_socialapp ────────────────────────────────────────────────────

#[derive(
    Debug, Queryable, Selectable, Identifiable, Serialize, Deserialize, ToSchema,
)]
#[diesel(table_name = socialaccount_socialapp)]
pub struct SocialApp {
    pub id: i32,
    pub provider: String,
    pub name: String,
    pub client_id: String,
    pub secret: String,
    pub key: String,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = socialaccount_socialapp)]
pub struct NewSocialApp {
    pub provider: String,
    pub name: String,
    pub client_id: String,
    pub secret: String,
    pub key: String,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = socialaccount_socialapp)]
pub struct SocialAppUpdate {
    pub provider: Option<String>,
    pub name: Option<String>,
    pub client_id: Option<String>,
    pub secret: Option<String>,
    pub key: Option<String>,
}

// ── socialaccount_socialapp_sites ──────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = socialaccount_socialapp_sites)]
#[diesel(belongs_to(SocialApp, foreign_key = socialapp_id))]
pub struct SocialAppSite {
    pub id: i64,
    pub socialapp_id: i32,
    pub site_id: i32,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = socialaccount_socialapp_sites)]
pub struct NewSocialAppSite {
    pub socialapp_id: i32,
    pub site_id: i32,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = socialaccount_socialapp_sites)]
pub struct SocialAppSiteUpdate {
    pub socialapp_id: Option<i32>,
    pub site_id: Option<i32>,
}

// ── socialaccount_socialtoken ──────────────────────────────────────────────────

#[derive(
    Debug,
    Queryable,
    Selectable,
    Identifiable,
    Associations,
    Serialize,
    Deserialize,
    ToSchema,
)]
#[diesel(table_name = socialaccount_socialtoken)]
#[diesel(belongs_to(SocialAccount, foreign_key = account_id))]
#[diesel(belongs_to(SocialApp, foreign_key = app_id))]
pub struct SocialToken {
    pub id: i32,
    pub token: String,
    pub token_secret: String,
    pub expires_at: Option<DateTime<Utc>>,
    pub account_id: i32,
    pub app_id: Option<i32>,
}

#[derive(Debug, Insertable, Deserialize)]
#[diesel(table_name = socialaccount_socialtoken)]
pub struct NewSocialToken {
    pub token: String,
    pub token_secret: String,
    pub expires_at: Option<DateTime<Utc>>,
    pub account_id: i32,
    pub app_id: Option<i32>,
}

#[derive(Debug, AsChangeset, Default, Deserialize)]
#[diesel(table_name = socialaccount_socialtoken)]
pub struct SocialTokenUpdate {
    pub token: Option<String>,
    pub token_secret: Option<String>,
    pub expires_at: Option<Option<DateTime<Utc>>>,
    pub account_id: Option<i32>,
    pub app_id: Option<Option<i32>>,
}
