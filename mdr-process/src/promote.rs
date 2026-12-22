//! `mdr-process promote`: publish a staging simulation on production
//! (MD-Repo/mdrepo-agent#138).
//!
//! Staging and production are separate databases whose simulation ids
//! collide, so a promoted simulation takes a new production id. Its rows are
//! read from staging and written to production under that id: the
//! simulation's own rows (files, replicates, chains, ligands, solutes, links,
//! RMSD/RMSF, its creator and publication links) are inserted new, and the
//! shared rows they point at (software, PDB entry, polymers and their UniProt
//! references, creators, publications) are found on production by their
//! natural key, through the same `ops::` lookups an import uses, and inserted
//! only when production has none.
//!
//! Left behind on purpose: the staging iRODS download ticket (it names the
//! staging path), the upload ticket (agent imports have none, and promote
//! refuses one that does), the contributor (always `mdrepo_admin` on
//! production) and everything staging's users did with the simulation (carts,
//! favorites, downloads, collections, upload instances).
//!
//! ## Resuming
//!
//! A promotion is several steps against several systems, and any of them can
//! fail half way (an iRODS connection drop, mdrepo-agent#245). Nothing records
//! progress on the side: each step tells from the systems themselves whether
//! it has run. For the rows, that is a production simulation with the staging
//! one's `unique_file_hash_string` (unique in both databases) and the same
//! `creation_date` and `alias`, which promote copies verbatim. Production rows
//! are written in one transaction, so they are either all there or none are.

use crate::{
    import::ADMIN_USERNAME, promote_files, ticket::dsn_for, types::PromoteArgs,
};
use anyhow::{Context, Result, anyhow, bail};
use diesel::{connection::Connection, pg::PgConnection, prelude::*};
use dotenvy::dotenv;
use log::{info, warn};
use mdr_db::{
    models::*,
    ops,
    schema::{md_creator, md_simulation_creator},
};
use serde::Serialize;
use std::{
    collections::HashMap,
    env,
    path::{Path, PathBuf},
};
use which::which;

use crate::types::Server;

/// Every md_simulation column, and what promote does with it. A test checks
/// the schema fixture's columns are all here, so a column added in Django
/// has to be decided on.
pub const SIMULATION_COLUMNS: &[&str] = &[
    // Copied as they are
    "alias",
    "creation_date",
    "description",
    "duration",
    "forcefield",
    "forcefield_comments",
    "integration_timestep_fs",
    "is_coarse_grained",
    "is_embargoed",
    "num_replicates",
    "protonation_method",
    "run_commands",
    "sampling_frequency",
    "sampling_frequency_ps",
    "short_description",
    "temperature",
    "unique_file_hash_string",
    "water_density",
    "water_type",
    // Production's own: a new id, production's software, PDB entry and
    // mdrepo_admin; public with --public, after the file steps
    "id",
    "software_id",
    "pdb_id",
    "contributor_id",
    "is_public",
    // Required of a promoted simulation (StagingRows::check), so always
    // true or false on production
    "is_agent_imported",
    "is_placeholder",
    "is_deprecated",
    // Not copied: staging's download ticket, the upload ticket, a staging
    // id, and staging's record of the promotion itself
    "irods_ticket",
    "irods_ticket_expires_at",
    "md_repo_ticket_id",
    "superseding_simulation_id",
    "promoted_to_production_id",
];

// --------------------------------------------------
/// One promoted simulation, as printed for the agent (`--json`)
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Promoted {
    pub staging_id: i64,
    pub production_id: i64,
    /// What this run did: `promoted`; `resumed` (it finished what an earlier
    /// run started); `already` (promoted before, nothing to do); or with
    /// `--dry-run`, `planned` (`production_id` is 0) or `resumable` (an
    /// earlier run started it)
    pub status: String,
}

impl Promoted {
    fn new(staging_id: i64, production_id: i64, status: &str) -> Self {
        Promoted {
            staging_id,
            production_id,
            status: status.to_string(),
        }
    }
}

// --------------------------------------------------
pub fn promote(args: &PromoteArgs) -> Result<Vec<Promoted>> {
    dotenv().ok();
    let script_dir = args.script_dir.clone().unwrap_or(PathBuf::from(
        env::var("SCRIPT_DIR").map_err(|e| anyhow!("SCRIPT_DIR: {e}"))?,
    ));
    let uv = which("uv").map_err(|e| anyhow!("Failed to find uv ({e})"))?;
    let work_dir = args.work_dir.clone().unwrap_or_else(env::temp_dir);
    let mut staging = connect(&Server::Staging)?;
    let mut production = connect(&Server::Production)?;

    let mut done = vec![];
    for &staging_id in &args.simulation_ids {
        let one = promote_one(
            &mut staging,
            &mut production,
            &script_dir,
            &uv,
            &work_dir,
            staging_id,
            args,
        )
        .with_context(|| format!("promoting {}", slug(staging_id)))?;
        done.push(one);
    }
    Ok(done)
}

/// Promote one staging simulation, or finish an earlier run's promotion of
/// it: rows, iRODS collection, previews, mmCIFs, then the mark on staging
/// that says it is done
fn promote_one(
    staging: &mut PgConnection,
    production: &mut PgConnection,
    script_dir: &Path,
    uv: &Path,
    work_dir: &Path,
    staging_id: i64,
    args: &PromoteArgs,
) -> Result<Promoted> {
    let old = slug(staging_id);
    let rows = StagingRows::load(staging, staging_id)?;

    // Done already: the mark is the last thing a promotion writes
    match ops::get_promoted_to(staging, staging_id) {
        Ok(Some(id)) => {
            ops::get_simulation(production, id).with_context(|| {
                format!(
                    "{old} is marked promoted to {}, which production lacks",
                    slug(id)
                )
            })?;
            info!("{old}: promoted to {} already", slug(id));
            return Ok(Promoted::new(staging_id, id, "already"));
        }
        Ok(None) => {}
        // Before md-repo-app 0316 is deployed on staging there is no mark:
        // a dry run can still look, a real run cannot finish
        Err(e) if args.dry_run => {
            warn!("{old}: cannot read the promoted-to mark ({e})")
        }
        Err(e) => {
            return Err(anyhow!(e)).context(
                "staging has no md_simulation.promoted_to_production_id (md-repo-app 0316)",
            );
        }
    }
    rows.check()?;

    // Rows
    let (new_id, mut status) = match find_promoted(production, &rows.sim)? {
        Some(id) => {
            info!("{old}: production {} has its rows already", slug(id));
            (id, "resumed")
        }
        None if args.dry_run => {
            info!("{old}: would copy {}", rows.summary());
            // No production id yet: the file steps below check staging's
            // side under a stand-in id
            (0, "planned")
        }
        None => {
            let id = copy_rows(production, &rows)?;
            info!("{old}: copied {} to {}", rows.summary(), slug(id));
            (id, "promoted")
        }
    };

    // Related group
    if new_id != 0 {
        copy_group(staging, production, staging_id, new_id, args.dry_run)?;
    }

    // Files
    let irods = promote_files::move_irods(staging_id, new_id, args.dry_run)?;
    promote_files::move_previews(script_dir, uv, staging_id, new_id, args.dry_run)?;
    if irods == promote_files::Step::Planned {
        // Not moved: check staging's mmCIFs would rewrite
        promote_files::rewrite_mmcifs(
            None,
            None,
            &promote_files::mmcifs(&rows.processed_files),
            &promote_files::irods_collection("staging", staging_id),
            work_dir,
            staging_id,
            new_id,
            true,
        )?;
    } else {
        let files = ops::list_processed_files(
            production,
            None,
            Some(new_id),
            true,
            None,
            None,
        )?
        .1;
        promote_files::rewrite_mmcifs(
            Some(production),
            Some((script_dir, uv)),
            &promote_files::mmcifs(&files),
            &promote_files::irods_collection("prod", new_id),
            work_dir,
            staging_id,
            new_id,
            args.dry_run,
        )?;
    }

    // Public only now that its files are in place, so a run that stops
    // before this leaves nothing public with files missing; a rerun with
    // --public gets here too
    if args.public && !args.dry_run {
        publish(production, new_id)?;
        info!("{old}: made {} public", slug(new_id));
    }

    // Done: mark staging
    if args.dry_run {
        status = if new_id == 0 { "planned" } else { "resumable" };
    } else {
        ops::set_promoted_to(staging, staging_id, new_id)?;
        info!("{old}: marked promoted to {}", slug(new_id));
    }
    Ok(Promoted::new(staging_id, new_id, status))
}

// --------------------------------------------------
fn connect(server: &Server) -> Result<PgConnection> {
    let key = dsn_for(server);
    let url = env::var(key).map_err(|e| anyhow!("{key}: {e}"))?;
    mdr_db::connect(&url).with_context(|| format!("connecting to {server} ({key})"))
}

// --------------------------------------------------
/// `MDR00004934` for 4934
pub fn slug(id: i64) -> String {
    format!("MDR{id:08}")
}

// --------------------------------------------------
/// Parse a simulation id given as `4934` or `MDR00004934`
pub fn parse_simulation_id(s: &str) -> Result<i64, String> {
    let digits = s
        .strip_prefix("MDR")
        .or_else(|| s.strip_prefix("mdr"))
        .unwrap_or(s);
    match digits.parse::<i64>() {
        Ok(n) if n > 0 => Ok(n),
        _ => Err(format!(
            "'{s}' is not a simulation id (e.g. 4934 or MDR00004934)"
        )),
    }
}

// --------------------------------------------------
/// Everything promote copies for one staging simulation, read before
/// anything is written
#[derive(Debug)]
pub struct StagingRows {
    pub sim: Simulation,
    pub software: Option<Software>,
    pub pdb: Option<Pdb>,
    pub uploaded_files: Vec<UploadedFile>,
    pub processed_files: Vec<ProcessedFile>,
    pub replicates: Vec<Replicate>,
    pub solutes: Vec<Solute>,
    pub external_links: Vec<ExternalLink>,
    pub rmsd_rmsf: Option<SimulationRmsdRmsf>,
    pub chains: Vec<StagingChain>,
    pub ligands: Vec<Ligand>,
    /// In rank order
    pub creators: Vec<(i32, Creator)>,
    pub pubs: Vec<Pub>,
}

/// A chain, its polymer and the polymer's UniProt references
#[derive(Debug)]
pub struct StagingChain {
    pub chain: Chain,
    pub polymer: Polymer,
    pub references: Vec<(PolymerUniprot, Uniprot)>,
}

impl StagingRows {
    pub fn load(conn: &mut PgConnection, sim_id: i64) -> Result<Self> {
        let sim = ops::get_simulation(conn, sim_id)
            .optional()?
            .ok_or_else(|| anyhow!("no such simulation"))?;
        let software = sim
            .software_id
            .map(|id| ops::get_software(conn, id))
            .transpose()?;
        let pdb = sim.pdb_id.map(|id| ops::get_pdb(conn, id)).transpose()?;

        // The list_* helpers give newest first; copy in the order written
        let mut uploaded_files =
            ops::list_uploaded_files(conn, None, Some(sim_id), true, None, None)?.1;
        uploaded_files.sort_by_key(|r| r.id);
        let mut processed_files =
            ops::list_processed_files(conn, None, Some(sim_id), true, None, None)?.1;
        processed_files.sort_by_key(|r| r.id);
        let mut replicates =
            ops::list_replicates(conn, None, Some(sim_id), true, None, None)?.1;
        replicates.sort_by_key(|r| r.id);
        let mut solutes =
            ops::list_solutes(conn, None, Some(sim_id), true, None, None)?.1;
        solutes.sort_by_key(|r| r.id);
        let mut external_links =
            ops::list_external_links(conn, None, Some(sim_id), true, None, None)?.1;
        external_links.sort_by_key(|r| r.id);
        let mut ligands =
            ops::list_ligands(conn, None, Some(sim_id), true, None, None)?.1;
        ligands.sort_by_key(|r| r.id);
        let rmsd_rmsf = ops::get_simulation_rmsd_rmsf(conn, sim_id)?;

        let mut chains = vec![];
        for chain in ops::list_chains_for_simulation(conn, sim_id)? {
            let polymer = ops::get_polymer(conn, chain.polymer_id)?;
            let mut references = vec![];
            for r in ops::list_polymer_uniprots(conn, polymer.id)? {
                let uniprot = ops::get_uniprot(conn, r.uniprot_id)?;
                references.push((r, uniprot));
            }
            chains.push(StagingChain {
                chain,
                polymer,
                references,
            });
        }

        let links: Vec<SimulationCreator> = md_simulation_creator::table
            .filter(md_simulation_creator::simulation_id.eq(sim_id))
            .order((
                md_simulation_creator::rank.asc(),
                md_simulation_creator::creator_id.asc(),
            ))
            .select(SimulationCreator::as_select())
            .load(conn)?;
        let mut creators = vec![];
        for link in links {
            let creator = md_creator::table
                .find(link.creator_id)
                .select(Creator::as_select())
                .first(conn)?;
            creators.push((link.rank, creator));
        }

        let mut sim_pubs =
            ops::list_simulation_pubs(conn, Some(sim_id), None, true, None, None)?.1;
        sim_pubs.sort_by_key(|r| r.id);
        let pubs = sim_pubs
            .iter()
            .map(|r| ops::get_pub(conn, r.pub_id))
            .collect::<QueryResult<Vec<_>>>()?;

        Ok(StagingRows {
            sim,
            software,
            pdb,
            uploaded_files,
            processed_files,
            replicates,
            solutes,
            external_links,
            rmsd_rmsf,
            chains,
            ligands,
            creators,
            pubs,
        })
    }

    /// Refuse what promote must not copy: a simulation that is not a
    /// finished agent import standing on its own
    pub fn check(&self) -> Result<()> {
        let s = &self.sim;
        let slug = slug(s.id);
        if !s.is_agent_imported {
            bail!("{slug} is not an agent import; promote copies only those");
        }
        if let Some(t) = s.md_repo_ticket_id {
            bail!("{slug} belongs to upload ticket {t}; promote copies no tickets");
        }
        if s.is_placeholder {
            bail!("{slug} is a placeholder: its files were never verified");
        }
        if s.is_deprecated {
            bail!("{slug} is deprecated");
        }
        if let Some(by) = s.superseding_simulation_id {
            bail!(
                "{slug} is superseded by {}; promote that one",
                self::slug(by.into())
            );
        }
        if s.unique_file_hash_string.is_none() {
            bail!(
                "{slug} has no unique_file_hash_string, so a rerun could not find it"
            );
        }
        let prefix = file_prefix(s.id);
        for path in self
            .uploaded_files
            .iter()
            .map(|f| &f.local_file_path)
            .chain(self.processed_files.iter().map(|f| &f.local_file_path))
        {
            if !path.starts_with(&prefix) {
                bail!("{slug}: file path '{path}' does not start with '{prefix}'");
            }
        }
        Ok(())
    }

    pub fn summary(&self) -> String {
        format!(
            "{} uploaded and {} processed files, {} replicates, {} chains, \
             {} ligands, {} solutes, {} links, {} creators, {} publications",
            self.uploaded_files.len(),
            self.processed_files.len(),
            self.replicates.len(),
            self.chains.len(),
            self.ligands.len(),
            self.solutes.len(),
            self.external_links.len(),
            self.creators.len(),
            self.pubs.len(),
        )
    }
}

// --------------------------------------------------
/// `MDR00004934/`: how every file path of simulation 4934 starts
fn file_prefix(id: i64) -> String {
    format!("{}/", slug(id))
}

/// A file path moved from one simulation's directory to another's
pub fn rewrite_path(path: &str, from: i64, to: i64) -> Result<String> {
    path.strip_prefix(&file_prefix(from))
        .map(|rest| format!("{}{rest}", file_prefix(to)))
        .ok_or_else(|| anyhow!("'{path}' is not under {}", file_prefix(from)))
}

// --------------------------------------------------
/// The production simulation an earlier run of promote wrote for `staging`,
/// if there is one. A production simulation with the same files but another
/// `creation_date` or alias is not a promotion of it, and is an error: the
/// copy would collide with it on `unique_file_hash_string`.
pub fn find_promoted(
    prod: &mut PgConnection,
    staging: &Simulation,
) -> Result<Option<i64>> {
    match production_copy(prod, staging)? {
        None => Ok(None),
        Some((id, true)) => Ok(Some(id)),
        Some((id, false)) => bail!(
            "production {} already has the files of staging {} but is not a \
             promotion of it (its creation date or alias differs)",
            slug(id),
            slug(staging.id)
        ),
    }
}

/// The production simulation with `staging`'s files, if there is one, and
/// whether it is a promotion of it (the same `creation_date` and alias)
fn production_copy(
    prod: &mut PgConnection,
    staging: &Simulation,
) -> Result<Option<(i64, bool)>> {
    let Some(hash) = &staging.unique_file_hash_string else {
        return Ok(None);
    };
    let Some(id) = ops::find_simulation_id_by_hash(prod, hash)? else {
        return Ok(None);
    };
    let found = ops::get_simulation(prod, id)?;
    let same =
        found.creation_date == staging.creation_date && found.alias == staging.alias;
    Ok(Some((id, same)))
}

// --------------------------------------------------
/// Write `rows` to production in one transaction, returning the new
/// simulation's id. The simulation is private: [`publish`] makes it public
/// once its files are in place.
pub fn copy_rows(prod: &mut PgConnection, rows: &StagingRows) -> Result<i64> {
    prod.transaction(|conn| copy_rows_in(conn, rows))
}

/// Make production `id` public, for `--public`, once everything else of its
/// promotion is done
pub fn publish(prod: &mut PgConnection, id: i64) -> Result<()> {
    ops::update_simulation(
        prod,
        id,
        SimulationUpdate {
            is_public: Some(true),
            ..Default::default()
        },
    )?;
    Ok(())
}

fn copy_rows_in(conn: &mut PgConnection, rows: &StagingRows) -> Result<i64> {
    let s = &rows.sim;

    let contributor_id = ops::find_user_id_by_username(conn, ADMIN_USERNAME)?
        .ok_or_else(|| {
            anyhow!("Admin user '{ADMIN_USERNAME}' not found on production")
        })?;

    let software_id = rows
        .software
        .as_ref()
        .map(|sw| {
            ops::upsert_software(
                conn,
                NewSoftware {
                    name: sw.name.clone(),
                    version: sw.version.clone(),
                },
            )
            .map(|r| r.id)
        })
        .transpose()?;

    let pdb_id = rows
        .pdb
        .as_ref()
        .map(|p| find_or_insert_pdb(conn, p))
        .transpose()?;

    let sim = ops::insert_simulation(
        conn,
        NewSimulation {
            description: s.description.clone(),
            short_description: s.short_description.clone(),
            run_commands: s.run_commands.clone(),
            water_type: s.water_type.clone(),
            water_density: s.water_density,
            duration: s.duration,
            sampling_frequency: s.sampling_frequency,
            sampling_frequency_ps: s.sampling_frequency_ps,
            integration_timestep_fs: s.integration_timestep_fs,
            creation_date: s.creation_date,
            software_id,
            contributor_id: Some(contributor_id),
            unique_file_hash_string: s.unique_file_hash_string.clone(),
            forcefield: s.forcefield.clone(),
            forcefield_comments: s.forcefield_comments.clone(),
            temperature: s.temperature,
            is_placeholder: false,
            is_deprecated: false,
            // Public only once the files are in place (publish)
            is_public: false,
            protonation_method: s.protonation_method.clone(),
            alias: s.alias.clone(),
            pdb_id,
            is_embargoed: s.is_embargoed,
            is_coarse_grained: s.is_coarse_grained,
            num_replicates: s.num_replicates,
            irods_ticket: None,
            superseding_simulation_id: None,
            md_repo_ticket_id: None,
            is_agent_imported: true,
        },
    )?;
    let new_id = sim.id;

    for f in &rows.uploaded_files {
        ops::insert_uploaded_file(
            conn,
            NewUploadedFile {
                filename: f.filename.clone(),
                file_type: f.file_type.clone(),
                simulation_id: new_id,
                description: f.description.clone(),
                local_file_path: rewrite_path(&f.local_file_path, s.id, new_id)?,
                file_size_bytes: f.file_size_bytes,
                md5_hash: f.md5_hash.clone(),
                is_primary: f.is_primary,
            },
        )?;
    }
    for f in &rows.processed_files {
        ops::insert_processed_file(
            conn,
            NewProcessedFile {
                file_type: f.file_type.clone(),
                local_file_path: rewrite_path(&f.local_file_path, s.id, new_id)?,
                filename: f.filename.clone(),
                simulation_id: new_id,
                file_size_bytes: f.file_size_bytes,
                description: f.description.clone(),
                md5_hash: f.md5_hash.clone(),
            },
        )?;
    }
    for r in &rows.replicates {
        ops::insert_replicate(
            conn,
            NewReplicate {
                trajectory_file_name: r.trajectory_file_name.clone(),
                simulation_id: new_id,
            },
        )?;
    }
    for r in &rows.solutes {
        ops::insert_solute(
            conn,
            NewSolute {
                name: r.name.clone(),
                concentration: r.concentration,
                simulation_id: new_id,
            },
        )?;
    }
    for r in &rows.external_links {
        ops::insert_external_link(
            conn,
            NewExternalLink {
                url: r.url.clone(),
                label: r.label.clone(),
                simulation_id: new_id,
            },
        )?;
    }
    if let Some(r) = &rows.rmsd_rmsf {
        ops::upsert_simulation_rmsd_rmsf(
            conn,
            &SimulationRmsdRmsf {
                simulation_id: new_id,
                ..r.clone()
            },
        )?;
    }

    // Chains, then the ligands that point at them (a polymer ligand names
    // its chain)
    let mut chain_ids: HashMap<i64, i64> = HashMap::new();
    for c in &rows.chains {
        let polymer_id = copy_polymer(conn, c)?;
        let ch = &c.chain;
        let new_chain = ops::insert_chain(
            conn,
            NewChain {
                chain_order: ch.chain_order,
                chain_label: ch.chain_label.clone(),
                source: ch.source.clone(),
                first_residue: ch.first_residue,
                last_residue: ch.last_residue,
                n_terminal_cap: ch.n_terminal_cap.clone(),
                c_terminal_cap: ch.c_terminal_cap.clone(),
                simulation_id: new_id,
                polymer_id,
            },
        )?;
        chain_ids.insert(ch.id, new_chain.id);
    }
    for l in &rows.ligands {
        let chain_id = l
            .chain_id
            .map(|old| {
                chain_ids.get(&old).copied().ok_or_else(|| {
                    anyhow!("ligand {} names chain {old}, not this simulation's", l.id)
                })
            })
            .transpose()?;
        let new = ops::insert_ligand(
            conn,
            NewLigand {
                name: l.name.clone(),
                smiles: l.smiles.clone(),
                inchi: l.inchi.clone(),
                inchikey: l.inchikey.clone(),
                declared_identity: l.declared_identity.clone(),
                identity_software: l.identity_software.clone(),
                simulation_id: new_id,
                chain_id,
            },
        )?;
        if l.num_copies.is_some() {
            ops::set_ligand_num_copies(conn, new.id, l.num_copies)?;
        }
    }

    for (rank, c) in &rows.creators {
        let creator_id = ops::upsert_creator(
            conn,
            NewCreator {
                name: c.name.clone(),
                orcid: c.orcid.clone(),
                email: c.email.clone(),
                institution: c.institution.clone(),
            },
        )?;
        ops::upsert_simulation_creator(
            conn,
            NewSimulationCreator {
                simulation_id: new_id,
                creator_id,
                rank: *rank,
            },
        )?;
    }

    for p in &rows.pubs {
        let pub_id = find_or_insert_pub(conn, p)?;
        if ops::find_simulation_pub_id(conn, new_id, pub_id)?.is_none() {
            ops::insert_simulation_pub(
                conn,
                NewSimulationPub {
                    simulation_id: new_id,
                    pub_id,
                },
            )?;
        }
    }

    Ok(new_id)
}

// --------------------------------------------------
/// Put production `new_id` in the production group matching staging
/// `staging_id`'s related group (#157). That is the group of a groupmate
/// promoted before it (found through staging's promoted-to marks, or, for a
/// groupmate whose promotion stopped before its mark, through its rows on
/// production, as [`find_promoted`] finds them), else the
/// group with the same topology MD5 where the staging group has one, else a
/// new group. A simulation already in a production group stays in it.
/// Returns the production group's id, if there is one.
pub fn copy_group(
    staging: &mut PgConnection,
    prod: &mut PgConnection,
    staging_id: i64,
    new_id: i64,
    dry_run: bool,
) -> Result<Option<i64>> {
    let Some(group) = ops::find_related_group(staging, staging_id)? else {
        return Ok(None);
    };
    if let Some(have) = ops::find_related_group(prod, new_id)? {
        return Ok(Some(have.id));
    }

    let mut target = None;
    for mate in ops::list_related_simulation_ids(staging, group.id)? {
        if mate == staging_id {
            continue;
        }
        let promoted = match ops::get_promoted_to(staging, mate)? {
            Some(id) => Some(id),
            // Its promotion may have stopped after its rows and group but
            // before its mark: its copy on production says where it went
            None => {
                match production_copy(prod, &ops::get_simulation(staging, mate)?)? {
                    Some((id, true)) => Some(id),
                    _ => None,
                }
            }
        };
        if let Some(promoted) = promoted
            && let Some(g) = ops::find_related_group(prod, promoted)?
        {
            target = Some(g.id);
            break;
        }
    }
    if target.is_none()
        && let Some(md5) = &group.topology_md5
    {
        target = ops::find_related_group_by_topology(prod, md5)?.map(|g| g.id);
    }

    let what = match target {
        Some(id) => format!("production group {id}"),
        None => "a new production group".to_string(),
    };
    if dry_run {
        info!(
            "{}: would join {what} (staging group {})",
            slug(staging_id),
            group.id
        );
        return Ok(target);
    }
    let group_id = prod.transaction(|conn| -> Result<i64> {
        let id = match target {
            Some(id) => id,
            None => {
                ops::insert_related_group(
                    conn,
                    NewRelatedGroup {
                        topology_md5: group.topology_md5.clone(),
                    },
                )?
                .id
            }
        };
        ops::add_related_simulation(
            conn,
            NewRelatedSimulation {
                group_id: id,
                simulation_id: new_id,
            },
        )?;
        Ok(id)
    })?;
    info!(
        "{}: joined {what} {group_id} (staging group {})",
        slug(staging_id),
        group.id
    );
    Ok(Some(group_id))
}

// --------------------------------------------------
/// Production's row for this PDB entry, inserting staging's if it has none.
/// An existing row is left as it is.
fn find_or_insert_pdb(conn: &mut PgConnection, p: &Pdb) -> Result<i64> {
    if let Some(id) = ops::find_pdb_id_by_code(conn, &p.pdb_id)? {
        return Ok(id);
    }
    Ok(ops::insert_pdb(
        conn,
        NewPdb {
            pdb_id: p.pdb_id.clone(),
            classification: p.classification.clone(),
            title: p.title.clone(),
            response: p.response.clone(),
            entities_response: p.entities_response.clone(),
            fetched_at: p.fetched_at,
        },
    )?
    .id)
}

/// Production's row for this UniProt entry, inserting staging's if it has
/// none. An existing row is left as it is.
fn find_or_insert_uniprot(conn: &mut PgConnection, u: &Uniprot) -> Result<i64> {
    if let Some(id) = ops::find_uniprot_id_by_accession(conn, &u.uniprot_id)? {
        return Ok(id);
    }
    Ok(ops::insert_uniprot(
        conn,
        NewUniprot {
            uniprot_id: u.uniprot_id.clone(),
            name: u.name.clone(),
            amino_length: u.amino_length,
            sequence: u.sequence.clone(),
            response: u.response.clone(),
            entry_version: u.entry_version,
            fetched_at: u.fetched_at,
        },
    )?
    .id)
}

/// Production's publication: by DOI when there is one (as the import does),
/// else by title, authors, journal, volume and year; staging's is inserted
/// when production has none
fn find_or_insert_pub(conn: &mut PgConnection, p: &Pub) -> Result<i64> {
    let new = NewPub {
        title: p.title.clone(),
        authors: p.authors.clone(),
        journal: p.journal.clone(),
        volume: p.volume,
        number: p.number.clone(),
        year: p.year,
        pages: p.pages.clone(),
        doi: p.doi.clone(),
    };
    if new.doi.is_some() {
        return Ok(ops::upsert_pub_by_doi(conn, new)?);
    }
    if let Some(id) = ops::find_pub_id_by_metadata(
        conn, &p.title, &p.authors, &p.journal, p.volume, p.year,
    )? {
        return Ok(id);
    }
    Ok(ops::insert_pub(conn, new)?.id)
}

/// Production's polymer for this chain, by type and residue hash. A polymer
/// production did not have, or had never looked up, gets staging's UniProt
/// references; one it had already looked up keeps its own, by the same
/// write-once rule as the import (`ops::set_polymer_reference`).
fn copy_polymer(conn: &mut PgConnection, c: &StagingChain) -> Result<i64> {
    let p = &c.polymer;
    let polymer_id = ops::find_or_insert_polymer(
        conn,
        &NewPolymer {
            polymer_type: p.polymer_type.clone(),
            sequence: p.sequence.clone(),
            residues: p.residues.clone(),
            residues_hash: p.residues_hash.clone(),
            num_residues: p.num_residues,
        },
    )?;
    if p.match_method.is_none() {
        return Ok(polymer_id);
    }
    let have = ops::get_polymer(conn, polymer_id)?.match_method;
    if have.is_some() {
        if have != p.match_method {
            warn!(
                "polymer {} keeps production's UniProt lookup ({:?}), not staging's ({:?})",
                p.residues_hash, have, p.match_method
            );
        }
        return Ok(polymer_id);
    }
    let mut hits = vec![];
    for (r, u) in &c.references {
        hits.push(PolymerReference {
            match_method: r.match_method.clone(),
            uniprot_id: find_or_insert_uniprot(conn, u)?,
            query_start: r.query_start,
            query_end: r.query_end,
            reference_start: r.reference_start,
            reference_end: r.reference_end,
            identity: r.identity,
        });
    }
    // Not looked up a moment ago and in this transaction, so this writes;
    // a concurrent lookup would have won, which is as good
    ops::set_polymer_reference(conn, polymer_id, &hits)?;
    Ok(polymer_id)
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_ids_with_and_without_the_prefix() {
        assert_eq!(parse_simulation_id("4934"), Ok(4934));
        assert_eq!(parse_simulation_id("MDR00004934"), Ok(4934));
        assert_eq!(parse_simulation_id("mdr00004934"), Ok(4934));
        assert!(parse_simulation_id("0").is_err());
        assert!(parse_simulation_id("MDR").is_err());
        assert!(parse_simulation_id("-3").is_err());
        assert!(parse_simulation_id("4934x").is_err());
    }

    #[test]
    fn slugs_are_eight_digits() {
        assert_eq!(slug(4934), "MDR00004934");
        assert_eq!(slug(108600), "MDR00108600");
    }

    #[test]
    fn rewrites_only_the_simulation_directory() {
        assert_eq!(
            rewrite_path("MDR00004934/processed/full.gro", 4934, 108600).unwrap(),
            "MDR00108600/processed/full.gro"
        );
        assert_eq!(
            rewrite_path("MDR00004934/original/MDR00004934.toml", 4934, 108600)
                .unwrap(),
            "MDR00108600/original/MDR00004934.toml"
        );
        assert!(rewrite_path("MDR00004935/processed/full.gro", 4934, 108600).is_err());
        assert!(rewrite_path("MDR000049340/x", 4934, 108600).is_err());
    }
}
