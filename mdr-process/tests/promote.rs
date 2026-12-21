//! Integration tests for `mdr_process::promote`: reading a staging
//! simulation's rows and writing them to production under a new id.
//!
//! Needs two Postgres databases loaded with `mdr-db/tests/fixtures/schema.sql`,
//! one standing in for staging (`TEST_DATABASE_URL`) and one for production
//! (`TEST_PROD_DATABASE_URL`). `mdr-process/tests/with-testdb.sh promote` sets
//! up both. Each test works in a rolled-back transaction on each, so nothing
//! is committed; the tests skip (and pass) when either variable is unset.
//!
//! The tests take a lock and run one at a time: each inserts `mdrepo_admin`,
//! whose username is unique, and two uncommitted inserts of it would wait on
//! each other.

use chrono::{TimeZone, Utc};
use diesel::{Connection as _, RunQueryDsl, pg::PgConnection, sql_query};
use mdr_db::{models::*, ops};
use mdr_process::promote::{self, StagingRows};
use std::sync::Mutex;

static ONE_AT_A_TIME: Mutex<()> = Mutex::new(());

fn rolled_back(var: &str) -> Option<PgConnection> {
    let url = std::env::var(var).ok()?;
    let mut conn =
        PgConnection::establish(&url).unwrap_or_else(|e| panic!("{var}: {e}"));
    conn.begin_test_transaction()
        .expect("begin test transaction");
    Some(conn)
}

/// (staging, production) connections, or skip the test
macro_rules! conns_or_skip {
    ($guard:ident, $stg:ident, $prod:ident) => {
        let $guard = ONE_AT_A_TIME.lock().unwrap_or_else(|e| e.into_inner());
        let (Some(mut stg_conn), Some(mut prod_conn)) = (
            rolled_back("TEST_DATABASE_URL"),
            rolled_back("TEST_PROD_DATABASE_URL"),
        ) else {
            eprintln!("skipping: TEST_DATABASE_URL or TEST_PROD_DATABASE_URL is unset");
            return;
        };
        let ($stg, $prod) = (&mut stg_conn, &mut prod_conn);
    };
}

// ── seeds ─────────────────────────────────────────────────────────────────────

fn seed_user(c: &mut PgConnection, username: &str) -> i64 {
    ops::insert_user(
        c,
        NewUser {
            password: "!".into(),
            is_superuser: false,
            username: username.into(),
            is_staff: false,
            date_joined: Utc::now(),
            first_name: "Test".into(),
            last_name: "User".into(),
            registered: true,
            email: format!("{username}@example.org"),
            institution: None,
            is_active: true,
            can_contribute: true,
        },
    )
    .expect("insert user")
    .id
}

fn seed_admin(c: &mut PgConnection) -> i64 {
    seed_user(c, "mdrepo_admin")
}

fn new_pdb(code: &str, title: &str) -> NewPdb {
    NewPdb {
        pdb_id: code.into(),
        classification: Some("HYDROLASE".into()),
        title: Some(title.into()),
        response: Some(serde_json::json!({"from": title})),
        entities_response: None,
        fetched_at: None,
    }
}

fn new_uniprot(accession: &str, name: &str) -> NewUniprot {
    NewUniprot {
        uniprot_id: accession.into(),
        name: name.into(),
        amino_length: 8,
        sequence: "MKVLAAGG".into(),
        response: None,
        entry_version: Some(3),
        fetched_at: None,
    }
}

fn new_polymer(key: &str) -> NewPolymer {
    NewPolymer {
        polymer_type: "protein".into(),
        sequence: "MKVLAAGG".into(),
        residues: ["MET", "LYS", "VAL", "LEU", "ALA", "ALA", "GLY", "GLY"]
            .map(String::from)
            .to_vec(),
        // Distinct per test; the CHECK wants 64 hex digits, not the hash
        // of these particular residues
        residues_hash: mdr_process::import::residues_hash(&[format!("test-{key}")]),
        num_residues: 8,
    }
}

fn reference(uniprot_id: i64) -> PolymerReference {
    PolymerReference {
        match_method: "aligned".into(),
        uniprot_id,
        query_start: 1,
        query_end: 8,
        reference_start: 1,
        reference_end: 8,
        identity: 100.0,
    }
}

fn new_pub(title: &str, doi: Option<&str>) -> NewPub {
    NewPub {
        title: title.into(),
        authors: "A. Author, B. Author".into(),
        journal: "J. Test".into(),
        volume: 7,
        number: Some("2".into()),
        year: 2025,
        pages: Some("1-10".into()),
        doi: doi.map(String::from),
    }
}

fn new_creator(name: &str, orcid: Option<&str>) -> NewCreator {
    NewCreator {
        name: Some(name.into()),
        orcid: orcid.map(String::from),
        email: None,
        institution: Some("Test University".into()),
    }
}

/// A staging simulation shaped like an agent import, with one of everything
/// promote copies: two files of each kind, a chain whose polymer has a
/// UniProt reference, a polymer ligand on that chain and a small-molecule
/// one, two creators, a publication with a DOI and one without
fn seed_staging(c: &mut PgConnection, key: &str) -> i64 {
    let owner = seed_user(c, &format!("stg-owner-{key}"));
    let software = ops::upsert_software(
        c,
        NewSoftware {
            name: "GROMACS".into(),
            version: Some(format!("2024-{key}")),
        },
    )
    .unwrap()
    .id;
    let pdb = ops::insert_pdb(c, new_pdb(&format!("{key}pd"), "from staging"))
        .unwrap()
        .id;

    let sim = ops::insert_simulation(
        c,
        NewSimulation {
            description: Some("a description".into()),
            short_description: format!("window {key}"),
            run_commands: Some("gmx mdrun".into()),
            water_type: Some("TIP3P".into()),
            water_density: Some(997.0),
            duration: Some(1.0),
            sampling_frequency: Some(0.01),
            sampling_frequency_ps: None,
            integration_timestep_fs: Some(2.0),
            creation_date: Utc.with_ymd_and_hms(2026, 12, 10, 20, 4, 47).unwrap(),
            software_id: Some(software),
            contributor_id: Some(owner),
            unique_file_hash_string: Some(format!("filehash-{key}")),
            forcefield: Some("CHARMM36m".into()),
            forcefield_comments: None,
            temperature: Some(300),
            is_placeholder: false,
            is_deprecated: false,
            is_public: false,
            protonation_method: None,
            alias: Some(format!("local-qipd/{key}")),
            pdb_id: Some(pdb),
            is_embargoed: false,
            is_coarse_grained: false,
            num_replicates: Some(1),
            irods_ticket: Some(format!("staging-ticket-{key}")),
            superseding_simulation_id: None,
            md_repo_ticket_id: None,
            is_agent_imported: true,
        },
    )
    .unwrap()
    .id;
    let dir = promote::slug(sim);

    for (name, kind, primary) in [
        ("mdrepo-metadata.toml", "Metadata", false),
        ("lam-00.gro", "Structure", true),
    ] {
        ops::insert_uploaded_file(
            c,
            NewUploadedFile {
                filename: name.into(),
                file_type: kind.into(),
                simulation_id: sim,
                description: None,
                local_file_path: format!("{dir}/original/{name}"),
                file_size_bytes: Some(100),
                md5_hash: Some(format!("{:032x}", name.len())),
                is_primary: primary,
            },
        )
        .unwrap();
    }
    for (name, kind) in [
        ("full.mmcif", "Processed mmCIF structure"),
        ("thumbnail.png", "Preview image"),
    ] {
        ops::insert_processed_file(
            c,
            NewProcessedFile {
                file_type: kind.into(),
                local_file_path: format!("{dir}/processed/{name}"),
                filename: name.into(),
                simulation_id: sim,
                file_size_bytes: Some(200),
                description: Some("processed".into()),
                md5_hash: Some(format!("{:032x}", 1000 + name.len())),
            },
        )
        .unwrap();
    }
    ops::insert_replicate(
        c,
        NewReplicate {
            trajectory_file_name: "lam-00.xtc".into(),
            simulation_id: sim,
        },
    )
    .unwrap();
    ops::insert_solute(
        c,
        NewSolute {
            name: "Na+".into(),
            concentration: 0.15,
            simulation_id: sim,
        },
    )
    .unwrap();
    ops::insert_external_link(
        c,
        NewExternalLink {
            url: format!("https://example.org/{key}"),
            label: Some("data".into()),
            simulation_id: sim,
        },
    )
    .unwrap();
    ops::upsert_simulation_rmsd_rmsf(
        c,
        &SimulationRmsdRmsf {
            simulation_id: sim,
            rmsd_values: vec![0.0, 0.1],
            rmsf_values: vec![0.2],
            chain_labels: Some(vec!["A".into()]),
            residue_numbers: Some(vec![1]),
            insertion_codes: Some(vec!["".into()]),
            residue_names: Some(vec!["MET".into()]),
        },
    )
    .unwrap();

    let polymer = ops::find_or_insert_polymer(c, &new_polymer(key)).unwrap();
    let uniprot =
        ops::insert_uniprot(c, new_uniprot(&format!("P{key}"), "from staging"))
            .unwrap()
            .id;
    assert!(ops::set_polymer_reference(c, polymer, &[reference(uniprot)]).unwrap());
    let chain = ops::insert_chain(
        c,
        NewChain {
            chain_order: 1,
            chain_label: "A".into(),
            source: "structure".into(),
            first_residue: Some(1),
            last_residue: Some(8),
            n_terminal_cap: None,
            c_terminal_cap: Some("NME".into()),
            simulation_id: sim,
            polymer_id: polymer,
        },
    )
    .unwrap()
    .id;
    let small = ops::insert_ligand(
        c,
        NewLigand {
            name: "ATP".into(),
            smiles: Some("C1=NC2=C(N1)N=CN=C2N".into()),
            inchi: None,
            inchikey: None,
            declared_identity: None,
            identity_software: None,
            simulation_id: sim,
            chain_id: None,
        },
    )
    .unwrap()
    .id;
    ops::set_ligand_num_copies(c, small, Some(2)).unwrap();
    ops::insert_ligand(
        c,
        NewLigand {
            name: "peptide".into(),
            smiles: None,
            inchi: None,
            inchikey: None,
            declared_identity: None,
            identity_software: None,
            simulation_id: sim,
            chain_id: Some(chain),
        },
    )
    .unwrap();

    for (rank, (name, orcid)) in [
        (
            format!("First {key}"),
            Some(format!("0000-0001-0000-{key:0>4}")),
        ),
        (format!("Second {key}"), None),
    ]
    .into_iter()
    .enumerate()
    {
        let creator =
            ops::upsert_creator(c, new_creator(&name, orcid.as_deref())).unwrap();
        ops::upsert_simulation_creator(
            c,
            NewSimulationCreator {
                simulation_id: sim,
                creator_id: creator,
                rank: rank as i32,
            },
        )
        .unwrap();
    }
    for p in [
        new_pub(&format!("With DOI {key}"), Some(&format!("10.1/{key}"))),
        new_pub(&format!("Without DOI {key}"), None),
    ] {
        let pub_id = ops::insert_pub(c, p).unwrap().id;
        ops::insert_simulation_pub(
            c,
            NewSimulationPub {
                simulation_id: sim,
                pub_id,
            },
        )
        .unwrap();
    }
    sim
}

fn load(stg: &mut PgConnection, id: i64) -> StagingRows {
    let rows = StagingRows::load(stg, id).expect("load staging rows");
    rows.check().expect("a promotable simulation");
    rows
}

// ── tests ─────────────────────────────────────────────────────────────────────

#[test]
fn copies_the_simulation_and_its_rows_under_a_new_id() {
    conns_or_skip!(_guard, stg, prod);
    let admin = seed_admin(prod);
    let sid = seed_staging(stg, "t01");
    let rows = load(stg, sid);

    let pid = promote::copy_rows(prod, &rows).unwrap();
    let got = StagingRows::load(prod, pid).unwrap();
    let (s, p) = (&rows.sim, &got.sim);

    // The simulation, as on staging but for what is not copied
    assert_eq!(p.short_description, s.short_description);
    assert_eq!(p.description, s.description);
    assert_eq!(p.alias, s.alias);
    assert_eq!(p.creation_date, s.creation_date);
    assert_eq!(p.unique_file_hash_string, s.unique_file_hash_string);
    assert_eq!(p.temperature, s.temperature);
    assert_eq!(p.integration_timestep_fs, s.integration_timestep_fs);
    assert_eq!(p.forcefield, s.forcefield);
    assert_eq!(p.num_replicates, s.num_replicates);
    assert_eq!(p.contributor_id, Some(admin));
    assert_eq!(p.irods_ticket, None);
    assert_eq!(p.md_repo_ticket_id, None);
    assert!(p.is_agent_imported);
    assert!(!p.is_public);
    assert!(!p.is_placeholder);

    assert_eq!(got.software.as_ref().unwrap().name, "GROMACS");
    assert_eq!(
        got.software.unwrap().version,
        rows.software.as_ref().unwrap().version
    );
    assert_eq!(got.pdb.as_ref().unwrap().pdb_id, "t01pd");
    assert_eq!(
        got.pdb.unwrap().response,
        rows.pdb.as_ref().unwrap().response
    );

    // Files under the new directory, all else as on staging
    let new_dir = promote::slug(pid);
    let paths: Vec<_> = got
        .uploaded_files
        .iter()
        .map(|f| f.local_file_path.clone())
        .collect();
    assert_eq!(
        paths,
        [
            format!("{new_dir}/original/mdrepo-metadata.toml"),
            format!("{new_dir}/original/lam-00.gro")
        ]
    );
    for (a, b) in rows.uploaded_files.iter().zip(&got.uploaded_files) {
        assert_eq!(
            (
                &a.filename,
                &a.file_type,
                &a.md5_hash,
                a.file_size_bytes,
                a.is_primary
            ),
            (
                &b.filename,
                &b.file_type,
                &b.md5_hash,
                b.file_size_bytes,
                b.is_primary
            )
        );
    }
    let paths: Vec<_> = got
        .processed_files
        .iter()
        .map(|f| f.local_file_path.clone())
        .collect();
    assert_eq!(
        paths,
        [
            format!("{new_dir}/processed/full.mmcif"),
            format!("{new_dir}/processed/thumbnail.png")
        ]
    );
    for (a, b) in rows.processed_files.iter().zip(&got.processed_files) {
        assert_eq!(
            (
                &a.filename,
                &a.file_type,
                &a.md5_hash,
                a.file_size_bytes,
                &a.description
            ),
            (
                &b.filename,
                &b.file_type,
                &b.md5_hash,
                b.file_size_bytes,
                &b.description
            )
        );
    }

    assert_eq!(got.replicates.len(), 1);
    assert_eq!(got.replicates[0].trajectory_file_name, "lam-00.xtc");
    assert_eq!(got.solutes.len(), 1);
    assert_eq!(
        (got.solutes[0].name.as_str(), got.solutes[0].concentration),
        ("Na+", 0.15)
    );
    assert_eq!(got.external_links[0].url, rows.external_links[0].url);
    let rmsd = got.rmsd_rmsf.unwrap();
    assert_eq!(rmsd.simulation_id, pid);
    assert_eq!(
        SimulationRmsdRmsf {
            simulation_id: sid,
            ..rmsd
        },
        rows.rmsd_rmsf.clone().unwrap()
    );

    // The chain, its polymer and the polymer's reference
    assert_eq!(got.chains.len(), 1);
    let (a, b) = (&rows.chains[0], &got.chains[0]);
    assert_eq!(b.chain.chain_label, "A");
    assert_eq!(b.chain.c_terminal_cap.as_deref(), Some("NME"));
    assert_eq!(b.polymer.residues_hash, a.polymer.residues_hash);
    assert_eq!(b.polymer.match_method.as_deref(), Some("aligned"));
    assert_eq!(b.references.len(), 1);
    assert_eq!(b.references[0].1.uniprot_id, "Pt01");

    // Ligands: the polymer one points at the new chain; the copy count kept
    assert_eq!(got.ligands.len(), 2);
    let atp = got.ligands.iter().find(|l| l.name == "ATP").unwrap();
    assert_eq!((atp.chain_id, atp.num_copies), (None, Some(2)));
    let peptide = got.ligands.iter().find(|l| l.name == "peptide").unwrap();
    assert_eq!(peptide.chain_id, Some(b.chain.id));

    // Creators in rank order, publications both
    let names: Vec<_> = got
        .creators
        .iter()
        .map(|(r, c)| (*r, c.name.clone().unwrap()))
        .collect();
    assert_eq!(
        names,
        [(0, "First t01".to_string()), (1, "Second t01".to_string())]
    );
    let mut titles: Vec<_> = got.pubs.iter().map(|p| p.title.clone()).collect();
    titles.sort();
    assert_eq!(titles, ["With DOI t01", "Without DOI t01"]);
}

#[test]
fn public_only_when_asked() {
    conns_or_skip!(_guard, stg, prod);
    seed_admin(prod);
    let sid = seed_staging(stg, "t02");
    let pid = promote::copy_rows(prod, &load(stg, sid)).unwrap();
    assert!(!ops::get_simulation(prod, pid).unwrap().is_public);
    promote::publish(prod, pid).unwrap();
    assert!(ops::get_simulation(prod, pid).unwrap().is_public);
}

#[test]
fn reuses_production_shared_rows_and_leaves_them_as_they_are() {
    conns_or_skip!(_guard, stg, prod);
    seed_admin(prod);
    let sid = seed_staging(stg, "t03");

    // Production already has the PDB entry, the polymer (looked up, to
    // another UniProt entry), a creator and both publications
    let pdb = ops::insert_pdb(prod, new_pdb("t03pd", "production's own"))
        .unwrap()
        .id;
    let polymer = ops::find_or_insert_polymer(prod, &new_polymer("t03")).unwrap();
    let theirs = ops::insert_uniprot(prod, new_uniprot("Qt03", "production's own"))
        .unwrap()
        .id;
    ops::set_polymer_reference(prod, polymer, &[reference(theirs)]).unwrap();
    let creator = ops::upsert_creator(
        prod,
        new_creator("First t03", Some("0000-0001-0000-0t03")),
    )
    .unwrap();
    let with_doi = ops::insert_pub(prod, new_pub("Old title", Some("10.1/t03")))
        .unwrap()
        .id;
    let without_doi = ops::insert_pub(prod, new_pub("Without DOI t03", None))
        .unwrap()
        .id;

    let pid = promote::copy_rows(prod, &load(stg, sid)).unwrap();
    let got = StagingRows::load(prod, pid).unwrap();

    assert_eq!(got.sim.pdb_id, Some(pdb));
    assert_eq!(got.pdb.unwrap().title.as_deref(), Some("production's own"));
    assert_eq!(got.chains[0].polymer.id, polymer);
    let refs: Vec<_> = got.chains[0]
        .references
        .iter()
        .map(|(_, u)| u.uniprot_id.clone())
        .collect();
    assert_eq!(refs, ["Qt03"]);
    assert_eq!(
        ops::find_uniprot_id_by_accession(prod, "Pt03").unwrap(),
        None
    );
    assert_eq!(got.creators[0].1.id, creator);
    let mut pub_ids: Vec<_> = got.pubs.iter().map(|p| p.id).collect();
    pub_ids.sort();
    assert_eq!(pub_ids, [with_doi, without_doi]);
    assert_eq!(ops::get_pub(prod, with_doi).unwrap().title, "Old title");
}

#[test]
fn a_rerun_finds_the_earlier_copy() {
    conns_or_skip!(_guard, stg, prod);
    seed_admin(prod);
    let sid = seed_staging(stg, "t04");
    let rows = load(stg, sid);
    assert_eq!(promote::find_promoted(prod, &rows.sim).unwrap(), None);
    let pid = promote::copy_rows(prod, &rows).unwrap();
    assert_eq!(promote::find_promoted(prod, &rows.sim).unwrap(), Some(pid));
}

#[test]
fn another_simulation_with_the_same_files_is_an_error() {
    conns_or_skip!(_guard, stg, prod);
    seed_admin(prod);
    let sid = seed_staging(stg, "t05");
    let rows = load(stg, sid);
    // Production has the files under another creation date: not ours
    let other = seed_staging(prod, "t05");
    sql_query("update md_simulation set creation_date = now() where id = $1")
        .bind::<diesel::sql_types::BigInt, _>(other)
        .execute(prod)
        .unwrap();
    let err = promote::find_promoted(prod, &rows.sim)
        .unwrap_err()
        .to_string();
    assert!(err.contains("is not a promotion of it"), "{err}");
}

#[test]
fn a_failed_copy_leaves_nothing_on_production() {
    conns_or_skip!(_guard, stg, prod);
    seed_admin(prod);
    let sid = seed_staging(stg, "t06");
    let mut rows = load(stg, sid);
    // A ligand naming a chain the simulation does not have fails late,
    // after the simulation, its files and its chain are written
    rows.ligands[1].chain_id = Some(-1);
    assert!(promote::copy_rows(prod, &rows).is_err());
    assert_eq!(promote::find_promoted(prod, &rows.sim).unwrap(), None);
    let hash = rows.sim.unique_file_hash_string.unwrap();
    assert_eq!(ops::find_simulation_id_by_hash(prod, &hash).unwrap(), None);
    assert_eq!(ops::find_pdb_id_by_code(prod, "t06pd").unwrap(), None);
}

#[test]
fn no_admin_on_production_is_an_error() {
    conns_or_skip!(_guard, stg, prod);
    let sid = seed_staging(stg, "t07");
    let err = promote::copy_rows(prod, &load(stg, sid))
        .unwrap_err()
        .to_string();
    assert!(err.contains("mdrepo_admin"), "{err}");
}

#[test]
fn refuses_what_it_must_not_copy() {
    conns_or_skip!(_guard, stg, _prod);
    let sid = seed_staging(stg, "t08");
    for (set, want) in [
        ("is_agent_imported = false", "not an agent import"),
        ("is_placeholder = true", "placeholder"),
        ("is_deprecated = true", "deprecated"),
        ("superseding_simulation_id = 1", "superseded"),
        ("unique_file_hash_string = null", "unique_file_hash_string"),
    ] {
        stg.transaction::<(), diesel::result::Error, _>(|c| {
            sql_query(format!("update md_simulation set {set} where id = $1"))
                .bind::<diesel::sql_types::BigInt, _>(sid)
                .execute(c)?;
            let err = StagingRows::load(c, sid)
                .unwrap()
                .check()
                .unwrap_err()
                .to_string();
            assert!(err.contains(want), "{set}: {err}");
            Err(diesel::result::Error::RollbackTransaction)
        })
        .unwrap_err();
    }
    sql_query("update md_uploaded_file set local_file_path = 'elsewhere/x' where simulation_id = $1")
        .bind::<diesel::sql_types::BigInt, _>(sid)
        .execute(stg)
        .unwrap();
    let err = StagingRows::load(stg, sid)
        .unwrap()
        .check()
        .unwrap_err()
        .to_string();
    assert!(err.contains("does not start with"), "{err}");
}

/// Promote names every md_simulation column it copies or leaves behind. A
/// column added in Django (and the fixture) fails this until promote decides
/// what to do with it. (A subset check: the list also names staging columns
/// the fixture does not have yet.)
#[test]
fn knows_every_simulation_column() {
    conns_or_skip!(_guard, stg, prod);
    let _ = prod;
    #[derive(diesel::QueryableByName)]
    struct Col {
        #[diesel(sql_type = diesel::sql_types::Text)]
        column_name: String,
    }
    let have: Vec<String> = sql_query(
        "select column_name::text from information_schema.columns \
         where table_name = 'md_simulation' order by column_name",
    )
    .load::<Col>(stg)
    .unwrap()
    .into_iter()
    .map(|c| c.column_name)
    .collect();
    let unknown: Vec<_> = have
        .iter()
        .filter(|c| !promote::SIMULATION_COLUMNS.contains(&c.as_str()))
        .collect();
    assert!(unknown.is_empty(), "promote does not know {unknown:?}");
}

fn put_in_group(c: &mut PgConnection, group: i64, sim: i64) {
    ops::add_related_simulation(
        c,
        NewRelatedSimulation {
            group_id: group,
            simulation_id: sim,
        },
    )
    .unwrap();
}

#[test]
fn the_mark_is_set_once() {
    conns_or_skip!(_guard, stg, _prod);
    let sid = seed_staging(stg, "t09");
    assert_eq!(ops::get_promoted_to(stg, sid).unwrap(), None);
    ops::set_promoted_to(stg, sid, 108600).unwrap();
    assert_eq!(ops::get_promoted_to(stg, sid).unwrap(), Some(108600));
    // The same id again is fine; another is refused
    ops::set_promoted_to(stg, sid, 108600).unwrap();
    assert!(ops::set_promoted_to(stg, sid, 108601).is_err());
    assert_eq!(ops::get_promoted_to(stg, sid).unwrap(), Some(108600));
}

#[test]
fn groupmates_share_one_production_group() {
    conns_or_skip!(_guard, stg, prod);
    seed_admin(prod);
    let (a, b) = (seed_staging(stg, "t10"), seed_staging(stg, "t11"));
    let lone = seed_staging(stg, "t12");
    let group = ops::insert_related_group(stg, NewRelatedGroup { topology_md5: None })
        .unwrap()
        .id;
    put_in_group(stg, group, a);
    put_in_group(stg, group, b);

    // Not in a group: nothing
    let p_lone = promote::copy_rows(prod, &load(stg, lone)).unwrap();
    assert_eq!(
        promote::copy_group(stg, prod, lone, p_lone, false).unwrap(),
        None
    );

    // The first of a group gets a new production group...
    let pa = promote::copy_rows(prod, &load(stg, a)).unwrap();
    assert_eq!(promote::copy_group(stg, prod, a, pa, true).unwrap(), None);
    assert_eq!(
        ops::find_related_group(prod, pa).unwrap().map(|g| g.id),
        None
    );
    let ga = promote::copy_group(stg, prod, a, pa, false)
        .unwrap()
        .unwrap();
    // ...and a rerun leaves it there
    assert_eq!(
        promote::copy_group(stg, prod, a, pa, false).unwrap(),
        Some(ga)
    );

    // The next joins it once the first is marked promoted
    ops::set_promoted_to(stg, a, pa).unwrap();
    let pb = promote::copy_rows(prod, &load(stg, b)).unwrap();
    assert_eq!(
        promote::copy_group(stg, prod, b, pb, true).unwrap(),
        Some(ga)
    );
    assert_eq!(
        promote::copy_group(stg, prod, b, pb, false).unwrap(),
        Some(ga)
    );
    assert_eq!(
        ops::list_related_simulation_ids(prod, ga).unwrap(),
        [pa, pb]
    );
}

#[test]
fn a_groupmate_stopped_before_its_mark_is_found_by_its_rows() {
    conns_or_skip!(_guard, stg, prod);
    seed_admin(prod);
    let (a, b) = (seed_staging(stg, "t14"), seed_staging(stg, "t15"));
    let group = ops::insert_related_group(stg, NewRelatedGroup { topology_md5: None })
        .unwrap()
        .id;
    put_in_group(stg, group, a);
    put_in_group(stg, group, b);

    // A's promotion wrote its rows and group, then stopped before its mark
    let pa = promote::copy_rows(prod, &load(stg, a)).unwrap();
    let ga = promote::copy_group(stg, prod, a, pa, false)
        .unwrap()
        .unwrap();
    assert_eq!(ops::get_promoted_to(stg, a).unwrap(), None);

    // B still joins A's group rather than starting another
    let pb = promote::copy_rows(prod, &load(stg, b)).unwrap();
    assert_eq!(
        promote::copy_group(stg, prod, b, pb, false).unwrap(),
        Some(ga)
    );
    assert_eq!(
        ops::list_related_simulation_ids(prod, ga).unwrap(),
        [pa, pb]
    );
}

#[test]
fn a_group_with_a_topology_md5_is_found_by_it() {
    conns_or_skip!(_guard, stg, prod);
    seed_admin(prod);
    let md5 = "0123456789abcdef0123456789abcdef";
    let sid = seed_staging(stg, "t13");
    let group = ops::insert_related_group(
        stg,
        NewRelatedGroup {
            topology_md5: Some(md5.into()),
        },
    )
    .unwrap()
    .id;
    put_in_group(stg, group, sid);
    let theirs = ops::insert_related_group(
        prod,
        NewRelatedGroup {
            topology_md5: Some(md5.into()),
        },
    )
    .unwrap()
    .id;
    let pid = promote::copy_rows(prod, &load(stg, sid)).unwrap();
    assert_eq!(
        promote::copy_group(stg, prod, sid, pid, false).unwrap(),
        Some(theirs)
    );
}
