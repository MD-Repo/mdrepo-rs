// Curated subset of the mdrepo PostgreSQL schema — only the tables this
// workspace uses (a plain `diesel print-schema` would also pull in the Django/
// allauth tables and emit joinable! macros). The schema is owned by the Django
// models in /opt/mdrepo/django; keep column types/nullability in sync with those
// (they are authoritative — not a live DB, which may lag). To reconcile a table,
// generate it and hand-merge:
//   diesel print-schema --database-url "$URL" <table_name> ...

diesel::table! {
    use diesel::sql_types::*;
    md_collection (id) {
        id -> Int8,
        name -> Varchar,
        description -> Nullable<Text>,
        user_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_creator (id) {
        id -> Int8,
        name -> Nullable<Text>,
        orcid -> Nullable<Varchar>,
        email -> Nullable<Varchar>,
        institution -> Nullable<Text>,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    /// Composite primary key `(simulation_id, creator_id)` — there is no
    /// surrogate `id` column. See md-repo-app migration 0275.
    md_simulation_creator (simulation_id, creator_id) {
        simulation_id -> Int8,
        creator_id -> Int8,
        rank -> Int4,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_external_link (id) {
        id -> Int8,
        url -> Varchar,
        label -> Nullable<Varchar>,
        simulation_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_feature_switch (id) {
        id -> Int8,
        irods_service_available -> Bool,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_frontend_download_instance (id) {
        id -> Int8,
        created_on -> Timestamptz,
        used -> Bool,
        simulation_id -> Int8,
        user_id -> Nullable<Int8>,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_frontend_download_instance_processed_files (id) {
        id -> Int8,
        frontenddownloadinstance_id -> Int8,
        simulationprocessedfile_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_frontend_download_instance_uploaded_files (id) {
        id -> Int8,
        frontenddownloadinstance_id -> Int8,
        simulationuploadedfile_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_ligand (id) {
        id -> Int8,
        name -> Text,
        smiles -> Nullable<Text>,
        inchi -> Nullable<Text>,
        inchikey -> Nullable<Text>,
        declared_identity -> Nullable<Text>,
        identity_software -> Nullable<Text>,
        simulation_id -> Int8,
        chain_id -> Nullable<Int8>,
        num_copies -> Nullable<Int4>,
    }
}

// A polymer's UniProt references are md_polymer_uniprot rows, one per part
// (a fused receptor + T4 lysozyme has two), decided from the residues alone; a
// chain has none of its own. md_polymer keeps only match_method, the outcome
// of the search for the whole polymer: NULL not tried, 'none' nothing found,
// else the method of its first part. md-repo-app 0293 created the table and
// copied the single hit 0289 had put on md_polymer (uniprot_id .. identity),
// which 0294 dropped; 0291 had dropped md_polymer.reference_db/_accession and
// md_chain.match_method/reference_* before that.
diesel::table! {
    use diesel::sql_types::*;
    md_polymer (id) {
        id -> Int8,
        polymer_type -> Varchar,
        sequence -> Text,
        residues -> Array<Varchar>,
        residues_hash -> Varchar,
        num_residues -> Int4,
        match_method -> Nullable<Varchar>,
    }
}

// Unique on (polymer_id, query_start). query_end <= md_polymer.num_residues
// crosses tables, so it is a trigger (md_polymer_uniprot_within_polymer), not
// a CHECK; it raises check_violation all the same.
diesel::table! {
    use diesel::sql_types::*;
    md_polymer_uniprot (id) {
        id -> Int8,
        polymer_id -> Int8,
        uniprot_id -> Int8,
        match_method -> Varchar,
        query_start -> Int4,
        query_end -> Int4,
        reference_start -> Int4,
        reference_end -> Int4,
        identity -> Float8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_chain (id) {
        id -> Int8,
        chain_order -> Int4,
        chain_label -> Varchar,
        source -> Varchar,
        first_residue -> Nullable<Int4>,
        last_residue -> Nullable<Int4>,
        n_terminal_cap -> Nullable<Varchar>,
        c_terminal_cap -> Nullable<Varchar>,
        simulation_id -> Int8,
        polymer_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_pdb (id) {
        id -> Int8,
        pdb_id -> Varchar,
        classification -> Nullable<Varchar>,
        title -> Nullable<Varchar>,
        response -> Nullable<Jsonb>,
        entities_response -> Nullable<Jsonb>,
        fetched_at -> Nullable<Timestamptz>,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_processed_file (id) {
        id -> Int8,
        file_type -> Varchar,
        local_file_path -> Varchar,
        filename -> Varchar,
        simulation_id -> Int8,
        file_size_bytes -> Nullable<Int8>,
        description -> Nullable<Text>,
        md5_hash -> Nullable<Varchar>,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_pub (id) {
        id -> Int8,
        title -> Varchar,
        authors -> Varchar,
        journal -> Varchar,
        volume -> Int4,
        number -> Nullable<Varchar>,
        year -> Int4,
        pages -> Nullable<Varchar>,
        doi -> Nullable<Varchar>,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_related_group (id) {
        id -> Int8,
        topology_md5 -> Nullable<Varchar>,
        created_at -> Timestamptz,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_related_simulation (id) {
        id -> Int8,
        group_id -> Int8,
        simulation_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_replicate (id) {
        id -> Int8,
        trajectory_file_name -> Varchar,
        simulation_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_simulation (id) {
        id -> Int8,
        description -> Nullable<Text>,
        run_commands -> Nullable<Text>,
        water_type -> Nullable<Varchar>,
        water_density -> Nullable<Float8>,
        duration -> Nullable<Float8>,
        sampling_frequency -> Nullable<Float8>,
        sampling_frequency_ps -> Nullable<Float8>,
        creation_date -> Timestamptz,
        software_id -> Nullable<Int8>,
        md_repo_ticket_id -> Nullable<Int8>,
        is_placeholder -> Bool,
        contributor_id -> Nullable<Int8>,
        unique_file_hash_string -> Nullable<Text>,
        forcefield -> Nullable<Text>,
        forcefield_comments -> Nullable<Text>,
        temperature -> Nullable<Int4>,
        is_deprecated -> Bool,
        protonation_method -> Nullable<Text>,
        integration_timestep_fs -> Nullable<Float8>,
        short_description -> Text,
        pdb_id -> Nullable<Int8>,
        is_public -> Bool,
        alias -> Nullable<Text>,
        is_embargoed -> Bool,
        is_coarse_grained -> Bool,
        num_replicates -> Nullable<Int4>,
        irods_ticket -> Nullable<Varchar>,
        superseding_simulation_id -> Nullable<Int4>,
        is_agent_imported -> Bool,
        promoted_to_production_id -> Nullable<Int8>,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_simulation_rmsd_rmsf (simulation_id) {
        simulation_id -> Int8,
        rmsd_values -> Array<Float8>,
        rmsf_values -> Array<Float8>,
        chain_labels -> Nullable<Array<Text>>,
        residue_numbers -> Nullable<Array<Int4>>,
        insertion_codes -> Nullable<Array<Text>>,
        residue_names -> Nullable<Array<Text>>,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_simulation_pub (id) {
        id -> Int8,
        simulation_id -> Int8,
        pub_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_simulation_collection (id) {
        id -> Int8,
        simulation_id -> Int8,
        collection_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_software (id) {
        id -> Int8,
        name -> Varchar,
        version -> Nullable<Varchar>,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_solute (id) {
        id -> Int8,
        name -> Varchar,
        concentration -> Float8,
        simulation_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_submission_completed_event (id) {
        id -> Int8,
        created_at -> Timestamptz,
        path -> Text,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_ticket (id) {
        id -> Int8,
        created_at -> Timestamptz,
        token -> Varchar,
        full_token -> Varchar,
        irods_tickets -> Nullable<Text>,
        guid -> Uuid,
        n_submissions -> Int4,
        created_by_id -> Int8,
        used_for_upload -> Bool,
        irods_creation_error -> Bool,
        ticket_type -> Varchar,
        no_files_found -> Bool,
        finished_generating -> Bool,
        orcid -> Nullable<Varchar>,
        upload_notification_sent -> Bool,
        processing_complete -> Bool,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_uniprot (id) {
        id -> Int8,
        uniprot_id -> Varchar,
        name -> Varchar,
        amino_length -> Int4,
        sequence -> Text,
        response -> Nullable<Jsonb>,
        entry_version -> Nullable<Int4>,
        fetched_at -> Nullable<Timestamptz>,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_upload_instance (id) {
        id -> Int8,
        created_on -> Timestamptz,
        simulation_id -> Nullable<Int8>,
        user_id -> Nullable<Int8>,
        successful -> Nullable<Bool>,
        lead_contributor_orcid -> Varchar,
        filenames -> Nullable<Text>,
        ticket_id -> Nullable<Int8>,
        landing_id -> Nullable<Text>,
        is_abandoned -> Bool,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_upload_instance_message (id) {
        id -> Int8,
        timestamp -> Timestamptz,
        message -> Text,
        simulation_upload_id -> Int8,
        is_error -> Bool,
        is_warning -> Bool,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_uploaded_file (id) {
        id -> Int8,
        filename -> Varchar,
        file_type -> Varchar,
        simulation_id -> Int8,
        description -> Nullable<Varchar>,
        local_file_path -> Varchar,
        file_size_bytes -> Nullable<Int8>,
        md5_hash -> Nullable<Varchar>,
        is_primary -> Bool,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    md_user (id) {
        id -> Int8,
        password -> Varchar,
        last_login -> Nullable<Timestamptz>,
        is_superuser -> Bool,
        username -> Varchar,
        is_staff -> Bool,
        date_joined -> Timestamptz,
        first_name -> Varchar,
        last_name -> Varchar,
        registered -> Bool,
        email -> Varchar,
        institution -> Nullable<Varchar>,
        is_active -> Bool,
        can_contribute -> Bool,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    socialaccount_socialaccount (id) {
        id -> Int4,
        provider -> Varchar,
        uid -> Varchar,
        last_login -> Timestamptz,
        date_joined -> Timestamptz,
        extra_data -> Jsonb,
        user_id -> Int8,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    socialaccount_socialapp (id) {
        id -> Int4,
        provider -> Varchar,
        name -> Varchar,
        client_id -> Varchar,
        secret -> Varchar,
        key -> Varchar,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    socialaccount_socialapp_sites (id) {
        id -> Int8,
        socialapp_id -> Int4,
        site_id -> Int4,
    }
}

diesel::table! {
    use diesel::sql_types::*;
    socialaccount_socialtoken (id) {
        id -> Int4,
        token -> Text,
        token_secret -> Text,
        expires_at -> Nullable<Timestamptz>,
        account_id -> Int4,
        app_id -> Nullable<Int4>,
    }
}

diesel::allow_tables_to_appear_in_same_query!(
    md_chain,
    md_collection,
    md_creator,
    md_external_link,
    md_feature_switch,
    md_frontend_download_instance,
    md_frontend_download_instance_processed_files,
    md_frontend_download_instance_uploaded_files,
    md_ligand,
    md_pdb,
    md_polymer,
    md_polymer_uniprot,
    md_processed_file,
    md_pub,
    md_related_group,
    md_related_simulation,
    md_replicate,
    md_simulation,
    md_simulation_collection,
    md_simulation_creator,
    md_simulation_pub,
    md_simulation_rmsd_rmsf,
    md_software,
    md_solute,
    md_submission_completed_event,
    md_ticket,
    md_uniprot,
    md_upload_instance,
    md_upload_instance_message,
    md_uploaded_file,
    md_user,
    socialaccount_socialaccount,
    socialaccount_socialapp,
    socialaccount_socialapp_sites,
    socialaccount_socialtoken,
);
