use anyhow::{Result, anyhow, bail};
use clap::Parser;
use libmdrepo::metadata::MetaCheckOptions;
use log::info;
use mdr_process::{
    backfill, backfill_declared, backfill_rmsf, backfill_uniprot, output_checks,
    process, promote, replicates, reprocess, residue_formulas, sequence, ticket,
    types::{Cli, Command, LogLevel},
    update_metadata, validate,
};
use std::{env, fs, fs::File, io::BufWriter, path::PathBuf};
use which::which;

// --------------------------------------------------
fn main() {
    let cli = Cli::parse();
    let to_file = cli.log_file.is_some();
    if let Err(e) = run(cli) {
        // A run with --log-file is read afterwards from that file, which
        // ended on the last step and never said why the run stopped
        // (MDR00022148, 2026-12-16). Without one, the log is the terminal,
        // which gets the error below.
        if to_file {
            log::error!("Error: {e}");
            log::logger().flush();
        }
        eprintln!("Error: {e}");
        std::process::exit(1);
    }
}

// --------------------------------------------------
fn run(args: Cli) -> Result<()> {
    env_logger::Builder::new()
        .filter_level(match args.log {
            Some(LogLevel::Debug) => log::LevelFilter::Debug,
            _ => log::LevelFilter::Info,
        })
        .target(match args.log_file {
            // Optional log file, default to STDOUT
            Some(ref filename) => env_logger::Target::Pipe(Box::new(BufWriter::new(
                File::create(filename)?,
            ))),
            // `meta-check --json` owns stdout: a program parses it as one
            // JSON object, so the log goes to stderr there
            _ if matches!(&args.command, Command::MetaCheck(a) if a.json) => {
                env_logger::Target::Stderr
            }
            // `promote` prints its id mapping on stdout for mdrepo-agent
            _ if matches!(&args.command, Command::Promote(_)) => {
                env_logger::Target::Stderr
            }
            _ => env_logger::Target::Stdout,
        })
        .init();

    let num_threads = args.num_threads.unwrap_or(num_cpus::get());
    // The first line of every log says which build wrote it
    info!(
        "mdr-process {}: using {num_threads} thread{}",
        mdr_process::types::VERSION,
        if num_threads == 1 { "" } else { "s" }
    );
    rayon::ThreadPoolBuilder::new()
        .num_threads(num_threads)
        .build_global()
        .unwrap();

    match &args.command {
        Command::Process(args) => {
            // Processing rewrites the metadata TOML in place, so verify the
            // upload against its manifest first or there is nothing left to
            // verify it against. `ticket` runs this itself before calling
            // `process`; a directory that did not come from a ticket has no
            // manifest and is checked on its metadata alone.
            if args.input_dir.join(ticket::COMPLETED_JSON).is_file() {
                let errors = ticket::check_manifest(&args.input_dir)?;
                if !errors.is_empty() {
                    bail!("Upload is incomplete or corrupt:\n{}", errors.join("\n"));
                }
            }

            if args.add_replicates_simulation_id.is_some() {
                replicates::add_replicates(args)?;
            } else {
                process::process(args)?;
            }
            info!("Finished");
            Ok(())
        }
        Command::BackfillChains(args) => {
            backfill::backfill_chains(args)?;
            info!("Finished");
            Ok(())
        }
        Command::BackfillPolymerUniprot(args) => {
            backfill_uniprot::backfill_polymer_uniprot(args)?;
            info!("Finished");
            Ok(())
        }
        Command::BackfillDeclaredUniprot(args) => {
            backfill_declared::backfill_declared_uniprot(args)?;
            info!("Finished");
            Ok(())
        }
        Command::BackfillRmsf(args) => {
            backfill_rmsf::backfill_rmsf(args)?;
            info!("Finished");
            Ok(())
        }
        Command::Promote(args) => {
            let done = promote::promote(args)?;
            println!("{}", serde_json::to_string_pretty(&done)?);
            info!("Finished");
            Ok(())
        }
        Command::Reprocess(args) => {
            reprocess::reprocess(args)?;
            info!("Finished");
            Ok(())
        }
        Command::UpdateMetadata(args) => {
            update_metadata::update_metadata(args)?;
            info!("Finished");
            Ok(())
        }
        Command::MetaCheck(args) => {
            let out = validate::meta_check_output(
                &args.filename,
                MetaCheckOptions {
                    allow_no_pdb_uniprot: args.no_id,
                    agent_imported: args.agent_imported,
                },
                args.json,
            );
            if !out.is_empty() {
                println!("{out}");
            }
            Ok(())
        }
        Command::Ticket(args) => {
            match ticket::process(args) {
                Err(e) => {
                    let message = match ticket::get_ticket_user(args) {
                        Ok(ticket) => {
                            let full_name = match &ticket.last_name {
                                Some(last) => format!("{} {last}", ticket.first_name),
                                None => ticket.first_name.clone(),
                            };
                            let identifier = if !ticket.orcid.is_empty() {
                                &ticket.orcid
                            } else {
                                &ticket.username
                            };
                            format!("{e}\n{full_name} ({identifier}) {}", ticket.email)
                        }
                        Err(e2) => format!("{e} ({e2})"),
                    };
                    bail!(message);
                }
                Ok(()) => info!("Finished"),
            }
            Ok(())
        }
        Command::Sequence(args) => {
            // One row per chain, tab-separated; a file that cannot be read is
            // reported on its own row and does not stop the rest.
            if !args.fasta {
                println!(
                    "file\tchain_order\tchain_label\tpolymer_type\tfirst_residue\t\
                     last_residue\tn_terminal_cap\tc_terminal_cap\tnum_residues\t\
                     sequence\tresidues"
                );
            }
            for file in &args.files {
                let chains = match sequence::chains_from_pdb(file) {
                    Ok(chains) => chains,
                    Err(e) => {
                        println!("{}\tERROR\t{e}", file.display());
                        continue;
                    }
                };
                if args.fasta {
                    print!("{}", sequence::fasta_from_chains(&chains));
                    continue;
                }
                for (i, c) in chains.iter().enumerate() {
                    println!(
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        file.display(),
                        i + 1,
                        c.label,
                        c.polymer_type,
                        c.first_residue,
                        c.last_residue,
                        c.n_terminal_cap.as_deref().unwrap_or(""),
                        c.c_terminal_cap.as_deref().unwrap_or(""),
                        c.residues.len(),
                        c.sequence,
                        c.residues.join(","),
                    );
                }
            }
            Ok(())
        }
        Command::WriteMmcif(args) => {
            fs::create_dir_all(&args.out_dir)?;
            let input = mdr_process::mmcif_writer::MmcifInput {
                entry_id: args.id.clone(),
                ..Default::default()
            };
            use mdr_process::mmcif_writer::{self, MmcifAtoms};
            let (atoms, why) = match &args.tables {
                Some(dir) => MmcifAtoms::for_dir(dir, &args.full, &args.minimal)?,
                None => (MmcifAtoms::from_pdbs(&args.full, &args.minimal)?, None),
            };
            let (full, min) = mmcif_writer::write_mmcif_pair(
                &atoms,
                args.bonds.as_deref(),
                &args.out_dir.join("full.mmcif"),
                &args.out_dir.join("minimal.mmcif"),
                &input,
            )?;
            println!("source {:?}", atoms.source);
            if let Some(why) = why {
                println!("tables not used: {why}");
            }
            println!("full {full:?}\nminimal {min:?}");
            Ok(())
        }
        Command::Standardize(args) => {
            // One tab-separated line: input, chains, pdb changed, psf, thumbnail
            let script_dir = match &args.script_dir {
                Some(dir) => dir.clone(),
                None => PathBuf::from(
                    env::var("SCRIPT_DIR").map_err(|e| anyhow!("SCRIPT_DIR: {e}"))?,
                ),
            };
            let uv = which("uv").map_err(|e| anyhow!("Failed to find uv ({e})"))?;
            let mmcif_from = match (&args.server, args.simulation_id) {
                (Some(server), Some(id)) => Some((server, id)),
                _ => None,
            };
            let report = process::standardize(
                &args.input_dir,
                &args.out_dir,
                &script_dir,
                &uv,
                mmcif_from,
            )?;
            println!(
                "{}\t{}\t{}\t{}\t{}\t{}",
                args.input_dir.display(),
                report["chains"]
                    .as_array()
                    .map(|a| a
                        .iter()
                        .filter_map(|c| c.as_str())
                        .collect::<Vec<_>>()
                        .join(","))
                    .unwrap_or_default(),
                report["pdb_changed"],
                report["psf"]["status"].as_str().unwrap_or(""),
                report["mmcif"]["status"].as_str().unwrap_or(""),
                report["thumbnail"].as_str().unwrap_or(""),
            );
            Ok(())
        }
        Command::ZeroXtcBox(args) => {
            let reports =
                mdr_process::xtc_box::zero_boxes(&args.input, args.output.as_deref())?;
            for r in &reports {
                let kinds: Vec<String> =
                    r.kinds.iter().map(|(k, n)| format!("{k} {n}")).collect();
                println!(
                    "{}\t{} frames\t{} to zero\t{}",
                    r.name,
                    r.frames,
                    r.to_zero,
                    kinds.join(", ")
                );
            }
            if let Some(path) = &args.json {
                fs::write(path, serde_json::to_string_pretty(&reports)?)?;
            }
            let to_zero: usize = reports.iter().map(|r| r.to_zero).sum();
            match &args.output {
                Some(out) => println!(
                    "{} XTC(s), {to_zero} box(es) zeroed -> {}",
                    reports.len(),
                    out.display()
                ),
                None => println!(
                    "{} XTC(s), {to_zero} box(es) to zero (report only)",
                    reports.len()
                ),
            }
            Ok(())
        }
        Command::CheckOutputs(args) => {
            let box_present = if args.has_box {
                Some(true)
            } else if args.no_box {
                Some(false)
            } else {
                None
            };
            let findings = output_checks::run_checks(
                &args.dir,
                box_present,
                args.source_traj.as_deref(),
            )?;
            for f in &findings {
                if args.quiet && f.level == output_checks::Level::Info {
                    continue;
                }
                let file = if f.file.is_empty() { "-" } else { &f.file };
                println!("{} {:5} {file}: {}", f.level, f.check, f.message);
            }
            if let Some(path) = &args.json {
                fs::write(path, serde_json::to_string_pretty(&findings)?)?;
            }
            let count = |l| findings.iter().filter(|f| f.level == l).count();
            let fails = count(output_checks::Level::Fail);
            println!("{fails} fail, {} warn", count(output_checks::Level::Warn));
            if fails > 0 {
                bail!("{fails} output check(s) failed");
            }
            Ok(())
        }
        Command::CcdFormula(args) => {
            let added = residue_formulas::add_to_table(&args.table, &args.codes)?;
            info!(
                "{added} added to {}; rebuild to use them",
                args.table.display()
            );
            Ok(())
        }
        Command::LabelChains(args) => {
            // One tab-separated line: the first input, the result, the
            // number of chains lettered, and why not when it was not
            fs::create_dir_all(&args.out_dir)?;
            let first = args.files[0].display().to_string();
            match args.files.as_slice() {
                [pdb] => {
                    let text = fs::read_to_string(pdb)?;
                    match sequence::assign_chain_ids(&text)? {
                        sequence::Labeled::Done { text, chains } => {
                            let name = pdb
                                .file_name()
                                .ok_or_else(|| anyhow!("No file name: {first}"))?;
                            fs::write(args.out_dir.join(name), text)?;
                            println!("{first}\tlabeled\t{chains}\t");
                        }
                        other => println!("{first}\tleft\t0\t{other:?}"),
                    }
                }
                [full, minimal] => {
                    let (out_full, out_min) = (
                        args.out_dir.join("full.pdb"),
                        args.out_dir.join("minimal.pdb"),
                    );
                    fs::copy(full, &out_full)?;
                    fs::copy(minimal, &out_min)?;
                    let warnings = process::label_chains(&out_full, &out_min)?;
                    if fs::read(&out_full)? == fs::read(full)?
                        && fs::read(&out_min)? == fs::read(minimal)?
                    {
                        // Left as they were: remove the copies
                        fs::remove_file(&out_full)?;
                        fs::remove_file(&out_min)?;
                        println!("{first}\tleft\t0\t{}", warnings.join("; "));
                    } else {
                        let chains = sequence::chains_from_pdb(&out_full)?.len();
                        println!("{first}\tlabeled\t{chains}\t");
                    }
                }
                _ => bail!("Give one PDB, or a full.pdb and its minimal.pdb"),
            }
            Ok(())
        }
        Command::Validate(args) => {
            // Canonicalize ligand SMILES exactly as processing does, so a
            // hand-check judges the forms the validator will actually see.
            let script_dir = PathBuf::from(
                env::var("SCRIPT_DIR").map_err(|e| anyhow!("SCRIPT_DIR: {e}"))?,
            );
            let uv = which("uv").map_err(|e| anyhow!("Failed to find uv ({e})"))?;

            for (dir_num, dirname) in args.dirnames.iter().enumerate() {
                print!(
                    "{}{}: ",
                    if dir_num > 0 { "\n" } else { "" },
                    dirname.display()
                );

                let opts =
                    (args.no_id || args.agent_imported).then_some(MetaCheckOptions {
                        allow_no_pdb_uniprot: args.no_id,
                        agent_imported: args.agent_imported,
                    });

                // Check the upload against its manifest when there is one; a
                // directory that did not come from a ticket has none.
                let mut errors = vec![];
                if dirname.join(ticket::COMPLETED_JSON).is_file() {
                    match ticket::check_manifest(dirname) {
                        Err(e) => errors.push(e.to_string()),
                        Ok(upload_errors) => errors.extend(upload_errors),
                    }
                }

                let meta_path = dirname.join("mdrepo-metadata.toml");
                let meta_errors =
                    validate::load_canonical_meta(&meta_path, &script_dir, &uv)
                        .and_then(|meta| validate::validate_meta(dirname, &meta, opts));
                if let Ok(ref meta_errors) = meta_errors {
                    errors.extend(meta_errors.iter().cloned());
                }

                if errors.is_empty() && meta_errors.is_ok() {
                    println!("OK");
                } else {
                    let num_errors = errors.len() + usize::from(meta_errors.is_err());
                    println!(
                        "{num_errors} error{}",
                        if num_errors == 1 { "" } else { "s" }
                    );
                    for error in errors {
                        println!("{error}");
                    }
                }

                // Report the upload errors above before failing, so that an
                // unparsable TOML cannot mask a faulty download.
                if let Err(e) = meta_errors {
                    println!("{e}");
                    bail!("Metadata check failed for {}", dirname.display());
                }
            }
            Ok(())
        }
    }
}
