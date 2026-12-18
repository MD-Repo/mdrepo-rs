use anyhow::Result;
use assert_cmd::cargo_bin_cmd;

const COMMAND: &str = "validate";
const EMPTY_DIR: &str = "./tests/inputs/empty_dir";

// --------------------------------------------------
#[test]
fn dies_empty_dir() -> Result<()> {
    cargo_bin_cmd!()
        .args(&[COMMAND, EMPTY_DIR])
        .assert()
        .failure();
    Ok(())
}

// --- the final error in --log-file ---

#[test]
fn the_error_goes_to_the_log_file() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let log = dir.path().join("run.log");
    let out = cargo_bin_cmd!()
        .args(["--log-file", log.to_str().unwrap(), COMMAND, EMPTY_DIR])
        .output()?;
    assert!(!out.status.success());
    let stderr = String::from_utf8(out.stderr)?;
    let error = stderr
        .lines()
        .find(|l| l.starts_with("Error: "))
        .expect("an error on stderr")
        .to_string();
    let logged = std::fs::read_to_string(&log)?;
    let last = logged.lines().last().expect("a log line");
    assert!(last.contains("ERROR"), "{last}");
    assert!(last.ends_with(&error), "{last:?} vs {error:?}");
    Ok(())
}

#[test]
fn without_a_log_file_the_error_is_not_printed_twice() -> Result<()> {
    let out = cargo_bin_cmd!().args([COMMAND, EMPTY_DIR]).output()?;
    assert!(!out.status.success());
    let stdout = String::from_utf8(out.stdout)?;
    let stderr = String::from_utf8(out.stderr)?;
    assert!(stderr.contains("Error: "), "{stderr}");
    assert!(!stdout.contains("Error: "), "{stdout}");
    Ok(())
}

// --- validate --agent-imported (mdrepo-agent#105) ---
//
// The TOML mdrepo-agent wrote for Zenodo 8420199 (GROMACS with a generated
// .psf), in a directory with one-byte stand-ins for its files: validate
// checks only that they exist and are not all empty.

const GROMACS: &str = "tests/inputs/agent/8420199-gromacs.toml";
const NO_SOFTWARE: &str = "tests/inputs/agent/8420199-no-software.toml";
const AGENT_FILES: [&str; 5] = [
    "6-chol_PC.pdb",
    "6-chol_PC.psf",
    "noW_0.xtc",
    "noW_1.xtc",
    "noW_2.xtc",
];

/// `validate` looks up uv before it reads anything (it canonicalizes ligand
/// SMILES with it), so skip where there is none, as CI has none
fn have_uv() -> bool {
    std::process::Command::new("uv")
        .arg("--version")
        .output()
        .is_ok_and(|out| out.status.success())
}

/// A one-atom PDB whose z field is `z` (8 columns)
fn one_atom_pdb(z: &str) -> String {
    format!(
        "ATOM      1  N   ALA A   1       0.000   0.000{z:>8}  1.00  0.00           N  \nEND\n"
    )
}

/// The one atom of [`one_atom_pdb`] as a psf, or `n` such atoms
fn psf(n: usize) -> String {
    let mut s =
        format!("PSF EXT\n\n         1 !NTITLE\n REMARKS t\n\n{n:>10} !NATOM\n");
    for i in 1..=n {
        s.push_str(&format!("{i} P 1 ALA N NH1 -0.47 14.007 0\n"));
    }
    s
}

/// The agent's files: a whole one-atom structure and its psf (the
/// structure is checked since mmCIF-plan Q2), one-byte trajectories
fn agent_dir(toml: &str) -> Result<tempfile::TempDir> {
    let dir = tempfile::tempdir()?;
    std::fs::copy(toml, dir.path().join("mdrepo-metadata.toml"))?;
    for name in AGENT_FILES {
        let content = match name {
            "6-chol_PC.pdb" => one_atom_pdb("0.000"),
            "6-chol_PC.psf" => psf(1),
            _ => "x".to_string(),
        };
        std::fs::write(dir.path().join(name), content)?;
    }
    Ok(dir)
}

/// validate prints "<dir>: OK" for a clean directory, or "OK" on its own line
/// when a warning was logged (to stdout) after the directory name
fn passed(stdout: &str) -> bool {
    stdout
        .lines()
        .last()
        .is_some_and(|line| line == "OK" || line.ends_with(": OK"))
}

fn validate(args: &[&str], dir: &tempfile::TempDir) -> Result<String> {
    let out = cargo_bin_cmd!()
        .env("SCRIPT_DIR", ".")
        .arg(COMMAND)
        .args(args)
        .arg(dir.path())
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    Ok(String::from_utf8(out)?)
}

#[test]
fn mismatched_formats_are_refused_without_the_flag() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let dir = agent_dir(GROMACS)?;
    let stdout = validate(&[], &dir)?;
    assert!(!passed(&stdout), "{stdout}");
    assert!(stdout.contains("1 error"), "{stdout}");
    Ok(())
}

#[test]
fn mismatched_formats_pass_for_an_agent() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let dir = agent_dir(GROMACS)?;
    let stdout = validate(&["--agent-imported"], &dir)?;
    assert!(passed(&stdout), "{stdout}");
    Ok(())
}

#[test]
fn an_agent_may_leave_out_software_temperature_and_orcid() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let dir = agent_dir(NO_SOFTWARE)?;
    assert!(!passed(&validate(&[], &dir)?));
    let stdout = validate(&["--agent-imported"], &dir)?;
    assert!(passed(&stdout), "{stdout}");
    Ok(())
}

// --- the submitted PDB structure (mmCIF plan, question 2) ---

/// `validate --agent-imported` on the agent's files with the structure and
/// topology replaced
fn validate_structure(pdb: &str, psf_text: &str) -> Result<String> {
    let dir = agent_dir(GROMACS)?;
    std::fs::write(dir.path().join("6-chol_PC.pdb"), pdb)?;
    std::fs::write(dir.path().join("6-chol_PC.psf"), psf_text)?;
    validate(&["--agent-imported"], &dir)
}

#[test]
fn a_whole_structure_passes() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let stdout = validate_structure(&one_atom_pdb("9999.999"), &psf(1))?;
    assert!(passed(&stdout), "{stdout}");
    Ok(())
}

#[test]
fn an_overflowed_structure_is_refused_with_why() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let stdout = validate_structure(&one_atom_pdb("********"), &psf(1))?;
    assert!(!passed(&stdout), "{stdout}");
    assert!(stdout.contains("1 error"), "{stdout}");
    assert!(
        stdout.contains("6-chol_PC.pdb: 1 of 1 atoms have coordinates that do not fit"),
        "{stdout}"
    );
    assert!(stdout.contains("line 1: columns 47-54"), "{stdout}");
    Ok(())
}

#[test]
fn a_shifted_structure_is_refused() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let pdb = "ATOM      1  N   ALA A   1       0.000   0.000 10000.500  1.00  0.00           N  \n";
    let stdout = validate_structure(pdb, &psf(1))?;
    assert!(
        stdout.contains("line 1: columns 47-54 hold \" 10000.5\""),
        "{stdout}"
    );
    Ok(())
}

#[test]
fn a_structure_and_topology_of_different_sizes_are_refused() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let stdout = validate_structure(&one_atom_pdb("0.000"), &psf(2))?;
    assert!(
        stdout.contains(
            "6-chol_PC.pdb has 1 atoms (in its first model) but 6-chol_PC.psf has 2"
        ),
        "{stdout}"
    );
    Ok(())
}

#[test]
fn an_unreadable_topology_does_not_refuse_the_structure() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let stdout = validate_structure(&one_atom_pdb("0.000"), "x")?;
    assert!(passed(&stdout), "{stdout}");
    Ok(())
}

#[test]
fn an_empty_structure_is_refused() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let stdout = validate_structure("REMARK empty\nEND\n", &psf(1))?;
    assert!(
        stdout.contains("6-chol_PC.pdb has no ATOM or HETATM records"),
        "{stdout}"
    );
    Ok(())
}

// --- a submitted mmCIF structure (mdrepo-rs#141 part 1) ---

/// A one-atom mmCIF (label_* only) whose x is `x`
fn one_atom_mmcif(x: &str) -> String {
    format!(
        "data_s\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n\
         _atom_site.label_atom_id\n_atom_site.label_comp_id\n\
         _atom_site.label_asym_id\n_atom_site.label_seq_id\n\
         _atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
         ATOM 1 N ALA A 1 {x} 0.0 0.0\n#\n"
    )
}

fn gzip(text: &str) -> Result<Vec<u8>> {
    use std::io::Write;
    let mut e = flate2::write::GzEncoder::new(vec![], flate2::Compression::default());
    e.write_all(text.as_bytes())?;
    Ok(e.finish()?)
}

/// `validate --agent-imported` on the agent's files with the structure
/// declared as `name` (holding `bytes`) and the psf replaced
fn validate_mmcif(name: &str, bytes: &[u8], psf_text: &str) -> Result<String> {
    let dir = agent_dir(GROMACS)?;
    let toml = dir.path().join("mdrepo-metadata.toml");
    let text = std::fs::read_to_string(&toml)?.replace(
        "structure_file_name = \"6-chol_PC.pdb\"",
        &format!("structure_file_name = \"{name}\""),
    );
    assert!(text.contains(name));
    std::fs::write(&toml, text)?;
    std::fs::remove_file(dir.path().join("6-chol_PC.pdb"))?;
    std::fs::write(dir.path().join(name), bytes)?;
    std::fs::write(dir.path().join("6-chol_PC.psf"), psf_text)?;
    validate(&["--agent-imported"], &dir)
}

#[test]
fn a_whole_mmcif_passes() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    // a coordinate no PDB can hold
    for name in ["6-chol_PC.cif", "6-chol_PC.mmcif"] {
        let stdout =
            validate_mmcif(name, one_atom_mmcif("12345.678").as_bytes(), &psf(1))?;
        assert!(passed(&stdout), "{name}: {stdout}");
    }
    Ok(())
}

#[test]
fn a_gzipped_mmcif_passes() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    for name in ["6-chol_PC.cif.gz", "6-chol_PC.mmcif.gz"] {
        let stdout = validate_mmcif(name, &gzip(&one_atom_mmcif("1.0"))?, &psf(1))?;
        assert!(passed(&stdout), "{name}: {stdout}");
    }
    Ok(())
}

#[test]
fn an_mmcif_and_topology_of_different_sizes_are_refused() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let stdout =
        validate_mmcif("6-chol_PC.cif.gz", &gzip(&one_atom_mmcif("1.0"))?, &psf(2))?;
    assert!(!passed(&stdout), "{stdout}");
    assert!(
        stdout.contains(
            "6-chol_PC.cif.gz has 1 atoms (in its first model) but 6-chol_PC.psf has 2"
        ),
        "{stdout}"
    );
    Ok(())
}

#[test]
fn an_mmcif_coordinate_that_is_not_a_number_is_refused() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let stdout =
        validate_mmcif("6-chol_PC.cif", one_atom_mmcif("?").as_bytes(), &psf(1))?;
    assert!(!passed(&stdout), "{stdout}");
    assert!(
        stdout.contains(
            "6-chol_PC.cif: 1 of 1 atoms have a coordinate that is not a number"
        ),
        "{stdout}"
    );
    Ok(())
}

#[test]
fn a_small_molecule_cif_is_refused() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let cif = "data_x\nloop_\n_atom_site_label\n_atom_site_fract_x\nC1 0.1\n";
    let stdout = validate_mmcif("6-chol_PC.cif", cif.as_bytes(), &psf(1))?;
    assert!(!passed(&stdout), "{stdout}");
    assert!(
        stdout.contains("small-molecule CIF, not an mmCIF"),
        "{stdout}"
    );
    Ok(())
}

#[test]
fn a_gz_that_is_not_gzip_is_refused() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let stdout = validate_mmcif(
        "6-chol_PC.cif.gz",
        one_atom_mmcif("1.0").as_bytes(),
        &psf(1),
    )?;
    assert!(!passed(&stdout), "{stdout}");
    assert!(
        stdout.contains("could not decompress 6-chol_PC.cif.gz"),
        "{stdout}"
    );
    Ok(())
}

#[test]
fn another_gzipped_structure_is_still_refused() -> Result<()> {
    if !have_uv() {
        eprintln!("skipped: no uv");
        return Ok(());
    }
    let stdout =
        validate_mmcif("6-chol_PC.pdb.gz", &gzip(&one_atom_pdb("0.000"))?, &psf(1))?;
    assert!(!passed(&stdout), "{stdout}");
    assert!(
        stdout.contains("\".gz\" is not a structure format"),
        "{stdout}"
    );
    Ok(())
}
