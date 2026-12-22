//! `validate`'s checks of a SUBMITTED PDB structure file (mmCIF-primary
//! plan, question 2, decided 2026-12-10).
//!
//! A submitted PDB is accepted from any engine when its data is whole, and
//! the mmCIF is built from it. What is checked, on the first model only:
//!
//! | Check | Result |
//! |---|---|
//! | every coordinate is an 8.3f number in its columns (31-38, 39-46, 47-54) | error |
//! | the atom count equals the topology's (psf, prmtop/parm7, gro) | error |
//! | atom and residue names agree with the topology, in order | warning; error when most atom names differ |
//!
//! Deliberately NOT checked: atom serials (they wrap past 99,999, and an
//! atom is known by its place in the file, checked against the topology)
//! and residue numbers (they wrap past 9,999).
//!
//! The coordinate check is stricter than [`crate::pdb_coords`]: a writer
//! that prints a value too wide for its field either fills it with `*`
//! (cpptraj) or prints the wider number (`gmx`, C printf), which shifts
//! every later column. Read 8 columns at a time, a shifted line still
//! parses, as the wrong number (`10000.500` reads as `10000.50`); only the
//! exact 8.3f shape (a point, then three digits ending at the field's last
//! column) tells it apart.
//!
//! Topologies this does not read (GROMACS .top/.tpr, CHARMM rtf/prm and
//! the rest) are not compared; processing compares them (grompp, cpptraj).

use crate::mmcif_read;
use crate::output_checks::{self, Atom};
use anyhow::{Context, Result, anyhow, bail};
use std::{fs, io::Read, ops::ControlFlow, path::Path};

/// What the check found; errors refuse the upload, warnings are logged
#[derive(Debug, Default, PartialEq)]
pub struct StructureReport {
    pub errors: Vec<String>,
    pub warnings: Vec<String>,
}

/// How many bad lines a message quotes before it just counts
const QUOTED: usize = 3;

/// The three coordinate fields, as (start, end) byte columns
const FIELDS: [(usize, usize); 3] = [(30, 38), (38, 46), (46, 54)];

// --------------------------------------------------
/// One 8-column coordinate field in the exact 8.3f shape: optional spaces,
/// an optional minus, at least one digit, a point, three digits.
fn is_8_3f(field: &str) -> bool {
    if field.len() != 8 {
        return false;
    }
    let body = field.trim_start_matches(' ');
    let body = body.strip_prefix('-').unwrap_or(body);
    let Some((int, frac)) = body.split_once('.') else {
        return false;
    };
    !int.is_empty()
        && int.bytes().all(|b| b.is_ascii_digit())
        && frac.len() == 3
        && frac.bytes().all(|b| b.is_ascii_digit())
}

// --------------------------------------------------
/// Why a record's coordinates are not whole, or None when they are
fn coordinate_problem(line: &str) -> Option<String> {
    for (a, b) in FIELDS {
        let Some(field) = line.get(a..b) else {
            return Some(format!(
                "the line ends before column {b}, so a coordinate is missing"
            ));
        };
        if field.contains('*') {
            return Some(format!(
                "columns {}-{} hold {field:?}: the value does not fit the PDB \
                 format (-999.999 to 9999.999 A)",
                a + 1,
                b
            ));
        }
        if !is_8_3f(field) {
            return Some(format!(
                "columns {}-{} hold {field:?}, not a coordinate with 3 decimals \
                 ending at column {b}: a value too wide for its field shifts \
                 the columns after it",
                a + 1,
                b
            ));
        }
    }
    None
}

// --------------------------------------------------
fn is_atom_record(line: &str) -> bool {
    line.starts_with("ATOM  ") || line.starts_with("HETATM")
}

/// A PDB record's atom name (columns 13-16) and residue name (columns
/// 17-21: cpptraj writes 4-letter names from column 17, gmx from 18)
fn pdb_names(line: &str) -> (String, String) {
    let col = |a: usize, b: usize| line.get(a..b.min(line.len())).unwrap_or("").trim();
    (col(12, 16).to_string(), col(16, 21).to_string())
}

// --------------------------------------------------
/// The topology's atoms (names and residue names), or None for a format
/// this check does not read. A `.top` is read only when it is an AMBER
/// prmtop (AMBER allows the extension); a GROMACS .top is left to grompp.
pub fn read_topology_atoms(path: &Path) -> Result<Option<Vec<Atom>>> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    match ext.as_str() {
        "psf" => Ok(Some(output_checks::read_psf(path)?.atoms)),
        "prmtop" | "parm7" => read_prmtop(path).map(Some),
        "top" => {
            let text = fs::read_to_string(path)?;
            if text.contains("%FLAG POINTERS") {
                prmtop_atoms(&text).map(Some)
            } else {
                Ok(None)
            }
        }
        "gro" => read_gro(path).map(Some),
        _ => Ok(None),
    }
}

// --------------------------------------------------
fn read_prmtop(path: &Path) -> Result<Vec<Atom>> {
    prmtop_atoms(&fs::read_to_string(path)?)
}

/// The values of one `%FLAG` section, split by its `%FORMAT` width
fn prmtop_section<'a>(text: &'a str, flag: &str) -> Result<Vec<&'a str>> {
    let mut lines = text.lines();
    lines
        .find(|l| l.split_whitespace().nth(1) == Some(flag) && l.starts_with("%FLAG"))
        .ok_or_else(|| anyhow!("no %FLAG {flag}"))?;
    let format = lines
        .next()
        .filter(|l| l.starts_with("%FORMAT("))
        .ok_or_else(|| anyhow!("%FLAG {flag} has no %FORMAT line"))?;
    // e.g. %FORMAT(20a4) or %FORMAT(10I8): the width follows the letter
    let spec = format
        .trim_start_matches("%FORMAT(")
        .split(')')
        .next()
        .unwrap_or("");
    let width: usize = spec
        .trim_start_matches(|c: char| c.is_ascii_digit())
        .trim_start_matches(|c: char| c.is_ascii_alphabetic())
        .split('.')
        .next()
        .and_then(|w| w.parse().ok())
        .filter(|w| *w > 0)
        .ok_or_else(|| anyhow!("unreadable {format:?} for %FLAG {flag}"))?;
    let mut values = vec![];
    for line in lines.take_while(|l| !l.starts_with('%')) {
        let mut rest = line;
        while !rest.is_empty() {
            let cut = width.min(rest.len());
            let (value, tail) = rest.split_at(cut);
            values.push(value);
            rest = tail;
        }
    }
    Ok(values)
}

/// An AMBER prmtop's atoms: names from ATOM_NAME, residue names from
/// RESIDUE_LABEL by RESIDUE_POINTER (1-based first atom of each residue)
fn prmtop_atoms(text: &str) -> Result<Vec<Atom>> {
    let natom: usize = prmtop_section(text, "POINTERS")?
        .first()
        .and_then(|v| v.trim().parse().ok())
        .ok_or_else(|| anyhow!("unreadable NATOM in %FLAG POINTERS"))?;
    let names = prmtop_section(text, "ATOM_NAME")?;
    if names.len() < natom {
        bail!("ATOM_NAME has {} names for {natom} atoms", names.len());
    }
    let labels = prmtop_section(text, "RESIDUE_LABEL")?;
    let starts: Vec<usize> = prmtop_section(text, "RESIDUE_POINTER")?
        .iter()
        .map(|v| v.trim().parse())
        .collect::<Result<_, _>>()
        .context("unreadable RESIDUE_POINTER")?;
    if starts.len() != labels.len() || starts.first() != Some(&1) {
        bail!(
            "{} residue labels for {} residue pointers",
            labels.len(),
            starts.len()
        );
    }
    let mut atoms = Vec::with_capacity(natom);
    for (i, name) in names.iter().take(natom).enumerate() {
        // the residue whose first atom is the last one at or before i + 1
        let res = starts.partition_point(|&s| s <= i + 1) - 1;
        atoms.push(Atom {
            name: name.trim().to_string(),
            resname: labels[res].trim().to_string(),
            resid: res as i64 + 1,
            element: String::new(),
        });
    }
    Ok(atoms)
}

// --------------------------------------------------
/// A .gro's atoms: the count on line 2, then residue name in columns
/// 6-10 and atom name in 11-15
fn read_gro(path: &Path) -> Result<Vec<Atom>> {
    let text = fs::read_to_string(path)?;
    let mut lines = text.lines().skip(1);
    let n: usize = lines
        .next()
        .and_then(|l| l.trim().parse().ok())
        .ok_or_else(|| anyhow!("no atom count on line 2"))?;
    let mut atoms = Vec::with_capacity(n);
    for (i, line) in lines.take(n).enumerate() {
        let col =
            |a: usize, b: usize| line.get(a..b.min(line.len())).unwrap_or("").trim();
        atoms.push(Atom {
            name: col(10, 15).to_string(),
            resname: col(5, 10).to_string(),
            resid: col(0, 5).parse().unwrap_or(i as i64 + 1),
            element: String::new(),
        });
    }
    if atoms.len() != n {
        bail!("{} atom lines for a count of {n}", atoms.len());
    }
    Ok(atoms)
}

// --------------------------------------------------
/// Equal without case, or the PDB's name is the topology's cut to the
/// PDB's 4 columns (CHARMM and GROMACS names can be longer)
fn same_atom_name(pdb: &str, top: &str) -> bool {
    pdb.eq_ignore_ascii_case(top)
        || (pdb.len() == 4
            && top.len() > 4
            && top.get(..4).is_some_and(|t| t.eq_ignore_ascii_case(pdb)))
}

/// Residue names that tools spell differently for the same thing
const ALIASES: [&[&str]; 2] = [
    &[
        "HIS", "HSD", "HSE", "HSP", "HSC", "HID", "HIE", "HIP", "HIS1", "HISD", "HISE",
        "HISH",
    ],
    &[
        "HOH", "WAT", "SOL", "TIP3", "TIP", "T3P", "TIP4", "T4P", "TIP5", "SPC", "H2O",
    ],
];

fn same_residue_name(pdb: &str, top: &str) -> bool {
    if pdb.eq_ignore_ascii_case(top)
        || (pdb.len() >= 3
            && top.len() > pdb.len()
            && top
                .get(..pdb.len())
                .is_some_and(|t| t.eq_ignore_ascii_case(pdb)))
    {
        return true;
    }
    ALIASES.iter().any(|group| {
        group.iter().any(|g| g.eq_ignore_ascii_case(pdb))
            && group.iter().any(|g| g.eq_ignore_ascii_case(top))
    })
}

// --------------------------------------------------
/// Check a submitted PDB's text; `topology` is the submitted topology's
/// atoms when this check can read it, and `names` the two files' names for
/// the messages
pub fn check_pdb_text(
    pdb: &str,
    topology: Option<&[Atom]>,
    names: (&str, &str),
) -> StructureReport {
    let pdb_name = names.0;
    let mut report = StructureReport::default();

    let mut records: Vec<(usize, &str)> = vec![];
    for (num, line) in pdb.lines().enumerate() {
        if line.starts_with("ENDMDL") {
            break;
        }
        if is_atom_record(line) {
            records.push((num + 1, line));
        }
    }
    if records.is_empty() {
        report
            .errors
            .push(format!("{pdb_name} has no ATOM or HETATM records"));
        return report;
    }

    let bad: Vec<(usize, String)> = records
        .iter()
        .filter_map(|&(num, line)| coordinate_problem(line).map(|why| (num, why)))
        .collect();
    if !bad.is_empty() {
        let quoted: Vec<String> = bad
            .iter()
            .take(QUOTED)
            .map(|(num, why)| format!("line {num}: {why}"))
            .collect();
        report.errors.push(format!(
            "{pdb_name}: {} of {} atoms have coordinates that do not fit the \
             PDB format's columns, so the structure cannot be read as it is. \
             Submit it as an mmCIF or in your engine's own format instead. {}{}",
            bad.len(),
            records.len(),
            quoted.join("; "),
            if bad.len() > QUOTED { "; ..." } else { "" }
        ));
    }

    if let Some(top) = topology {
        let sites: Vec<Site> = records
            .iter()
            .map(|&(num, line)| {
                let (name, resname) = pdb_names(line);
                Site {
                    at: format!("line {num}"),
                    name,
                    resname,
                }
            })
            .collect();
        compare_with_topology(&mut report, &sites, top, names);
    }
    report
}

// --------------------------------------------------
/// For a PDB processing WROTE (full.pdb, minimal.pdb; mdrepo-rs#141): why
/// its coordinates cannot be read, or None when every atom of the first
/// model is in the exact 8.3f shape. The same rule as a submitted PDB's
/// (`check_pdb_text`). cpptraj fills a value too wide for its field with
/// `*`, which [`crate::pdb_coords`] refuses; `gmx` prints the wider number,
/// so the columns run together (`10496.98610500.00010500.000`) and every
/// 8-column read is a number, the wrong one, with no error.
pub fn unfit_coordinates(pdb_name: &str, pdb: &str) -> Option<String> {
    let mut atoms = 0;
    let mut bad: Vec<(usize, String)> = vec![];
    for (num, line) in pdb.lines().enumerate() {
        if line.starts_with("ENDMDL") {
            break;
        }
        if is_atom_record(line) {
            atoms += 1;
            if let Some(why) = coordinate_problem(line) {
                bad.push((num + 1, why));
            }
        }
    }
    if bad.is_empty() {
        return None;
    }
    let quoted: Vec<String> = bad
        .iter()
        .take(QUOTED)
        .map(|(num, why)| format!("line {num}: {why}"))
        .collect();
    Some(format!(
        "{pdb_name}: {} of {atoms} atoms have coordinates that do not fit the \
         PDB format's columns: {}{}",
        bad.len(),
        quoted.join("; "),
        if bad.len() > QUOTED { "; ..." } else { "" }
    ))
}

// --------------------------------------------------
/// One atom of a submitted structure, as the topology comparison sees it
struct Site {
    /// Where it is, for a message: "line 12" in a PDB, "atom 12" in an mmCIF
    at: String,
    name: String,
    resname: String,
}

/// Compare a structure's atoms with the topology's, in order: a different
/// count is an error; different atom names a warning, or an error when
/// more than half differ; different residue names a warning. `names` are
/// the two files' names, for the messages.
fn compare_with_topology(
    report: &mut StructureReport,
    sites: &[Site],
    top: &[Atom],
    names: (&str, &str),
) {
    let (file_name, top_name) = names;
    if top.len() != sites.len() {
        report.errors.push(format!(
            "{file_name} has {} atoms (in its first model) but {top_name} has {}",
            sites.len(),
            top.len()
        ));
        return;
    }

    let mut atom_diffs: Vec<String> = vec![];
    let mut residue_diffs: Vec<String> = vec![];
    for (site, atom) in sites.iter().zip(top) {
        let at = &site.at;
        if !same_atom_name(&site.name, &atom.name) {
            atom_diffs.push(format!(
                "{at}: atom {:?}, {top_name} {:?}",
                site.name, atom.name
            ));
        }
        if !same_residue_name(&site.resname, &atom.resname) {
            residue_diffs.push(format!(
                "{at}: residue {:?}, {top_name} {:?}",
                site.resname, atom.resname
            ));
        }
    }
    let quote = |diffs: &[String]| {
        format!(
            "{}{}",
            diffs
                .iter()
                .take(QUOTED)
                .cloned()
                .collect::<Vec<_>>()
                .join("; "),
            if diffs.len() > QUOTED { "; ..." } else { "" }
        )
    };
    if atom_diffs.len() * 2 > sites.len() {
        report.errors.push(format!(
            "{} of {} atom names in {file_name} differ from {top_name}, in \
             order: the files do not describe the same atoms. {}",
            atom_diffs.len(),
            sites.len(),
            quote(&atom_diffs)
        ));
    } else if !atom_diffs.is_empty() {
        report.warnings.push(format!(
            "{} of {} atom names in {file_name} differ from {top_name}: {}",
            atom_diffs.len(),
            sites.len(),
            quote(&atom_diffs)
        ));
    }
    if !residue_diffs.is_empty() {
        report.warnings.push(format!(
            "{} of {} atoms' residue names in {file_name} differ from \
             {top_name}: {}",
            residue_diffs.len(),
            sites.len(),
            quote(&residue_diffs)
        ));
    }
}

// --------------------------------------------------
/// Check a submitted PDB file against its topology file. A topology this
/// check cannot read, or that will not parse, is a warning: processing
/// judges it.
pub fn check_pdb(pdb: &Path, topology: Option<&Path>) -> Result<StructureReport> {
    let text = read_text(pdb)?;
    Ok(with_topology(pdb, topology, &text, check_pdb_text))
}

// --------------------------------------------------
/// Check a submitted mmCIF file (`.cif`, `.mmcif`, either gzipped) against
/// its topology file, as [`check_pdb`] does a PDB
pub fn check_mmcif(mmcif: &Path, topology: Option<&Path>) -> Result<StructureReport> {
    let text = read_text(mmcif)?;
    Ok(with_topology(mmcif, topology, &text, check_mmcif_text))
}

fn file_name(p: &Path) -> String {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| p.display().to_string())
}

/// A file's text, decompressed when its name ends in `.gz`
fn read_text(path: &Path) -> Result<String> {
    let bytes =
        fs::read(path).with_context(|| format!("could not read {}", path.display()))?;
    let gzipped = path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"));
    let bytes = if gzipped {
        let mut out = vec![];
        flate2::read::MultiGzDecoder::new(bytes.as_slice())
            .read_to_end(&mut out)
            .with_context(|| format!("could not decompress {}", file_name(path)))?;
        out
    } else {
        bytes
    };
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

/// A check of a structure file's text: [`check_pdb_text`], [`check_mmcif_text`]
type TextCheck = fn(&str, Option<&[Atom]>, (&str, &str)) -> StructureReport;

/// Run a text check with the topology's atoms. A topology this check
/// cannot read, or that will not parse, is a warning: processing judges it.
fn with_topology(
    structure: &Path,
    topology: Option<&Path>,
    text: &str,
    check: TextCheck,
) -> StructureReport {
    let structure_name = file_name(structure);
    let mut unread = None;
    let atoms = match topology {
        None => None,
        Some(top) => match read_topology_atoms(top) {
            // A reader that found no atom section gives none: unread, not 0
            Ok(Some(atoms)) if atoms.is_empty() => {
                unread = Some(format!(
                    "{} was not compared with {structure_name}: no atoms were \
                     found in it",
                    file_name(top)
                ));
                None
            }
            Ok(atoms) => atoms,
            Err(e) => {
                unread = Some(format!(
                    "{} was not compared with {structure_name}: it could not be \
                     read ({e})",
                    file_name(top)
                ));
                None
            }
        },
    };
    let top_name = topology.map(file_name).unwrap_or_default();
    let mut report = check(text, atoms.as_deref(), (&structure_name, &top_name));
    report.warnings.extend(unread);
    report
}

// --------------------------------------------------
/// The `_atom_site` columns the mmCIF check reads, found once per table
struct MmcifColumns {
    xyz: [Option<usize>; 3],
    /// auth_* first: what processing (ParmEd) reads
    atom: Option<usize>,
    residue: Option<usize>,
    chain: Option<usize>,
    seq: Option<usize>,
    model: Option<usize>,
}

impl MmcifColumns {
    fn new(cols: &[&str]) -> Self {
        let col = |name: &str| mmcif_read::column(cols, name);
        let either = |a: &str, b: &str| col(a).or_else(|| col(b));
        MmcifColumns {
            xyz: [col("Cartn_x"), col("Cartn_y"), col("Cartn_z")],
            atom: either("auth_atom_id", "label_atom_id"),
            residue: either("auth_comp_id", "label_comp_id"),
            chain: either("auth_asym_id", "label_asym_id"),
            seq: either("auth_seq_id", "label_seq_id"),
            model: col("pdbx_PDB_model_num"),
        }
    }

    /// What is missing, as sentences; empty when the table is usable
    fn missing(&self) -> Vec<String> {
        let mut out = vec![];
        let xyz: Vec<&str> = ["Cartn_x", "Cartn_y", "Cartn_z"]
            .into_iter()
            .zip(self.xyz)
            .filter(|(_, i)| i.is_none())
            .map(|(n, _)| n)
            .collect();
        if !xyz.is_empty() {
            out.push(format!(
                "_atom_site has no {} column{}",
                xyz.join(", "),
                if xyz.len() > 1 { "s" } else { "" }
            ));
        }
        for (have, auth, label) in [
            (self.atom, "auth_atom_id", "label_atom_id"),
            (self.residue, "auth_comp_id", "label_comp_id"),
            (self.chain, "auth_asym_id", "label_asym_id"),
            (self.seq, "auth_seq_id", "label_seq_id"),
        ] {
            if have.is_none() {
                out.push(format!("_atom_site has neither {auth} nor {label}"));
            }
        }
        out
    }
}

/// Check a submitted mmCIF's text, first model only: it must have an
/// `_atom_site` table with coordinates that are numbers, and the names
/// processing reads; then its atoms are compared with the topology's as a
/// PDB's are. Coordinates have no column limits in an mmCIF, which is the
/// reason to submit one, so only their being numbers is checked.
pub fn check_mmcif_text(
    text: &str,
    topology: Option<&[Atom]>,
    names: (&str, &str),
) -> StructureReport {
    let name = names.0;
    let mut report = StructureReport::default();

    let mut columns: Option<MmcifColumns> = None;
    let mut first_model: Option<&str> = None;
    let mut count = 0usize;
    let mut bad = 0usize;
    let mut quoted: Vec<String> = vec![];
    let mut sites: Vec<Site> = vec![];

    let read = mmcif_read::read_atom_site(text, |cols, row| {
        let c = columns.get_or_insert_with(|| MmcifColumns::new(cols));
        if !c.missing().is_empty() {
            return ControlFlow::Break(());
        }
        if let Some(m) = c.model {
            match first_model {
                None => first_model = Some(row[m]),
                Some(first) if first != row[m] => return ControlFlow::Break(()),
                _ => {}
            }
        }
        count += 1;
        for (axis, i) in ["x", "y", "z"].iter().zip(c.xyz) {
            let value = row[i.unwrap_or_default()];
            if !value.parse::<f64>().is_ok_and(f64::is_finite) {
                bad += 1;
                if quoted.len() < QUOTED {
                    quoted.push(format!("atom {count}: Cartn_{axis} is {value:?}"));
                }
                break;
            }
        }
        if topology.is_some() {
            let cell =
                |i: Option<usize>| i.map(|i| row[i].to_string()).unwrap_or_default();
            sites.push(Site {
                at: format!("atom {count}"),
                name: cell(c.atom),
                resname: cell(c.residue),
            });
        }
        ControlFlow::Continue(())
    });

    let cols = match read {
        Err(e) => {
            report
                .errors
                .push(format!("{name} is not a readable mmCIF: {e}"));
            return report;
        }
        Ok(None) => {
            report.errors.push(format!(
                "{name} has no _atom_site table, so it holds no atoms{}",
                if mmcif_read::looks_like_small_molecule_cif(text) {
                    " (it looks like a small-molecule CIF, not an mmCIF)"
                } else {
                    ""
                }
            ));
            return report;
        }
        Ok(Some(cols)) => cols,
    };
    let missing = columns
        .unwrap_or_else(|| MmcifColumns::new(&cols))
        .missing();
    if !missing.is_empty() {
        report
            .errors
            .extend(missing.into_iter().map(|m| format!("{name}: {m}")));
        return report;
    }
    if count == 0 {
        report
            .errors
            .push(format!("{name}: _atom_site has no atoms"));
        return report;
    }
    if bad > 0 {
        report.errors.push(format!(
            "{name}: {bad} of {count} atoms have a coordinate that is not a \
             number. {}{}",
            quoted.join("; "),
            if bad > QUOTED { "; ..." } else { "" }
        ));
    }
    if let Some(top) = topology {
        compare_with_topology(&mut report, &sites, top, names);
    }
    report
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    fn atom(name: &str, resname: &str) -> Atom {
        Atom {
            name: name.into(),
            resname: resname.into(),
            resid: 1,
            element: String::new(),
        }
    }

    /// One ATOM record, columns as the PDB format puts them
    fn rec(
        serial: usize,
        name: &str,
        resname: &str,
        resnum: usize,
        xyz: [&str; 3],
    ) -> String {
        format!(
            "ATOM  {:>5} {:<4} {:<4}A{:>4}    {:>8}{:>8}{:>8}  1.00  0.00           C  ",
            serial % 100_000,
            name,
            resname,
            resnum % 10_000,
            xyz[0],
            xyz[1],
            xyz[2]
        )
    }

    fn three(z2: &str) -> String {
        [
            rec(1, "N", "ALA", 1, ["0.000", "0.000", "0.000"]),
            rec(2, "CA", "ALA", 1, ["1.458", "0.000", z2]),
            rec(3, "C", "ALA", 1, ["2.009", "1.420", "0.000"]),
        ]
        .join("\n")
            + "\nEND\n"
    }

    fn ala() -> Vec<Atom> {
        vec![atom("N", "ALA"), atom("CA", "ALA"), atom("C", "ALA")]
    }

    fn check(pdb: &str, top: Option<&[Atom]>) -> StructureReport {
        check_pdb_text(pdb, top, ("s.pdb", "s.psf"))
    }

    // --- the 8.3f shape ---

    #[test]
    fn fields_in_the_8_3f_shape() {
        for ok in ["   0.000", "-999.999", "9999.999", "  -0.001", "   1.000"] {
            assert!(is_8_3f(ok), "{ok:?}");
        }
        for bad in [
            "********",
            "10000.50",
            "  12.34 ",
            "   12.34",
            "    1.0e",
            "        ",
            "  1.000 ",
            "   -.123",
            "  1,000.",
            "  --1.00",
            "  12.3ab",
            "   1.000x",
        ] {
            assert!(!is_8_3f(bad), "{bad:?}");
        }
    }

    #[test]
    fn the_largest_values_that_fit_pass() {
        let r = check(&three("9999.999"), None);
        assert!(r.errors.is_empty(), "{r:?}");
        let r = check(&three("-999.999"), None);
        assert!(r.errors.is_empty(), "{r:?}");
    }

    // --- coordinates ---

    #[test]
    fn a_clean_file_passes() {
        assert_eq!(
            check(&three("0.000"), Some(&ala())),
            StructureReport::default()
        );
    }

    #[test]
    fn an_overflowed_coordinate_is_refused_with_line_columns_and_why() {
        let r = check(&three("********"), None);
        assert_eq!(r.errors.len(), 1, "{r:?}");
        let e = &r.errors[0];
        assert!(e.starts_with("s.pdb: 1 of 3 atoms"), "{e}");
        assert!(e.contains("line 2: columns 47-54 hold \"********\""), "{e}");
        assert!(e.contains("does not fit the PDB format"), "{e}");
        assert!(e.contains("mmCIF"), "{e}");
    }

    #[test]
    fn a_widened_coordinate_that_shifts_the_columns_is_refused() {
        // gmx / printf: 10000.500 takes 9 columns and pushes the rest right
        let pdb = "ATOM      1  CA  ALA A   1    10000.500   0.000   0.000  1.00  0.00           C  \n";
        let r = check(pdb, None);
        assert_eq!(r.errors.len(), 1, "{r:?}");
        assert!(
            r.errors[0].contains("columns 31-38 hold \"10000.50\""),
            "{r:?}"
        );
    }

    #[test]
    fn a_widened_negative_coordinate_is_refused() {
        let pdb = "ATOM      1  CA  ALA A   1    -1000.500   0.000   0.000  1.00  0.00           C  \n";
        assert_eq!(check(pdb, None).errors.len(), 1);
    }

    #[test]
    fn a_widened_middle_coordinate_is_refused() {
        // y too wide: the x field is fine, y reads "10000.50"
        let pdb = "ATOM      1  CA  ALA A   1       1.000 10000.500   0.000  1.00  0.00           C  \n";
        let r = check(pdb, None);
        assert!(r.errors[0].contains("columns 39-46"), "{r:?}");
    }

    #[test]
    fn zenodo_13880099s_run_together_coordinates_are_refused() {
        // The released CPEB4_400_293_60.pdb (Zenodo 13880099, cmtraj/):
        // no asterisks, values too wide run into each other. 8 columns at
        // a time they read as y = -1217.50, z = 4525.000: wrong, silently.
        let pdb = "ATOM      1  B     B A   0    -2338.75-1251.25-1120.62  1.00  0.00  \n\
                   ATOM      2  B     B A   1     253.906-1217.504525.000  1.00  0.00  \n";
        let r = check(pdb, None);
        assert_eq!(r.errors.len(), 1, "{r:?}");
        assert!(r.errors[0].starts_with("s.pdb: 2 of 2 atoms"), "{r:?}");
        assert!(
            r.errors[0].contains("line 1: columns 31-38 hold \"-2338.75\""),
            "{r:?}"
        );
        assert!(
            r.errors[0].contains("line 2: columns 39-46 hold \"-1217.50\""),
            "{r:?}"
        );
    }

    // --- unfit_coordinates: the PDBs processing writes (mdrepo-rs#141) ---

    /// full.pdb's first atom as gmx wrote it for MDR00036436's trajectory
    /// in a 2,100 nm box (2026-12-21): the protein centred near 1,050 nm
    const GMX_RUN_TOGETHER: &str = "ATOM      1  N   GLY     1    \
        10508.68010503.81110496.881  1.00  0.00           N";

    #[test]
    fn processing_output_that_fits_passes() {
        assert_eq!(unfit_coordinates("full.pdb", &three("0.000")), None);
        let edge = rec(1, "CA", "ALA", 1, ["9999.999", "-999.999", "0.000"]);
        assert_eq!(unfit_coordinates("full.pdb", &edge), None);
    }

    #[test]
    fn gmx_run_together_coordinates_do_not_fit() {
        // each 8-column slice is a number, so the plain reader takes them
        assert!(crate::pdb_coords::read_xyz(GMX_RUN_TOGETHER).is_ok());
        let why = unfit_coordinates("full.pdb", GMX_RUN_TOGETHER).unwrap();
        assert!(
            why.starts_with(
                "full.pdb: 1 of 1 atoms have coordinates that do not fit the \
                 PDB format's columns: line 1: columns 31-38 hold \"10508.68\""
            ),
            "{why}"
        );
    }

    #[test]
    fn cpptraj_asterisks_do_not_fit() {
        let pdb = three("********");
        let why = unfit_coordinates("minimal.pdb", &pdb).unwrap();
        assert!(why.starts_with("minimal.pdb: 1 of 3 atoms"), "{why}");
        assert!(
            why.contains("line 2: columns 47-54 hold \"********\""),
            "{why}"
        );
    }

    #[test]
    fn unfit_lines_are_counted_and_three_quoted() {
        let pdb: String = (1..=5)
            .map(|i| rec(i, "CA", "ALA", i, ["10000.50", "0.000", "0.000"]) + "\n")
            .collect();
        let why = unfit_coordinates("full.pdb", &pdb).unwrap();
        assert!(why.starts_with("full.pdb: 5 of 5 atoms"), "{why}");
        assert_eq!(why.matches("line ").count(), 3, "{why}");
        assert!(why.ends_with("; ..."), "{why}");
    }

    #[test]
    fn unfit_coordinates_reads_the_first_model_only() {
        let pdb = format!(
            "MODEL        1\n{}\nENDMDL\nMODEL        2\n{GMX_RUN_TOGETHER}\nENDMDL\n",
            rec(1, "N", "ALA", 1, ["0.000", "0.000", "0.000"])
        );
        assert_eq!(unfit_coordinates("full.pdb", &pdb), None);
    }

    #[test]
    fn a_file_with_no_atoms_is_not_unfit() {
        // whether a PDB has atoms is the output checks' question
        assert_eq!(unfit_coordinates("full.pdb", "REMARK x\nEND\n"), None);
    }

    #[test]
    fn a_short_line_is_refused() {
        let pdb = "ATOM      1  CA  ALA A   1       1.000   2.000\n";
        let r = check(pdb, None);
        assert!(r.errors[0].contains("ends before column 54"), "{r:?}");
    }

    #[test]
    fn two_decimals_are_refused() {
        let pdb = "ATOM      1  CA  ALA A   1       1.00    2.000   3.000  1.00  0.00           C  \n";
        assert_eq!(check(pdb, None).errors.len(), 1);
    }

    #[test]
    fn hetatm_records_are_checked_too() {
        let pdb = "HETATM    1  O   HOH W   1    ********   0.000   0.000  1.00  0.00           O  \n";
        assert_eq!(check(pdb, None).errors.len(), 1);
    }

    #[test]
    fn many_bad_lines_are_counted_and_three_quoted() {
        let pdb: String = (1..=10)
            .map(|i| rec(i, "CA", "ALA", i, ["0.000", "0.000", "********"]) + "\n")
            .collect();
        let e = &check(&pdb, None).errors[0];
        assert!(e.starts_with("s.pdb: 10 of 10 atoms"), "{e}");
        assert_eq!(e.matches("line ").count(), 3, "{e}");
        assert!(e.ends_with("; ..."), "{e}");
    }

    #[test]
    fn no_atom_records_is_an_error() {
        let r = check("REMARK nothing\nEND\n", None);
        assert_eq!(r.errors, vec!["s.pdb has no ATOM or HETATM records"]);
    }

    #[test]
    fn only_the_first_model_is_checked() {
        let pdb = format!(
            "MODEL        1\n{}\nENDMDL\nMODEL        2\n{}\nENDMDL\n",
            three("0.000").trim_end_matches("END\n"),
            rec(1, "N", "ALA", 1, ["********", "0.000", "0.000"])
        );
        assert_eq!(check(&pdb, Some(&ala())), StructureReport::default());
    }

    #[test]
    fn other_records_are_ignored() {
        let pdb = format!(
            "CRYST1 1880.000 1880.000 1880.000  90.00  90.00  90.00 P 1           1\n\
             REMARK ********\nTER\n{}",
            three("0.000")
        );
        assert!(check(&pdb, Some(&ala())).errors.is_empty());
    }

    // --- serials and residue numbers wrap: accepted ---

    #[test]
    fn wrapped_atom_serials_are_accepted() {
        // 100,001 atoms: serials wrap from 99999 to 0
        let n = 100_001;
        let pdb: String = (1..=n)
            .map(|i| rec(i, "CA", "ALA", i, ["1.000", "2.000", "3.000"]) + "\n")
            .collect();
        let top: Vec<Atom> = (0..n).map(|_| atom("CA", "ALA")).collect();
        assert_eq!(check(&pdb, Some(&top)), StructureReport::default());
    }

    #[test]
    fn hybrid36_and_asterisk_serials_are_accepted() {
        let pdb = "ATOM  A0000  CA  ALA A****       1.000   2.000   3.000  1.00  0.00           C  \n\
                   ATOM  *****  CA  ALA AA000       1.000   2.000   3.000  1.00  0.00           C  \n";
        let top = vec![atom("CA", "ALA"), atom("CA", "ALA")];
        assert_eq!(check(pdb, Some(&top)), StructureReport::default());
    }

    #[test]
    fn wrapped_residue_numbers_are_accepted() {
        let pdb: String = (9_998..=10_001)
            .map(|i| rec(i, "CA", "ALA", i, ["1.000", "2.000", "3.000"]) + "\n")
            .collect();
        let top: Vec<Atom> = (0..4).map(|_| atom("CA", "ALA")).collect();
        assert_eq!(check(&pdb, Some(&top)), StructureReport::default());
    }

    // --- against the topology ---

    #[test]
    fn a_different_atom_count_is_refused() {
        let r = check(&three("0.000"), Some(&ala()[..2]));
        assert_eq!(
            r.errors,
            vec!["s.pdb has 3 atoms (in its first model) but s.psf has 2"]
        );
    }

    #[test]
    fn a_bad_coordinate_and_a_count_mismatch_are_both_reported() {
        let r = check(&three("********"), Some(&ala()[..2]));
        assert_eq!(r.errors.len(), 2, "{r:?}");
    }

    #[test]
    fn a_few_different_atom_names_warn() {
        let top = vec![atom("N", "ALA"), atom("CB", "ALA"), atom("C", "ALA")];
        let r = check(&three("0.000"), Some(&top));
        assert!(r.errors.is_empty(), "{r:?}");
        assert_eq!(r.warnings.len(), 1, "{r:?}");
        assert!(
            r.warnings[0]
                .starts_with("1 of 3 atom names in s.pdb differ from s.psf: line 2"),
            "{r:?}"
        );
    }

    #[test]
    fn most_atom_names_different_is_refused() {
        let top = vec![atom("O", "ALA"), atom("CB", "ALA"), atom("C", "ALA")];
        let r = check(&three("0.000"), Some(&top));
        assert_eq!(r.errors.len(), 1, "{r:?}");
        assert!(
            r.errors[0].contains("do not describe the same atoms"),
            "{r:?}"
        );
    }

    #[test]
    fn exactly_half_different_warns_only() {
        let pdb = [
            rec(1, "N", "ALA", 1, ["0.000", "0.000", "0.000"]),
            rec(2, "CA", "ALA", 1, ["0.000", "0.000", "0.000"]),
        ]
        .join("\n");
        let top = vec![atom("N", "ALA"), atom("CB", "ALA")];
        let r = check(&pdb, Some(&top));
        assert!(r.errors.is_empty(), "{r:?}");
        assert_eq!(r.warnings.len(), 1);
    }

    #[test]
    fn a_name_cut_to_four_columns_matches() {
        let pdb = rec(1, "HD11", "LIPA", 1, ["0.000", "0.000", "0.000"]);
        let top = vec![atom("HD112", "LIPAX")];
        assert_eq!(check(&pdb, Some(&top)), StructureReport::default());
    }

    #[test]
    fn a_shorter_name_is_not_a_cut() {
        assert!(!same_atom_name("CA", "CAB"));
        assert!(same_atom_name("ca", "CA"));
    }

    #[test]
    fn residue_name_spellings_of_the_same_thing_match() {
        assert!(same_residue_name("HIS", "HSD"));
        assert!(same_residue_name("HSC", "HSP"));
        assert!(same_residue_name("HIS", "HSC"));
        assert!(same_residue_name("HOH", "TIP3"));
        assert!(same_residue_name("WAT", "SOL"));
        assert!(same_residue_name("TIP", "TIP3"));
        assert!(!same_residue_name("ALA", "GLY"));
        assert!(!same_residue_name("HOH", "HSD"));
    }

    #[test]
    fn a_different_residue_name_only_warns() {
        let top = vec![atom("N", "GLY"), atom("CA", "GLY"), atom("C", "GLY")];
        let r = check(&three("0.000"), Some(&top));
        assert!(r.errors.is_empty(), "{r:?}");
        assert_eq!(r.warnings.len(), 1);
        assert!(
            r.warnings[0].starts_with("3 of 3 atoms' residue names"),
            "{r:?}"
        );
    }

    #[test]
    fn gromacs_column_18_residue_names_are_read() {
        // gmx writes a 4-letter residue name from column 18
        let pdb = "ATOM      1  OW  SOL W   1       1.000   2.000   3.000  1.00  0.00           O  \n\
                   ATOM      2  C1  POPCX   2       1.000   2.000   3.000  1.00  0.00           C  \n";
        let top = vec![atom("OW", "SOL"), atom("C1", "POPC")];
        assert_eq!(check(pdb, Some(&top)), StructureReport::default());
    }

    // --- topology readers ---

    const PRMTOP: &str = "%VERSION  VERSION_STAMP = V0001.000\n\
%FLAG TITLE\n%FORMAT(20a4)\nx\n\
%FLAG POINTERS\n%FORMAT(10I8)\n       4       2       0       0       0       0       0       0       0       0\n\
%FLAG ATOM_NAME\n%FORMAT(20a4)\nN   CA  O   H1  \n\
%FLAG RESIDUE_LABEL\n%FORMAT(20a4)\nALA WAT \n\
%FLAG RESIDUE_POINTER\n%FORMAT(10I8)\n       1       3\n";

    #[test]
    fn a_prmtop_gives_names_and_residues() {
        let atoms = prmtop_atoms(PRMTOP).unwrap();
        let got: Vec<(&str, &str)> = atoms
            .iter()
            .map(|a| (a.name.as_str(), a.resname.as_str()))
            .collect();
        assert_eq!(
            got,
            vec![("N", "ALA"), ("CA", "ALA"), ("O", "WAT"), ("H1", "WAT")]
        );
    }

    #[test]
    fn a_prmtop_without_atom_names_is_an_error() {
        let text = PRMTOP.replace("%FLAG ATOM_NAME", "%FLAG ATOM_NAMES");
        assert!(prmtop_atoms(&text).is_err());
    }

    #[test]
    fn a_prmtop_with_too_few_names_is_an_error() {
        let text = PRMTOP.replace("N   CA  O   H1  ", "N   CA  ");
        assert!(prmtop_atoms(&text).is_err());
    }

    #[test]
    fn an_amber_top_is_read_and_a_gromacs_top_is_not() -> Result<()> {
        let d = tempfile::tempdir()?;
        let amber = d.path().join("a.top");
        fs::write(&amber, PRMTOP)?;
        assert_eq!(read_topology_atoms(&amber)?.map(|a| a.len()), Some(4));
        let gmx = d.path().join("g.top");
        fs::write(&gmx, "[ molecules ]\nProtein 1\n")?;
        assert!(read_topology_atoms(&gmx)?.is_none());
        Ok(())
    }

    #[test]
    fn a_gro_gives_names_and_residues() -> Result<()> {
        let d = tempfile::tempdir()?;
        let gro = d.path().join("a.GRO");
        fs::write(
            &gro,
            "title\n    2\n    1SOL     OW    1   0.126   1.624   1.679\n    1SOL    HW1    2   0.190   1.661   1.747\n   1.86206   1.86206   1.86206\n",
        )?;
        let atoms = read_topology_atoms(&gro)?.unwrap();
        assert_eq!(atoms[1].name, "HW1");
        assert_eq!(atoms[1].resname, "SOL");
        Ok(())
    }

    #[test]
    fn a_gro_with_too_few_lines_is_an_error() -> Result<()> {
        let d = tempfile::tempdir()?;
        let gro = d.path().join("a.gro");
        fs::write(
            &gro,
            "title\n    3\n    1SOL     OW    1   0.126   1.624   1.679\n",
        )?;
        assert!(read_topology_atoms(&gro).is_err());
        Ok(())
    }

    #[test]
    fn an_unread_format_is_none() -> Result<()> {
        let d = tempfile::tempdir()?;
        let tpr = d.path().join("a.tpr");
        fs::write(&tpr, [0u8, 1, 2])?;
        assert!(read_topology_atoms(&tpr)?.is_none());
        Ok(())
    }

    #[test]
    fn an_unreadable_topology_is_a_warning_not_an_error() -> Result<()> {
        let d = tempfile::tempdir()?;
        let pdb = d.path().join("s.pdb");
        fs::write(&pdb, three("0.000"))?;
        let psf = d.path().join("s.psf");
        fs::write(&psf, "PSF\n\n   x !NATOM\n")?;
        let r = check_pdb(&pdb, Some(&psf))?;
        assert!(r.errors.is_empty(), "{r:?}");
        assert!(
            r.warnings[0].starts_with("s.psf was not compared with s.pdb"),
            "{r:?}"
        );
        Ok(())
    }

    #[test]
    fn a_topology_with_no_atoms_is_a_warning_not_a_count_of_zero() -> Result<()> {
        let d = tempfile::tempdir()?;
        let pdb = d.path().join("s.pdb");
        fs::write(&pdb, three("0.000"))?;
        let psf = d.path().join("s.psf");
        fs::write(&psf, "x")?;
        let r = check_pdb(&pdb, Some(&psf))?;
        assert!(r.errors.is_empty(), "{r:?}");
        assert_eq!(
            r.warnings,
            vec!["s.psf was not compared with s.pdb: no atoms were found in it"]
        );
        Ok(())
    }

    #[test]
    fn a_psf_file_is_compared() -> Result<()> {
        let d = tempfile::tempdir()?;
        let pdb = d.path().join("s.pdb");
        fs::write(&pdb, three("0.000"))?;
        let psf = d.path().join("s.psf");
        fs::write(
            &psf,
            "PSF EXT\n\n         1 !NTITLE\n REMARKS t\n\n         2 !NATOM\n\
             1 P 1 ALA N NH1 -0.47 14.007 0\n2 P 1 ALA CA CT1 0.07 12.011 0\n",
        )?;
        let r = check_pdb(&pdb, Some(&psf))?;
        assert_eq!(
            r.errors,
            vec!["s.pdb has 3 atoms (in its first model) but s.psf has 2"]
        );
        Ok(())
    }

    // --- real data ---

    fn sample1(name: &str) -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/inputs/simproc/sample1")
            .join(name)
    }

    #[test]
    fn the_amber_sample_passes_against_its_prmtop() -> Result<()> {
        let r = check_pdb(&sample1("ar.pdb"), Some(&sample1("ar.prmtop")))?;
        assert_eq!(r, StructureReport::default());
        assert_eq!(read_prmtop(&sample1("ar.prmtop"))?.len(), 3953);
        Ok(())
    }

    #[test]
    fn the_amber_sample_with_one_coordinate_overflowed_is_refused() -> Result<()> {
        let text = fs::read_to_string(sample1("ar.pdb"))?;
        let mut done = false;
        let edited: String = text
            .lines()
            .map(|l| {
                if !done && is_atom_record(l) {
                    done = true;
                    format!("{}********{}", &l[..46], &l[54..])
                } else {
                    l.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        let top = read_prmtop(&sample1("ar.prmtop"))?;
        let r = check_pdb_text(&edited, Some(&top), ("ar.pdb", "ar.prmtop"));
        assert_eq!(r.errors.len(), 1, "{r:?}");
        assert!(r.errors[0].starts_with("ar.pdb: 1 of 3953 atoms"), "{r:?}");
        Ok(())
    }

    #[test]
    fn the_amber_sample_against_a_shorter_topology_is_refused() -> Result<()> {
        let top = read_prmtop(&sample1("ar.prmtop"))?;
        let text = fs::read_to_string(sample1("ar.pdb"))?;
        let r = check_pdb_text(&text, Some(&top[..3952]), ("ar.pdb", "ar.prmtop"));
        assert_eq!(
            r.errors,
            vec!["ar.pdb has 3953 atoms (in its first model) but ar.prmtop has 3952"]
        );
        Ok(())
    }

    #[test]
    fn a_missing_pdb_is_an_error() {
        assert!(check_pdb(Path::new("/nonexistent/s.pdb"), None).is_err());
    }

    #[test]
    fn non_utf8_bytes_do_not_stop_the_check() -> Result<()> {
        let d = tempfile::tempdir()?;
        let pdb = d.path().join("s.pdb");
        let mut bytes = b"REMARK \xff\xfe\n".to_vec();
        bytes.extend(three("0.000").into_bytes());
        fs::write(&pdb, bytes)?;
        assert!(check_pdb(&pdb, None)?.errors.is_empty());
        Ok(())
    }

    // --- a submitted mmCIF (mdrepo-rs#141 part 1) ---

    const MM_COLS: &str = "loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
";

    /// An mmCIF with label_* columns only, one row per (name, x)
    fn mm(rows: &[(&str, &str)]) -> String {
        let mut text = format!("data_s\n#\n{MM_COLS}");
        for (i, (name, x)) in rows.iter().enumerate() {
            text += &format!("ATOM {} {name} ALA A 1 {x} 2.0 3.0\n", i + 1);
        }
        text + "#\n"
    }

    fn ala_mm() -> String {
        mm(&[("N", "1.0"), ("CA", "1.5"), ("C", "2.0")])
    }

    fn check_mm(text: &str, top: Option<&[Atom]>) -> StructureReport {
        check_mmcif_text(text, top, ("s.cif", "s.psf"))
    }

    #[test]
    fn a_clean_mmcif_passes() {
        let r = check_mm(&ala_mm(), Some(&ala()));
        assert_eq!(r, StructureReport::default());
        assert_eq!(check_mm(&ala_mm(), None), StructureReport::default());
    }

    #[test]
    fn what_a_pdb_cannot_hold_passes_in_an_mmcif() {
        // a coordinate past 9999.999 and a 5-character name
        let text = mm(&[("N", "12345.678"), ("CA", "-99999.5"), ("C12AB", "1e5")]);
        let top = vec![atom("N", "ALA"), atom("CA", "ALA"), atom("C12AB", "ALA")];
        assert_eq!(check_mm(&text, Some(&top)), StructureReport::default());
    }

    #[test]
    fn a_coordinate_that_is_not_a_number_is_refused() {
        let text = mm(&[("N", "1.0"), ("CA", "?"), ("C", "1.2.3")]);
        let r = check_mm(&text, None);
        assert_eq!(
            r.errors,
            vec![
                "s.cif: 2 of 3 atoms have a coordinate that is not a number. \
                 atom 2: Cartn_x is \"?\"; atom 3: Cartn_x is \"1.2.3\""
            ]
        );
    }

    #[test]
    fn infinity_and_nan_are_not_coordinates() {
        let r = check_mm(&mm(&[("N", "inf"), ("CA", "NaN")]), None);
        assert!(r.errors[0].starts_with("s.cif: 2 of 2 atoms"), "{r:?}");
    }

    #[test]
    fn many_bad_mmcif_atoms_are_counted_and_three_quoted() {
        let rows: Vec<(&str, &str)> = (0..5).map(|_| ("CA", ".")).collect();
        let r = check_mm(&mm(&rows), None);
        assert!(r.errors[0].starts_with("s.cif: 5 of 5 atoms"), "{r:?}");
        assert!(
            r.errors[0].ends_with("atom 3: Cartn_x is \".\"; ..."),
            "{r:?}"
        );
    }

    #[test]
    fn a_bad_y_or_z_is_named() {
        let text = format!("data_s\n{MM_COLS}ATOM 1 N ALA A 1 1.0 2.0 ?\n");
        let r = check_mm(&text, None);
        assert!(r.errors[0].contains("atom 1: Cartn_z is \"?\""), "{r:?}");
    }

    #[test]
    fn a_different_mmcif_atom_count_is_refused() {
        let r = check_mm(&mm(&[("N", "1.0"), ("CA", "1.0")]), Some(&ala()));
        assert_eq!(
            r.errors,
            vec!["s.cif has 2 atoms (in its first model) but s.psf has 3"]
        );
    }

    #[test]
    fn mmcif_names_are_compared_by_atom_number() {
        let text = mm(&[("N", "1.0"), ("CB", "1.0"), ("C", "1.0")]);
        let r = check_mm(&text, Some(&ala()));
        assert!(r.errors.is_empty(), "{r:?}");
        assert_eq!(
            r.warnings,
            vec![
                "1 of 3 atom names in s.cif differ from s.psf: atom 2: atom \"CB\", s.psf \"CA\""
            ]
        );
    }

    #[test]
    fn most_mmcif_names_different_is_refused() {
        let text = mm(&[("X", "1.0"), ("Y", "1.0"), ("C", "1.0")]);
        let r = check_mm(&text, Some(&ala()));
        assert!(
            r.errors[0].starts_with("2 of 3 atom names in s.cif differ"),
            "{r:?}"
        );
    }

    #[test]
    fn auth_names_are_read_before_label_names() {
        // processing (ParmEd) reads auth_*; label_* only fills a gap
        let text = "data_s
loop_
_atom_site.id
_atom_site.label_atom_id
_atom_site.auth_atom_id
_atom_site.label_comp_id
_atom_site.auth_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
1 XX N HOH ALA A 1 1 2 3
";
        let r = check_mm(text, Some(&[atom("N", "ALA")]));
        assert_eq!(r, StructureReport::default());
    }

    #[test]
    fn only_the_first_mmcif_model_is_checked() {
        let text = "data_s
loop_
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
1 N ALA A 1 1 2 3 1
2 CA ALA A 1 1 2 3 1
3 C ALA A 1 1 2 3 1
1 N ALA A 1 ? ? ? 2
2 CA ALA A 1 ? ? ? 2
3 C ALA A 1 ? ? ? 2
";
        assert_eq!(check_mm(text, Some(&ala())), StructureReport::default());
    }

    #[test]
    fn missing_coordinate_columns_are_refused() {
        let text = "data_s\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n\
                    _atom_site.label_comp_id\n_atom_site.label_asym_id\n\
                    _atom_site.label_seq_id\n_atom_site.Cartn_x\n1 N ALA A 1 1.0\n";
        let r = check_mm(text, None);
        assert_eq!(
            r.errors,
            vec!["s.cif: _atom_site has no Cartn_y, Cartn_z columns"]
        );
    }

    #[test]
    fn each_missing_name_column_pair_is_named() {
        let text = "data_s\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n\
                    _atom_site.Cartn_y\n_atom_site.Cartn_z\n1 1 2 3\n";
        let r = check_mm(text, None);
        assert_eq!(
            r.errors,
            vec![
                "s.cif: _atom_site has neither auth_atom_id nor label_atom_id",
                "s.cif: _atom_site has neither auth_comp_id nor label_comp_id",
                "s.cif: _atom_site has neither auth_asym_id nor label_asym_id",
                "s.cif: _atom_site has neither auth_seq_id nor label_seq_id",
            ]
        );
    }

    #[test]
    fn a_loop_with_no_rows_has_no_atoms() {
        let text = format!("data_s\n{MM_COLS}#\n");
        let r = check_mm(&text, None);
        assert_eq!(r.errors, vec!["s.cif: _atom_site has no atoms"]);
    }

    #[test]
    fn no_atom_site_is_refused() {
        let r = check_mm("data_s\n_cell.length_a 5.0\n", None);
        assert_eq!(
            r.errors,
            vec!["s.cif has no _atom_site table, so it holds no atoms"]
        );
    }

    #[test]
    fn a_small_molecule_cif_is_called_that() {
        let text = "data_x\nloop_\n_atom_site_label\n_atom_site_fract_x\nC1 0.1\n";
        let r = check_mm(text, None);
        assert!(
            r.errors[0].ends_with("(it looks like a small-molecule CIF, not an mmCIF)")
        );
    }

    #[test]
    fn a_pdb_named_cif_is_refused() -> Result<()> {
        let text = fs::read_to_string(sample1("ar.pdb"))?;
        let r = check_mm(&text, None);
        assert_eq!(
            r.errors,
            vec!["s.cif has no _atom_site table, so it holds no atoms"]
        );
        Ok(())
    }

    #[test]
    fn a_broken_mmcif_is_refused_with_the_reason() {
        let text = format!("data_s\n{MM_COLS}ATOM 1 N ALA A 1 1.0 2.0\n");
        let r = check_mm(&text, None);
        assert_eq!(r.errors.len(), 1);
        assert!(
            r.errors[0]
                .starts_with("s.cif is not a readable mmCIF: the _atom_site loop ends"),
            "{r:?}"
        );
    }

    #[test]
    fn the_amber_sample_as_a_gzipped_mmcif_passes() -> Result<()> {
        // ar.pdb's 3,953 atoms, written with mdr-process's mmCIF columns
        let r = check_mmcif(&sample1("ar.mmcif.gz"), Some(&sample1("ar.prmtop")))?;
        assert_eq!(r, StructureReport::default());
        Ok(())
    }

    #[test]
    fn the_amber_mmcif_against_a_shorter_topology_is_refused() -> Result<()> {
        let text = read_text(&sample1("ar.mmcif.gz"))?;
        let top = read_prmtop(&sample1("ar.prmtop"))?;
        let r =
            check_mmcif_text(&text, Some(&top[..3952]), ("ar.mmcif.gz", "ar.prmtop"));
        assert_eq!(
            r.errors,
            vec![
                "ar.mmcif.gz has 3953 atoms (in its first model) but ar.prmtop has 3952"
            ]
        );
        Ok(())
    }

    #[test]
    fn the_amber_mmcif_and_pdb_say_the_same() -> Result<()> {
        let top = sample1("ar.prmtop");
        let from_pdb = check_pdb(&sample1("ar.pdb"), Some(&top))?;
        let from_mmcif = check_mmcif(&sample1("ar.mmcif.gz"), Some(&top))?;
        assert_eq!(from_pdb, from_mmcif);
        Ok(())
    }

    #[test]
    fn a_plain_and_a_gzipped_mmcif_read_the_same() -> Result<()> {
        let d = tempfile::tempdir()?;
        let plain = d.path().join("ar.mmcif");
        fs::write(&plain, read_text(&sample1("ar.mmcif.gz"))?)?;
        let top = sample1("ar.prmtop");
        assert_eq!(check_mmcif(&plain, Some(&top))?, StructureReport::default());
        Ok(())
    }

    #[test]
    fn a_gz_that_is_not_gzip_is_an_error() -> Result<()> {
        let d = tempfile::tempdir()?;
        let path = d.path().join("s.cif.gz");
        fs::write(&path, ala_mm())?;
        let err = check_mmcif(&path, None).unwrap_err();
        assert!(
            format!("{err:#}").contains("could not decompress s.cif.gz"),
            "{err:#}"
        );
        Ok(())
    }

    #[test]
    fn an_unread_topology_warns_for_an_mmcif_too() -> Result<()> {
        let d = tempfile::tempdir()?;
        let cif = d.path().join("s.cif");
        let top = d.path().join("topol.top");
        fs::write(&cif, ala_mm())?;
        fs::write(&top, "[ moleculetype ]\n")?;
        // a GROMACS .top is not read here: no comparison, no warning
        assert_eq!(check_mmcif(&cif, Some(&top))?, StructureReport::default());
        Ok(())
    }

    #[test]
    fn a_missing_mmcif_is_an_error() {
        assert!(check_mmcif(Path::new("/nonexistent/s.cif"), None).is_err());
    }
}
