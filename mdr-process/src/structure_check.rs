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

use crate::output_checks::{self, Atom};
use anyhow::{Context, Result, anyhow, bail};
use std::{fs, path::Path};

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
        "HIS", "HSD", "HSE", "HSP", "HID", "HIE", "HIP", "HIS1", "HISD", "HISE", "HISH",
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
    let (pdb_name, top_name) = names;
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

    let Some(top) = topology else {
        return report;
    };
    if top.len() != records.len() {
        report.errors.push(format!(
            "{pdb_name} has {} atoms (in its first model) but {top_name} has {}",
            records.len(),
            top.len()
        ));
        return report;
    }

    let mut atom_diffs: Vec<String> = vec![];
    let mut residue_diffs: Vec<String> = vec![];
    for (&(num, line), atom) in records.iter().zip(top) {
        let (name, resname) = pdb_names(line);
        if !same_atom_name(&name, &atom.name) {
            atom_diffs.push(format!(
                "line {num}: atom {name:?}, {top_name} {:?}",
                atom.name
            ));
        }
        if !same_residue_name(&resname, &atom.resname) {
            residue_diffs.push(format!(
                "line {num}: residue {resname:?}, {top_name} {:?}",
                atom.resname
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
    if atom_diffs.len() * 2 > records.len() {
        report.errors.push(format!(
            "{} of {} atom names in {pdb_name} differ from {top_name}, in \
             order: the files do not describe the same atoms. {}",
            atom_diffs.len(),
            records.len(),
            quote(&atom_diffs)
        ));
    } else if !atom_diffs.is_empty() {
        report.warnings.push(format!(
            "{} of {} atom names in {pdb_name} differ from {top_name}: {}",
            atom_diffs.len(),
            records.len(),
            quote(&atom_diffs)
        ));
    }
    if !residue_diffs.is_empty() {
        report.warnings.push(format!(
            "{} of {} atoms' residue names in {pdb_name} differ from \
             {top_name}: {}",
            residue_diffs.len(),
            records.len(),
            quote(&residue_diffs)
        ));
    }
    report
}

// --------------------------------------------------
/// Check a submitted PDB file against its topology file. A topology this
/// check cannot read, or that will not parse, is a warning: processing
/// judges it.
pub fn check_pdb(pdb: &Path, topology: Option<&Path>) -> Result<StructureReport> {
    let bytes =
        fs::read(pdb).with_context(|| format!("could not read {}", pdb.display()))?;
    let text = String::from_utf8_lossy(&bytes);
    let file_name = |p: &Path| {
        p.file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| p.display().to_string())
    };
    let pdb_name = file_name(pdb);
    let mut unread = None;
    let atoms = match topology {
        None => None,
        Some(top) => match read_topology_atoms(top) {
            // A reader that found no atom section gives none: unread, not 0
            Ok(Some(atoms)) if atoms.is_empty() => {
                unread = Some(format!(
                    "{} was not compared with {pdb_name}: no atoms were found in it",
                    file_name(top)
                ));
                None
            }
            Ok(atoms) => atoms,
            Err(e) => {
                unread = Some(format!(
                    "{} was not compared with {pdb_name}: it could not be \
                     read ({e})",
                    file_name(top)
                ));
                None
            }
        },
    };
    let top_name = topology.map(file_name).unwrap_or_default();
    let mut report = check_pdb_text(&text, atoms.as_deref(), (&pdb_name, &top_name));
    report.warnings.extend(unread);
    Ok(report)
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
}
