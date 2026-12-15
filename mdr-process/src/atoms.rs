//! A structure as a list of atoms and a box, whatever file it came from
//! (mdrepo-rs#141 part 2).
//!
//! The mmCIF writer and the chain splitter (`sequence`) read their atoms
//! from here, not from PDB text, so that they can later take the atoms from
//! the topology's per-atom table and frame 1 of full.xtc, which hold what a
//! PDB cannot (atom serials past 99,999, long names, wide coordinates).
//!
//! Today the only source is a PDB: [`read_pdb`]. Each reader keeps its own
//! rules for what it takes from an atom (the splitter upper-cases names,
//! the writer keeps them as written), so every field here is the file's
//! value, trimmed and nothing more.

use anyhow::{Result, anyhow, bail};

use crate::pdb_coords;

/// One atom of a structure
#[derive(Debug, Clone, PartialEq)]
pub struct Atom {
    /// A HETATM record (PDB); false for ATOM
    pub hetatm: bool,
    /// The atom name as written, trimmed
    pub name: String,
    /// The residue name as written, trimmed
    pub resname: String,
    /// The chain ID, trimmed: "" for a blank one
    pub chain: String,
    /// The residue number as written (mmCIF's `auth_seq_id`)
    pub resseq: String,
    /// The residue number as a number
    pub resnum: i32,
    /// The insertion code, "" for none
    pub icode: String,
    /// Coordinates, Angstrom
    pub xyz: [f64; 3],
    pub occupancy: f64,
    pub bfactor: f64,
    /// The element as written, trimmed and not checked: "" when blank.
    /// Each reader has its own rule for a blank one.
    pub element: String,
    /// The formal charge, None when blank or not a number
    pub charge: Option<i32>,
}

/// The atoms of a structure, in file order, and its box
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Structure {
    pub atoms: Vec<Atom>,
    /// The cell's lengths (Angstrom) and angles (degrees) as written; each
    /// reader decides whether it is a box
    pub cell: Option<([f64; 3], [f64; 3])>,
}

// --------------------------------------------------
/// The ATOM and HETATM records of a PDB's first MODEL, and its first
/// CRYST1.
///
/// An atom whose residue number or coordinates do not parse is an error:
/// a coordinate read as 0.0 was published as an atom at the origin
/// (mdrepo-rs#89). So is an ATOM/HETATM line that is not ASCII, whose
/// columns cannot be found.
pub fn read_pdb(text: &str) -> Result<Structure> {
    let mut atoms = vec![];
    for (i, line) in text.lines().enumerate() {
        if line.starts_with("ENDMDL") {
            break;
        }
        let hetatm = line.starts_with("HETATM");
        if !(hetatm || line.starts_with("ATOM  ")) {
            continue;
        }
        if !line.is_ascii() {
            bail!("line {}: not ASCII: {line:?}", i + 1);
        }
        let col =
            |a: usize, b: usize| line.get(a..b.min(line.len())).unwrap_or("").trim();
        // Occupancy and B-factor only: a blank one takes the default
        let num = |a: usize, b: usize, d: f64| col(a, b).parse::<f64>().unwrap_or(d);
        let resseq = col(22, 26);
        let resnum = resseq
            .parse::<i32>()
            .map_err(|e| anyhow!("line {}: residue number: {e}: {line:?}", i + 1))?;
        atoms.push(Atom {
            hetatm,
            name: col(12, 16).to_string(),
            // cpptraj right-aligns a four-letter name in columns 17-20
            resname: col(16, 21).to_string(),
            chain: col(21, 22).to_string(),
            resseq: resseq.to_string(),
            resnum,
            icode: col(26, 27).to_string(),
            xyz: pdb_coords::read_xyz_at(i, line)?,
            occupancy: num(54, 60, 1.0),
            bfactor: num(60, 66, 0.0),
            element: col(76, 78).to_string(),
            charge: read_charge(col(78, 80)),
        });
    }
    Ok(Structure {
        atoms,
        cell: read_cryst1(text),
    })
}

/// A PDB charge column: `2-`, `1+`, or a bare number
fn read_charge(c: &str) -> Option<i32> {
    let (digits, sign) = match c.strip_suffix('-') {
        Some(d) => (d, -1),
        None => (c.strip_suffix('+').unwrap_or(c), 1),
    };
    digits.parse::<i32>().ok().map(|n| n * sign)
}

/// The first CRYST1 record: lengths and angles
fn read_cryst1(text: &str) -> Option<([f64; 3], [f64; 3])> {
    let line = text.lines().find(|l| l.starts_with("CRYST1"))?;
    let num =
        |a: usize, b: usize| line.get(a..b.min(line.len()))?.trim().parse::<f64>().ok();
    Some((
        [num(6, 15)?, num(15, 24)?, num(24, 33)?],
        [num(33, 40)?, num(40, 47)?, num(47, 54)?],
    ))
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    const LINE: &str = "ATOM      1  N   ALA A  12A     11.104   6.134  -6.504  0.50 12.25           N1+";

    #[test]
    fn every_column_is_read() {
        let s = read_pdb(LINE).unwrap();
        assert_eq!(
            s.atoms,
            vec![Atom {
                hetatm: false,
                name: "N".into(),
                resname: "ALA".into(),
                chain: "A".into(),
                resseq: "12".into(),
                resnum: 12,
                icode: "A".into(),
                xyz: [11.104, 6.134, -6.504],
                occupancy: 0.5,
                bfactor: 12.25,
                element: "N".into(),
                charge: Some(1),
            }]
        );
        assert_eq!(s.cell, None);
    }

    #[test]
    fn a_short_line_takes_the_defaults() {
        let line = "HETATM    2 ZN    ZN   201       1.000   2.000   3.000";
        let a = &read_pdb(line).unwrap().atoms[0];
        assert!(a.hetatm);
        assert_eq!(
            (a.name.as_str(), a.resname.as_str(), a.chain.as_str()),
            ("ZN", "ZN", "")
        );
        assert_eq!((a.occupancy, a.bfactor), (1.0, 0.0));
        assert_eq!(
            (a.element.as_str(), a.charge, a.icode.as_str()),
            ("", None, "")
        );
    }

    #[test]
    fn four_letter_residue_names_in_columns_17_to_20() {
        // cpptraj right-aligns them: column 17 holds the first letter
        let line = "ATOM      1  C1  POPC   1       1.000   2.000   3.000  1.00  0.00           C";
        assert_eq!(read_pdb(line).unwrap().atoms[0].resname, "POPC");
    }

    #[test]
    fn charges() {
        assert_eq!(read_charge("2-"), Some(-2));
        assert_eq!(read_charge("1+"), Some(1));
        assert_eq!(read_charge("3"), Some(3));
        assert_eq!(read_charge(""), None);
        assert_eq!(read_charge("+"), None);
        assert_eq!(read_charge("x-"), None);
    }

    #[test]
    fn only_the_first_model() {
        let text =
            format!("MODEL        1\n{LINE}\nENDMDL\nMODEL        2\n{LINE}\nENDMDL\n");
        assert_eq!(read_pdb(&text).unwrap().atoms.len(), 1);
    }

    #[test]
    fn the_first_cryst1() {
        let text = format!(
            "CRYST1   50.000   60.000   70.000  90.00 100.00 120.00 P 1           1\n\
             CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1\n{LINE}\n"
        );
        assert_eq!(
            read_pdb(&text).unwrap().cell,
            Some(([50.0, 60.0, 70.0], [90.0, 100.0, 120.0]))
        );
        let bad = "CRYST1   50.000   abc      70.000  90.00  90.00  90.00 P 1\n";
        assert_eq!(read_cryst1(bad), None);
    }

    #[test]
    fn bad_numbers_are_errors() {
        let bad_res = LINE.replace("  12A", " 1x2A");
        let e = read_pdb(&bad_res).unwrap_err().to_string();
        assert!(e.starts_with("line 1: residue number: "), "{e}");

        let bad_xyz = LINE.replace("  -6.504", "********");
        let e = read_pdb(&bad_xyz).unwrap_err().to_string();
        assert!(e.starts_with("line 1: columns 47-54: "), "{e}");

        let e = read_pdb(&format!("REMARK x\n{}", LINE.replace("ALA", "AL\u{e9}")))
            .unwrap_err()
            .to_string();
        assert!(e.starts_with("line 2: not ASCII"), "{e}");
    }

    #[test]
    fn wrapped_residue_numbers_are_kept_as_written() {
        // A writer past 9,999 residues wraps to 0 (or writes letters, which
        // is an error above): the number is what the file says
        let line = LINE.replace("A  12A", "A   0 ");
        let a = &read_pdb(&line).unwrap().atoms[0];
        assert_eq!((a.resseq.as_str(), a.resnum), ("0", 0));
    }

    #[test]
    fn no_atoms() {
        let s = read_pdb("REMARK nothing\nEND\n").unwrap();
        assert!(s.atoms.is_empty());
    }
}
