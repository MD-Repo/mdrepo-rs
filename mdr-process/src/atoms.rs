//! A structure as a list of atoms and a box, whatever file it came from
//! (mdrepo-rs#141 part 2).
//!
//! The mmCIF writer and the chain splitter (`sequence`) read their atoms
//! from here, not from PDB text, so that they can later take the atoms from
//! the topology's per-atom table and frame 1 of full.xtc, which hold what a
//! PDB cannot (atom serials past 99,999, long names, wide coordinates).
//!
//! Two sources:
//!
//!   - a PDB: [`read_pdb`];
//!   - the topology's per-atom table (`full.atoms.tsv`, written by
//!     simulation-processing's `atom_table.py`) with frame 1 of the
//!     matching .xtc: [`read_table`], [`first_frame`], [`from_table`].
//!
//! Each reader keeps its own rules for what it takes from an atom (the
//! splitter upper-cases names, the writer keeps them as written), so every
//! field here is the file's value, trimmed and nothing more.

use anyhow::{Result, anyhow, bail};
use std::path::Path;

use crate::{output_checks, pdb_coords};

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
/// The first line of an atom table
pub const TABLE_MAGIC: &str = "# mdrepo atoms v1";

/// An atom table's columns, in order
pub const TABLE_COLUMNS: [&str; 14] = [
    "index",
    "full_index",
    "name",
    "resname",
    "resnum",
    "icode",
    "residue_index",
    "chain",
    "segid",
    "molecule",
    "element",
    "formal_charge",
    "charge",
    "mass",
];

/// One row of an atom table: one atom of the matching .xtc, in its order
#[derive(Debug, Clone, PartialEq)]
pub struct TableRow {
    /// 1-based, in the .xtc's order
    pub index: usize,
    /// 1-based index of the same atom in full.atoms.tsv
    pub full_index: usize,
    pub name: String,
    pub resname: String,
    pub resnum: i32,
    pub icode: String,
    /// 1-based running residue count over the table
    pub residue_index: usize,
    /// The topology's chain ID, often empty; a psf's segment ID as ParmEd
    /// reads it ("P0")
    pub chain: String,
    pub segid: String,
    pub molecule: usize,
    /// Empty for a virtual site or when unknown
    pub element: String,
    pub formal_charge: i32,
    pub charge: f64,
    pub mass: f64,
}

/// An atom table: where its elements came from ("mass", "topology" or
/// "none", with any note) and its rows
#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    pub elements: String,
    pub rows: Vec<TableRow>,
}

/// Read an atom table's text (atom_table.py's `table_text`)
pub fn read_table(text: &str) -> Result<Table> {
    let mut lines = text.lines();
    if lines.next() != Some(TABLE_MAGIC) {
        bail!("not an mdrepo atoms table (no {TABLE_MAGIC:?} line)");
    }
    let mut elements = String::new();
    let mut header = None;
    let mut rows = vec![];
    for (i, line) in lines.enumerate() {
        let n = i + 2;
        if let Some(source) = line.strip_prefix("# elements: ") {
            elements = source.to_string();
            continue;
        }
        if line.starts_with('#') || (line.is_empty() && header.is_none()) {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if header.is_none() {
            if f != TABLE_COLUMNS {
                bail!("line {n}: unexpected header {line:?}");
            }
            header = Some(());
            continue;
        }
        if f.len() != TABLE_COLUMNS.len() {
            bail!("line {n}: {} fields, not {}", f.len(), TABLE_COLUMNS.len());
        }
        let int = |k: usize| -> Result<i64> {
            f[k].parse::<i64>()
                .map_err(|e| anyhow!("line {n}: {}: {e}: {:?}", TABLE_COLUMNS[k], f[k]))
        };
        let count = |k: usize| -> Result<usize> {
            match int(k)? {
                v if v >= 1 => Ok(v as usize),
                v => bail!("line {n}: {}: {v} is not 1 or more", TABLE_COLUMNS[k]),
            }
        };
        let float = |k: usize| -> Result<f64> {
            f[k].parse::<f64>()
                .map_err(|e| anyhow!("line {n}: {}: {e}: {:?}", TABLE_COLUMNS[k], f[k]))
        };
        let resnum = int(4)?;
        let formal_charge = int(11)?;
        let row = TableRow {
            index: count(0)?,
            full_index: count(1)?,
            name: f[2].to_string(),
            resname: f[3].to_string(),
            resnum: i32::try_from(resnum)
                .map_err(|_| anyhow!("line {n}: resnum {resnum} out of range"))?,
            icode: f[5].to_string(),
            residue_index: count(6)?,
            chain: f[7].to_string(),
            segid: f[8].to_string(),
            molecule: count(9)?,
            element: f[10].to_string(),
            formal_charge: i32::try_from(formal_charge).map_err(|_| {
                anyhow!("line {n}: formal_charge {formal_charge} out of range")
            })?,
            charge: float(12)?,
            mass: float(13)?,
        };
        if row.index != rows.len() + 1 {
            bail!("line {n}: index {}, expected {}", row.index, rows.len() + 1);
        }
        rows.push(row);
    }
    if header.is_none() {
        bail!("no header");
    }
    Ok(Table { elements, rows })
}

// --------------------------------------------------
/// An atom table's `text` with its chain column set to `chains`, one per
/// row; every other byte is kept. For a helper that reads the table and
/// has to name the chains as the published files do (mdrepo-rs#192).
pub fn set_table_chains(text: &str, chains: &[&str]) -> Result<String> {
    let num_rows = read_table(text)?.rows.len();
    if num_rows != chains.len() {
        bail!("{} chains for a table of {num_rows} atoms", chains.len());
    }
    if let Some(bad) = chains.iter().find(|c| c.contains(['\t', '\n', '\r'])) {
        bail!("not a chain ID: {bad:?}");
    }
    let col = TABLE_COLUMNS
        .iter()
        .position(|c| *c == "chain")
        .expect("the table has a chain column");
    let mut out = String::with_capacity(text.len() + 2 * num_rows);
    let mut chains = chains.iter();
    let mut in_rows = false;
    for line in text.split_inclusive('\n') {
        // As read_table reads it: comments, then the header, then the rows
        if !in_rows || line.starts_with('#') {
            in_rows = in_rows || line.trim_end() == TABLE_COLUMNS.join("\t");
            out.push_str(line);
            continue;
        }
        let mut fields: Vec<&str> = line.split('\t').collect();
        fields[col] = chains.next().expect("one chain per row");
        out.push_str(&fields.join("\t"));
    }
    Ok(out)
}

/// Frame 1 of a trajectory: coordinates (Angstrom) and the cell, when its
/// box is one (`output_checks::box_kind`)
#[derive(Debug, Clone, PartialEq)]
pub struct Frame {
    pub xyz: Vec<[f64; 3]>,
    pub cell: Option<([f64; 3], [f64; 3])>,
}

/// Frame 1 of an .xtc. Only the first frame is read.
pub fn first_frame(path: &Path) -> Result<Frame> {
    let path_buf = path.to_path_buf();
    // molly asserts on a damaged frame header (output_checks::read_xtc)
    let read = std::panic::catch_unwind(move || -> Result<molly::Frame> {
        let mut reader = molly::XTCReader::open(&path_buf)?;
        let mut frame = molly::Frame::default();
        reader.read_frame(&mut frame)?;
        Ok(frame)
    });
    let frame = match read {
        Ok(r) => r.map_err(|e| anyhow!("{}: {e}", path.display()))?,
        Err(_) => bail!(
            "{}: the XTC reader stopped on a damaged frame",
            path.display()
        ),
    };
    let b = frame.boxvec_cols_2d().map(|v| v.map(f64::from));
    let cell = (output_checks::box_kind(&b) == "cell").then(|| {
        let (lengths, angles) = output_checks::lengths_angles(&b);
        (lengths.map(|l| l * 10.0), angles)
    });
    Ok(Frame {
        xyz: frame
            .coords()
            .map(|p| p.map(|v| f64::from(v) * 10.0))
            .collect(),
        cell,
    })
}

/// A structure from an atom table and frame 1 of its .xtc: names,
/// residues, chains, elements and charges from the table, coordinates and
/// the cell from the frame.
///
/// What the table does not say is what cpptraj and gmx write in the PDBs
/// today (every published atom checked, 2026-12-15): ATOM records,
/// occupancy 1.00, B-factor 0.00. A chain that is the atom's segment ID,
/// or longer than one character, is a psf's segment as ParmEd reads it,
/// which cpptraj does not write either: it is blank here, and the chain
/// rule letters the chains (`sequence::chain_letters`). A formal charge of
/// 0 is None.
pub fn from_table(table: &Table, frame: &Frame) -> Result<Structure> {
    if table.rows.len() != frame.xyz.len() {
        bail!(
            "the atom table has {} atoms, the trajectory {}",
            table.rows.len(),
            frame.xyz.len()
        );
    }
    let atoms = table
        .rows
        .iter()
        .zip(&frame.xyz)
        .map(|(r, xyz)| Atom {
            hetatm: false,
            name: r.name.clone(),
            resname: r.resname.clone(),
            chain: if r.chain.chars().count() == 1 && r.chain != r.segid {
                r.chain.clone()
            } else {
                String::new()
            },
            resseq: r.resnum.to_string(),
            resnum: r.resnum,
            icode: r.icode.clone(),
            xyz: *xyz,
            occupancy: 1.0,
            bfactor: 0.0,
            element: r.element.clone(),
            charge: (r.formal_charge != 0).then_some(r.formal_charge),
        })
        .collect();
    Ok(Structure {
        atoms,
        cell: frame.cell,
    })
}

// --------------------------------------------------
/// Test files: an .xtc and an atom table's text
#[cfg(test)]
pub(crate) mod testing {
    use super::*;

    /// One frame: coordinates in Angstrom, box vectors in nm (rows a, b, c)
    pub fn write_xtc(path: &Path, xyz: &[[f64; 3]], boxvec: [[f64; 3]; 3]) {
        let mut w = molly::XTCWriter::create(path).unwrap();
        w.write_frame(&molly::Frame {
            step: 0,
            time: 0.0,
            boxvec: boxvec
                .iter()
                .flatten()
                .map(|v| *v as f32)
                .collect::<Vec<_>>()
                .try_into()
                .unwrap(),
            precision: 1000.0,
            positions: xyz.iter().flatten().map(|v| (*v / 10.0) as f32).collect(),
        })
        .unwrap();
    }

    /// atom_table.py's text for `rows`, each (name, resname, resnum, chain,
    /// element, formal_charge, full_index)
    pub fn table_text(rows: &[(&str, &str, i32, &str, &str, i32, usize)]) -> String {
        let mut s = format!(
            "{TABLE_MAGIC}\n# elements: mass\n{}\n",
            TABLE_COLUMNS.join("\t")
        );
        let mut residue = 0;
        let mut last = None;
        for (i, (name, resname, resnum, chain, element, formal, full)) in
            rows.iter().enumerate()
        {
            if last != Some((*resnum, *resname)) {
                residue += 1;
                last = Some((*resnum, *resname));
            }
            s += &format!(
                "{}\t{full}\t{name}\t{resname}\t{resnum}\t\t{residue}\t{chain}\t\t1\t{element}\t{formal}\t0\t12.011\n",
                i + 1
            );
        }
        s
    }
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    /// Two atoms with blank chains, then one of chain X
    fn small_table() -> String {
        testing::table_text(&[
            ("N", "GLY", 1, "", "N", 0, 1),
            ("CA", "GLY", 1, "", "C", 0, 2),
            ("N", "SER", 1, "X", "N", 0, 5),
        ])
    }

    #[test]
    fn set_table_chains_changes_only_the_chain_column() {
        let text = small_table();
        let new = set_table_chains(&text, &["A", "A", "B"]).unwrap();
        let (old, got) = (read_table(&text).unwrap(), read_table(&new).unwrap());
        let chains: Vec<&str> = got.rows.iter().map(|r| r.chain.as_str()).collect();
        assert_eq!(chains, ["A", "A", "B"]);
        assert_eq!(got.elements, old.elements);
        for (o, g) in old.rows.iter().zip(&got.rows) {
            let g = TableRow {
                chain: o.chain.clone(),
                ..g.clone()
            };
            assert_eq!(&g, o);
        }
        // The chains it had give the same bytes, with or without a last newline
        assert_eq!(set_table_chains(&text, &["", "", "X"]).unwrap(), text);
        let cut = text.trim_end();
        assert_eq!(set_table_chains(cut, &["", "", "X"]).unwrap(), cut);
    }

    #[test]
    fn set_table_chains_keeps_the_segid() {
        let text = small_table().replace("\tX\t\t", "\tP0\tPROA\t");
        let new = set_table_chains(&text, &["", "", "A"]).unwrap();
        let row = &read_table(&new).unwrap().rows[2];
        assert_eq!((row.chain.as_str(), row.segid.as_str()), ("A", "PROA"));
    }

    #[test]
    fn set_table_chains_refuses_what_does_not_fit() {
        let text = small_table();
        let err = |t: &str, c: &[&str]| set_table_chains(t, c).unwrap_err().to_string();
        assert_eq!(err(&text, &["A"]), "1 chains for a table of 3 atoms");
        assert_eq!(err(&text, &["A"; 4]), "4 chains for a table of 3 atoms");
        assert!(err(&text, &["A", "A\tB", "C"]).contains("not a chain ID"));
        assert!(err("junk\n", &[]).contains("not an mdrepo atoms table"));
    }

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

    // ---- atom tables

    use super::testing::{table_text, write_xtc};

    const CUBE: [[f64; 3]; 3] = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]];

    #[test]
    fn a_table_as_atom_table_py_writes_it() {
        let text = "# mdrepo atoms v1\n# elements: mass\n\
            index\tfull_index\tname\tresname\tresnum\ticode\tresidue_index\tchain\tsegid\tmolecule\telement\tformal_charge\tcharge\tmass\n\
            1\t1\tN\tALA\t1\t\t1\t\tP0\t1\tN\t0\t-0.4157\t14.01\n\
            2\t5\tNA\tNA\t10001\tA\t2\tB\t\t2\tNA\t1\t1\t22.99\n";
        let t = read_table(text).unwrap();
        assert_eq!(t.elements, "mass");
        assert_eq!(t.rows.len(), 2);
        assert_eq!(
            t.rows[1],
            TableRow {
                index: 2,
                full_index: 5,
                name: "NA".into(),
                resname: "NA".into(),
                resnum: 10001,
                icode: "A".into(),
                residue_index: 2,
                chain: "B".into(),
                segid: "".into(),
                molecule: 2,
                element: "NA".into(),
                formal_charge: 1,
                charge: 1.0,
                mass: 22.99,
            }
        );
        assert_eq!(t.rows[0].segid, "P0");
        assert_eq!(t.rows[0].charge, -0.4157);
    }

    #[test]
    fn the_elements_line_keeps_its_note() {
        let text = table_text(&[]).replace(
            "# elements: mass",
            "# elements: topology (a bead of 131.19 Da)",
        );
        assert_eq!(
            read_table(&text).unwrap().elements,
            "topology (a bead of 131.19 Da)"
        );
    }

    #[test]
    fn an_empty_table_has_no_rows() {
        assert!(read_table(&table_text(&[])).unwrap().rows.is_empty());
    }

    #[test]
    fn a_long_name_and_a_five_letter_code_are_kept() {
        let t =
            read_table(&table_text(&[("C1234", "A1CIU", 1, "", "C", 0, 1)])).unwrap();
        assert_eq!(
            (t.rows[0].name.as_str(), t.rows[0].resname.as_str()),
            ("C1234", "A1CIU")
        );
    }

    #[test]
    fn a_table_that_is_not_one_is_refused() {
        let good = table_text(&[("N", "ALA", 1, "", "N", 0, 1)]);
        let header = TABLE_COLUMNS.join("\t");
        for (text, want) in [
            (String::new(), "not an mdrepo atoms table"),
            ("REMARK x\n".to_string(), "not an mdrepo atoms table"),
            (
                good.replace("# mdrepo atoms v1", "# mdrepo atoms v2"),
                "not an mdrepo atoms table",
            ),
            (
                good.replace(&header, &header.replace("mass", "weight")),
                "unexpected header",
            ),
            (format!("{TABLE_MAGIC}\n"), "no header"),
            (good.replace("\t12.011\n", "\n"), "13 fields, not 14"),
            (good.replace("\tALA\t1\t", "\tALA\tx\t"), "resnum: "),
            (
                good.replace("\tALA\t1\t", "\tALA\t99999999999\t"),
                "out of range",
            ),
            (good.replace("\t0\t0\t12.011", "\t0\t0\tabc"), "mass: "),
            (
                good.replace("1\t1\tN\t", "2\t1\tN\t"),
                "index 2, expected 1",
            ),
            (
                good.replace("1\t1\tN\t", "1\t0\tN\t"),
                "full_index: 0 is not 1 or more",
            ),
        ] {
            let e = read_table(&text).unwrap_err().to_string();
            assert!(e.contains(want), "{want:?}: {e}");
        }
    }

    #[test]
    fn frame_1_in_angstrom_and_its_cell() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("full.xtc");
        write_xtc(
            &path,
            &[[1.0, -2.5, 300.123], [12345.678, 0.0, 0.004]],
            CUBE,
        );
        let f = first_frame(&path).unwrap();
        assert_eq!(f.xyz.len(), 2);
        for (got, want) in f
            .xyz
            .iter()
            .flatten()
            .zip([1.0, -2.5, 300.123, 12345.678, 0.0, 0.004])
        {
            // XTC precision 1000 in nm: 0.01 A steps
            assert!((got - want).abs() <= 0.0051, "{got} {want}");
        }
        let (len, ang) = f.cell.unwrap();
        assert!(len.iter().all(|l| (l - 50.0).abs() < 1e-4), "{len:?}");
        assert!(ang.iter().all(|a| (a - 90.0).abs() < 1e-4), "{ang:?}");
    }

    #[test]
    fn a_dodecahedron_cell_has_its_angles() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("full.xtc");
        // GROMACS rhombic dodecahedron (xy-square), d = 7 nm
        let d = 7.0f64;
        let b = [
            [d, 0.0, 0.0],
            [0.0, d, 0.0],
            [d / 2.0, d / 2.0, d * 0.5f64.sqrt()],
        ];
        write_xtc(&path, &[[0.0; 3]], b);
        let (len, ang) = first_frame(&path).unwrap().cell.unwrap();
        assert!(len.iter().all(|l| (l - 70.0).abs() < 1e-3), "{len:?}");
        for (a, want) in ang.iter().zip([60.0, 60.0, 90.0]) {
            assert!((a - want).abs() < 1e-3, "{ang:?}");
        }
    }

    #[test]
    fn a_zero_box_is_no_cell() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("full.xtc");
        write_xtc(&path, &[[1.0, 2.0, 3.0]], [[0.0; 3]; 3]);
        assert_eq!(first_frame(&path).unwrap().cell, None);
    }

    #[test]
    fn an_unreadable_trajectory_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let missing = dir.path().join("none.xtc");
        assert!(
            first_frame(&missing)
                .unwrap_err()
                .to_string()
                .contains("none.xtc")
        );
        let junk = dir.path().join("junk.xtc");
        std::fs::write(&junk, b"not an xtc at all").unwrap();
        assert!(first_frame(&junk).is_err());
        let empty = dir.path().join("empty.xtc");
        std::fs::write(&empty, b"").unwrap();
        assert!(first_frame(&empty).is_err());
    }

    fn frame(n: usize) -> Frame {
        Frame {
            xyz: (0..n).map(|i| [i as f64, 0.0, 0.0]).collect(),
            cell: Some(([50.0; 3], [90.0; 3])),
        }
    }

    #[test]
    fn from_table_takes_identity_from_the_table_and_coordinates_from_the_frame() {
        let t = read_table(&table_text(&[
            ("N", "ALA", 10000, "A", "N", 0, 1),
            ("CL", "CL", 10001, "", "CL", -1, 2),
        ]))
        .unwrap();
        let s = from_table(&t, &frame(2)).unwrap();
        assert_eq!(s.cell, Some(([50.0; 3], [90.0; 3])));
        let a = &s.atoms[0];
        assert_eq!(
            (a.name.as_str(), a.resname.as_str(), a.chain.as_str()),
            ("N", "ALA", "A")
        );
        assert_eq!((a.resseq.as_str(), a.resnum), ("10000", 10000));
        assert_eq!((a.hetatm, a.occupancy, a.bfactor), (false, 1.0, 0.0));
        assert_eq!((a.element.as_str(), a.charge), ("N", None));
        assert_eq!(s.atoms[1].charge, Some(-1));
        assert_eq!(s.atoms[1].xyz, [1.0, 0.0, 0.0]);
    }

    #[test]
    fn a_segment_in_the_chain_column_is_blank() {
        // ParmEd reads a psf's segment ID as the chain; cpptraj writes none
        let t = read_table(&table_text(&[
            ("N", "ALA", 1, "P0", "N", 0, 1),
            ("O", "WAT", 2, "SOLV", "O", 0, 2),
            ("C", "LIG", 3, "L", "C", 0, 3),
        ]))
        .unwrap();
        let s = from_table(&t, &frame(3)).unwrap();
        let chains: Vec<&str> = s.atoms.iter().map(|a| a.chain.as_str()).collect();
        assert_eq!(chains, ["", "", "L"]);
    }

    #[test]
    fn a_one_letter_segment_in_the_chain_column_is_blank_too() {
        // ParmEd: a psf atom in segment "P" has chain "P"; a .tpr's chain
        // (pdb2gmx's Protein_chain_A) has no segment and is kept
        let mut text = table_text(&[
            ("N", "ALA", 1, "P", "N", 0, 1),
            ("N", "ALA", 1, "A", "N", 0, 2),
        ]);
        let first = text.lines().nth(3).unwrap().to_string();
        let mut f: Vec<&str> = first.split('\t').collect();
        f[8] = "P";
        text = text.replace(&first, &f.join("\t"));
        let s = from_table(&read_table(&text).unwrap(), &frame(2)).unwrap();
        assert_eq!(
            (s.atoms[0].chain.as_str(), s.atoms[1].chain.as_str()),
            ("", "A")
        );
    }

    #[test]
    fn from_table_needs_one_coordinate_per_atom() {
        let t = read_table(&table_text(&[("N", "ALA", 1, "", "N", 0, 1)])).unwrap();
        let e = from_table(&t, &frame(2)).unwrap_err().to_string();
        assert_eq!(e, "the atom table has 1 atoms, the trajectory 2");
    }
}
