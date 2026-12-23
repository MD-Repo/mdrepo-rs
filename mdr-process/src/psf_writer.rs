//! The standard `.psf`: `full.psf` beside `full.pdb`, `minimal.psf` beside
//! `minimal.pdb`.
//!
//! The standard files are pdb, xtc and psf (Travis, 2026-10-22), and the psf
//! is the graph only: atoms, elements, residues, chains (segments) and bonds.
//! It holds no force-field numbers. The format still has charge, mass and
//! type columns, so the charge is 0, the mass is the element's standard
//! weight and the type is the element symbol. Angles, dihedrals and the rest
//! are empty sections.
//!
//! The bonds come from simulation-processing `extract_bonds.py`, which maps
//! the best topology the upload has onto `full.pdb`'s atoms, or guesses them
//! from distances when it has none, and says which (`BondSource`). Each
//! `minimal.pdb` atom is found in `full.pdb` in order, by atom and residue
//! name, as `psf_elements::rewrite` finds a PDB's atoms in a `.psf`: the
//! minimal file drops whole residues, so the first match onward is the right
//! one. A bond is kept in `minimal.psf` when both its atoms are.
//!
//! The segment of an atom is its chain ID. An atom with a blank chain
//! column (outside every chain, since MDR-106) is in segment WAT, ION or
//! HET, with its residues numbered 1, 2, 3... (`blank_segments`). A
//! minimal.psf atom takes the segment and residue number of its full.pdb
//! atom.
//!
//! Each file written is read back with `psf_elements::parse_psf` and must
//! hold the atoms and bonds it was given, or it is removed: a half-written
//! file is never left to be published.

use anyhow::{Result, anyhow, bail};
use std::{collections::HashMap, fs, path::Path};

use crate::mmcif_writer::MmcifAtoms;
use crate::psf_elements::{WEIGHTS, parse_psf};
use crate::{atoms, pdb_coords};

/// Bonds longer than this (Å, no periodic image) are counted for a warning
pub const LONG_BOND: f64 = 2.2;

/// One ATOM/HETATM record of the first model
#[derive(Debug, Clone, PartialEq)]
pub struct PdbAtom {
    pub name: String,
    pub resname: String,
    /// Residue number and insertion code, as written
    pub resid: String,
    pub segid: String,
    pub element: String,
    pub xyz: [f64; 3],
}

/// What a written psf holds
#[derive(Debug, PartialEq)]
pub struct PsfCounts {
    pub num_atoms: usize,
    pub num_bonds: usize,
    pub long_bonds: usize,
}

// --------------------------------------------------
/// Write `full_psf` and `min_psf` from the two PDBs and `bonds_tsv` (two
/// 1-based `full.pdb` atom serials per line, as extract_bonds.py writes).
/// `title` is one line for the header, e.g. where the bonds came from.
pub fn write_psfs(
    full_pdb: &Path,
    min_pdb: &Path,
    bonds_tsv: &Path,
    full_psf: &Path,
    min_psf: &Path,
    title: &str,
) -> Result<(PsfCounts, PsfCounts)> {
    let full = read_pdb(&fs::read_to_string(full_pdb)?)
        .map_err(|e| anyhow!("{}: {e}", full_pdb.display()))?;
    let min = read_pdb(&fs::read_to_string(min_pdb)?)
        .map_err(|e| anyhow!("{}: {e}", min_pdb.display()))?;
    if full.is_empty() {
        bail!("{} has no atoms", full_pdb.display());
    }
    let in_full =
        find_in_full(&min, &full).map_err(|e| anyhow!("{}: {e}", min_pdb.display()))?;
    write_pair(full, min, &in_full, bonds_tsv, full_psf, min_psf, title)
}

// --------------------------------------------------
/// Write `full_psf` and `min_psf` from the atoms the mmCIF pair is written
/// from when they come from the topology's atom tables (mdrepo-rs#141):
/// names, residues and elements from the tables, the chains as
/// `MmcifAtoms::for_dir` settled them, coordinates from frame 1 of the
/// trajectories. The tables' molecules stand in for full.pdb's TER blocks
/// in the segment rule (`blank_segments`). Otherwise as [`write_psfs`]:
/// the same bonds file, the same segments and residue numbers.
pub fn write_psfs_from_tables(
    atoms: &MmcifAtoms,
    bonds_tsv: &Path,
    full_psf: &Path,
    min_psf: &Path,
    title: &str,
) -> Result<(PsfCounts, PsfCounts)> {
    let Some((full_mol, min_mol)) = &atoms.molecules else {
        bail!("the atoms did not come from the atom tables");
    };
    let full = from_structure(&atoms.full, full_mol)
        .map_err(|e| anyhow!("full.atoms.tsv: {e}"))?;
    let min = from_structure(&atoms.min, min_mol)
        .map_err(|e| anyhow!("minimal.atoms.tsv: {e}"))?;
    if full.is_empty() {
        bail!("full.atoms.tsv has no atoms");
    }
    let in_full = atoms.min_in_full()?;
    write_pair(full, min, &in_full, bonds_tsv, full_psf, min_psf, title)
}

// --------------------------------------------------
/// A structure's atoms as the psf takes them, each with the segment rule
/// applied: a chain ID is the segment; a blank one goes by its molecule
/// (1-based, one per atom) as `read_pdb` goes by TER block
fn from_structure(s: &atoms::Structure, molecules: &[usize]) -> Result<Vec<PdbAtom>> {
    if molecules.len() != s.atoms.len() {
        bail!(
            "{} molecule numbers for {} atoms",
            molecules.len(),
            s.atoms.len()
        );
    }
    let mut out: Vec<PdbAtom> = s
        .atoms
        .iter()
        .zip(molecules)
        .map(|(a, &m)| PdbAtom {
            element: element_of(&a.element, &a.name),
            name: a.name.clone(),
            resname: a.resname.clone(),
            resid: format!("{}{}", a.resseq, a.icode),
            segid: if a.chain.is_empty() {
                format!("\0{}", m.saturating_sub(1))
            } else {
                a.chain.clone()
            },
            xyz: a.xyz,
        })
        .collect();
    blank_segments(&mut out);
    Ok(out)
}

// --------------------------------------------------
/// The part of the psf pair both sources share: each minimal atom takes
/// the segment and residue number of its full atom (`in_full`, 0-based),
/// the bonds are read against full and carried to minimal, and both
/// files are written and read back
fn write_pair(
    full: Vec<PdbAtom>,
    mut min: Vec<PdbAtom>,
    in_full: &[usize],
    bonds_tsv: &Path,
    full_psf: &Path,
    min_psf: &Path,
    title: &str,
) -> Result<(PsfCounts, PsfCounts)> {
    if in_full.len() != min.len() {
        bail!(
            "{} minimal atoms placed in full, of {}",
            in_full.len(),
            min.len()
        );
    }
    if let Some(&bad) = in_full.iter().find(|&&f| f >= full.len()) {
        bail!(
            "minimal atom placed at full atom {} of {}",
            bad + 1,
            full.len()
        );
    }
    let bonds = read_bonds(&fs::read_to_string(bonds_tsv)?, full.len())?;
    // The pair names each residue alike: a minimal atom takes the segment
    // and residue number of its full atom (minimal drops water and ions,
    // so its own WAT/ION/HET numbering would differ)
    for (m, &f) in in_full.iter().enumerate() {
        min[m].segid = full[f].segid.clone();
        min[m].resid = full[f].resid.clone();
    }
    let to_min: HashMap<usize, usize> =
        in_full.iter().enumerate().map(|(m, &f)| (f, m)).collect();
    let min_bonds: Vec<(usize, usize)> = bonds
        .iter()
        .filter_map(|&(i, j)| Some((*to_min.get(&i)?, *to_min.get(&j)?)))
        .collect();

    // The hydrogens left out, when extract_bonds.py wrote them, on the
    // minimal atoms too
    let hydrogens = bonds_tsv.with_file_name(FULL_HYDROGENS);
    if hydrogens.is_file() {
        let text = fs::read_to_string(&hydrogens)?;
        fs::write(
            min_psf.with_extension("hydrogens.tsv"),
            minimal_hydrogens(&text, &to_min, full.len())
                .map_err(|e| anyhow!("{}: {e}", hydrogens.display()))?,
        )?;
    }

    let full_counts = write_checked(full_psf, &full, &bonds, title)?;
    let min_counts = match write_checked(min_psf, &min, &min_bonds, title) {
        Ok(c) => c,
        Err(e) => {
            let _ = fs::remove_file(full_psf);
            return Err(e);
        }
    };
    Ok((full_counts, min_counts))
}

// --------------------------------------------------
/// `extract_bonds.py --hydrogens`'s file, beside bonds.tsv: a full atom's
/// serial and how many hydrogens the topology has on it and the structure
/// does not
pub const FULL_HYDROGENS: &str = "full.hydrogens.tsv";

/// The lines of [`FULL_HYDROGENS`] for the atoms minimal keeps, by minimal
/// serial. `to_min` is full index to minimal index, 0-based.
fn minimal_hydrogens(
    text: &str,
    to_min: &HashMap<usize, usize>,
    num_full: usize,
) -> Result<String> {
    let mut kept = vec![];
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let bad = || anyhow!("not an atom and a count: {line:?}");
        let (serial, count) = line.split_once('\t').ok_or_else(bad)?;
        let serial: usize = serial.trim().parse().map_err(|_| bad())?;
        let count: usize = count.trim().parse().map_err(|_| bad())?;
        if serial == 0 || serial > num_full {
            bail!("atom {serial} of {num_full}");
        }
        if let Some(&m) = to_min.get(&(serial - 1)) {
            kept.push((m + 1, count));
        }
    }
    kept.sort_unstable();
    Ok(kept.iter().map(|(m, n)| format!("{m}\t{n}\n")).collect())
}

// --------------------------------------------------
fn write_checked(
    path: &Path,
    atoms: &[PdbAtom],
    bonds: &[(usize, usize)],
    title: &str,
) -> Result<PsfCounts> {
    let text = psf_text(atoms, bonds, title);
    fs::write(path, &text)?;
    let back = parse_psf(&text);
    let ok = matches!(&back, Ok(p) if p.names.len() == atoms.len() && p.bonds.len() == bonds.len());
    if !ok {
        let _ = fs::remove_file(path);
        bail!(
            "{} did not read back as written: {}",
            path.display(),
            match back {
                Err(e) => e,
                Ok(p) => format!(
                    "{} atoms and {} bonds, not {} and {}",
                    p.names.len(),
                    p.bonds.len(),
                    atoms.len(),
                    bonds.len()
                ),
            }
        );
    }
    Ok(PsfCounts {
        num_atoms: atoms.len(),
        num_bonds: bonds.len(),
        long_bonds: count_long(atoms, bonds),
    })
}

// --------------------------------------------------
/// The atoms of a PDB's first model, with each atom's segment. A coordinate
/// that does not parse is an error (`pdb_coords`); it was read as 0.0, which
/// made every bond to the atom look long.
pub fn read_pdb(text: &str) -> Result<Vec<PdbAtom>> {
    let mut atoms = vec![];
    let mut block = 0usize;
    let mut block_has_atoms = false;
    for (i, line) in text.lines().enumerate() {
        if line.starts_with("ENDMDL") {
            break;
        }
        if line.starts_with("TER") {
            if block_has_atoms {
                block += 1;
                block_has_atoms = false;
            }
            continue;
        }
        if !(line.starts_with("ATOM  ") || line.starts_with("HETATM"))
            || !line.is_ascii()
        {
            continue;
        }
        let col =
            |a: usize, b: usize| line.get(a..b.min(line.len())).unwrap_or("").trim();
        let name = col(12, 16).to_string();
        let chain = col(21, 22);
        // A blank chain column: its TER block, set below once the whole
        // file is read
        let segid = if chain.is_empty() {
            format!("\0{block}")
        } else {
            chain.to_string()
        };
        atoms.push(PdbAtom {
            element: element_of(col(76, 78), &name),
            name,
            // cpptraj right-aligns the residue name in columns 17-20, so a
            // four-letter one (TIP3) starts in the alternate-location column
            resname: col(16, 21).to_string(),
            resid: col(22, 27).to_string(),
            segid,
            xyz: pdb_coords::read_xyz_at(i, line)?,
        });
        block_has_atoms = true;
    }

    blank_segments(&mut atoms);
    Ok(atoms)
}

// --------------------------------------------------
/// Segments for the atoms whose chain column is blank (each marked
/// "\0<TER block>" by `read_pdb`). Since MDR-106 every polymer chain has a
/// letter, so these are what lies outside the chains. cpptraj writes a TER
/// after every molecule, and a segment per TER block made one segment per
/// water (MDR00087113: 131,294). Instead (Ken, 2026-11-03):
///
///   - WAT: water (`sequence::WATER` names); ION: one-atom residues; HET:
///     everything else (ligands, lipids). Residues are numbered 1, 2, 3...
///     in file order within each, so each stays distinct where the pdb
///     repeats numbers (MDR00000778's waters are all residue 1).
///   - In a file with no chain ID at all (no polymer chain, or one left as
///     written), what is not water or an ion keeps a segment per TER block,
///     lettered A, B, ...
///
/// A residue here is a run of atoms with the same TER block, residue name
/// and residue number.
fn blank_segments(atoms: &mut [PdbAtom]) {
    let any_chain_id = atoms.iter().any(|a| !a.segid.starts_with('\0'));
    let mut counts: HashMap<&'static str, usize> = HashMap::new();
    let mut i = 0;
    while i < atoms.len() {
        let Some(block) = atoms[i].segid.strip_prefix('\0').map(str::to_string) else {
            i += 1;
            continue;
        };
        let mut j = i + 1;
        while j < atoms.len()
            && atoms[j].segid == atoms[i].segid
            && atoms[j].resname == atoms[i].resname
            && atoms[j].resid == atoms[i].resid
        {
            j += 1;
        }
        let resname = atoms[i].resname.to_uppercase();
        let class = if crate::sequence::WATER.contains(&resname.as_str()) {
            Some("WAT")
        } else if j - i == 1 {
            Some("ION")
        } else if any_chain_id {
            Some("HET")
        } else {
            None
        };
        for atom in &mut atoms[i..j] {
            match class {
                Some(seg) => atom.segid = seg.to_string(),
                None => atom.segid = block_letter(block.parse().unwrap_or(0)),
            }
        }
        if let Some(seg) = class {
            let n = counts.entry(seg).or_insert(0);
            *n += 1;
            for atom in &mut atoms[i..j] {
                atom.resid = n.to_string();
            }
        }
        i = j;
    }
}

// --------------------------------------------------
/// A, B, ..., Z, then S27, S28, ...
fn block_letter(block: usize) -> String {
    if block < 26 {
        ((b'A' + block as u8) as char).to_string()
    } else {
        format!("S{}", block + 1)
    }
}

// --------------------------------------------------
/// The element column, or a guess from the atom name
pub(crate) fn element_of(column: &str, name: &str) -> String {
    let col = column.trim().to_uppercase();
    if !col.is_empty() && col.chars().all(|c| c.is_ascii_alphabetic()) {
        return col;
    }
    let letters = name
        .trim_start_matches(|c: char| c.is_ascii_digit())
        .to_uppercase();
    if letters.starts_with("CL") || letters.starts_with("BR") {
        letters[..2].to_string()
    } else {
        letters.chars().take(1).collect()
    }
}

// --------------------------------------------------
/// Bonds as 0-based pairs, each atom checked against `num_atoms`
pub fn read_bonds(text: &str, num_atoms: usize) -> Result<Vec<(usize, usize)>> {
    let mut bonds = vec![];
    for (n, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let ids: Vec<usize> = line
            .split_whitespace()
            .map(|w| w.parse::<usize>())
            .collect::<Result<_, _>>()
            .map_err(|_| anyhow!("bonds line {}: {line:?}", n + 1))?;
        match ids[..] {
            [i, j]
                if (1..=num_atoms).contains(&i)
                    && (1..=num_atoms).contains(&j)
                    && i != j =>
            {
                bonds.push((i.min(j) - 1, i.max(j) - 1))
            }
            _ => bail!(
                "bonds line {}: {line:?} is not two of {num_atoms} atoms",
                n + 1
            ),
        }
    }
    bonds.sort_unstable();
    bonds.dedup();
    Ok(bonds)
}

// --------------------------------------------------
/// For each `min` atom, its index in `full`, found in order by atom and
/// residue name
pub fn find_in_full(min: &[PdbAtom], full: &[PdbAtom]) -> Result<Vec<usize>, String> {
    let names = |atoms: &[PdbAtom]| -> Vec<(String, String)> {
        atoms
            .iter()
            .map(|a| (a.name.clone(), a.resname.clone()))
            .collect()
    };
    find_names_in_full(&names(min), &names(full))
}

/// [`find_in_full`] on (atom name, residue name) pairs
pub fn find_names_in_full(
    min: &[(String, String)],
    full: &[(String, String)],
) -> Result<Vec<usize>, String> {
    let mut next = 0;
    let mut found = Vec::with_capacity(min.len());
    for (k, m) in min.iter().enumerate() {
        let Some(i) = (next..full.len()).find(|&i| full[i] == *m) else {
            return Err(format!(
                "atom {} ({} {}) is not in full.pdb after atom {next}",
                k + 1,
                m.0,
                m.1
            ));
        };
        found.push(i);
        next = i + 1;
    }
    Ok(found)
}

// --------------------------------------------------
fn mass_of(element: &str) -> f64 {
    WEIGHTS
        .iter()
        .find(|(e, _)| *e == element)
        .map(|&(_, w)| w)
        .unwrap_or(0.0)
}

// --------------------------------------------------
/// The file, in psfgen's PSF EXT layout
pub fn psf_text(atoms: &[PdbAtom], bonds: &[(usize, usize)], title: &str) -> String {
    let mut s = String::with_capacity(atoms.len() * 100 + bonds.len() * 20 + 1024);
    s.push_str("PSF EXT\n\n");
    s.push_str("         3 !NTITLE\n");
    s.push_str(
        "* MDRepo standard topology: atoms, elements, residues, segments, bonds\n",
    );
    s.push_str(
        "* No force-field parameters: charges 0, masses standard, types = elements\n",
    );
    s.push_str(&format!("* {}\n\n", title.replace('\n', " ")));

    s.push_str(&format!("{:>10} !NATOM\n", atoms.len()));
    for (k, a) in atoms.iter().enumerate() {
        let elem = if a.element.is_empty() {
            "X"
        } else {
            a.element.as_str()
        };
        s.push_str(&format!(
            "{:>10} {:<8} {:<8} {:<8} {:<8} {:<6} {:>10.6}    {:>10.4}  {:>10}\n",
            k + 1,
            trunc(&a.segid, 8),
            trunc(&a.resid, 8),
            trunc(&a.resname, 8),
            trunc(&a.name, 8),
            trunc(elem, 6),
            0.0,
            mass_of(&a.element),
            0
        ));
    }

    s.push_str(&format!("\n{:>10} !NBOND: bonds\n", bonds.len()));
    for chunk in bonds.chunks(4) {
        for &(i, j) in chunk {
            s.push_str(&format!("{:>10}{:>10}", i + 1, j + 1));
        }
        s.push('\n');
    }

    for section in [
        "!NTHETA: angles",
        "!NPHI: dihedrals",
        "!NIMPHI: impropers",
        "!NDON: donors",
        "!NACC: acceptors",
    ] {
        s.push_str(&format!("\n{:>10} {section}\n\n", 0));
    }

    // NNB is followed by one exclusion pointer per atom, all 0 here, as
    // psfgen writes it; some readers count on that block.
    s.push_str(&format!("\n{:>10} !NNB\n\n", 0));
    for chunk in (0..atoms.len()).collect::<Vec<_>>().chunks(8) {
        for _ in chunk {
            s.push_str(&format!("{:>10}", 0));
        }
        s.push('\n');
    }

    s.push_str(&format!("\n{:>10}{:>10} !NGRP NST2\n", 1, 0));
    s.push_str(&format!("{:>10}{:>10}{:>10}\n\n", 0, 0, 0));
    s
}

// --------------------------------------------------
fn trunc(s: &str, n: usize) -> &str {
    s.get(..n).unwrap_or(s)
}

// --------------------------------------------------
fn count_long(atoms: &[PdbAtom], bonds: &[(usize, usize)]) -> usize {
    bonds
        .iter()
        .filter(|&&(i, j)| {
            let (a, b) = (atoms[i].xyz, atoms[j].xyz);
            let d2: f64 = (0..3).map(|k| (a[k] - b[k]).powi(2)).sum();
            d2.sqrt() > LONG_BOND
        })
        .count()
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    fn atom(
        serial: usize,
        name: &str,
        resname: &str,
        chain: char,
        resid: i32,
        element: &str,
        x: f64,
    ) -> String {
        let field = if name.len() < 4 {
            format!(" {name:<3}")
        } else {
            name.to_string()
        };
        format!(
            "ATOM  {serial:5} {field} {resname:<4}{chain}{resid:4}    {x:8.3}{:8.3}{:8.3}  1.00  0.00          {element:>2}\n",
            0.0, 0.0
        )
    }

    /// Two chains with a blank chain column, separated by TER, then a water
    fn blank_chain_pdb() -> String {
        let mut s = String::new();
        s += &atom(1, "N", "ALA", ' ', 1, "N", 0.0);
        s += &atom(2, "CA", "ALA", ' ', 1, "C", 1.45);
        s += "TER\n";
        s += &atom(3, "N", "GLY", ' ', 2, "N", 10.0);
        s += &atom(4, "CA", "GLY", ' ', 2, "C", 11.45);
        s += "TER\n";
        s += &atom(5, "OH2", "TIP3", ' ', 3, "O", 20.0);
        s += &atom(6, "H1", "TIP3", ' ', 3, "H", 20.96);
        s += "END\n";
        s
    }

    #[test]
    fn a_malformed_coordinate_is_an_error_not_zero() {
        // Read as 0.0 before, which made every bond to the atom look long
        for junk in ["  12.3ab", "********", "        "] {
            let mut line = atom(1, "CA", "ALA", 'A', 1, "C", 0.0);
            line.replace_range(46..54, junk);
            let e = read_pdb(&line).unwrap_err().to_string();
            assert!(e.starts_with("line 1: columns 47-54: "), "{junk:?}: {e}");
        }
        let cut = atom(1, "CA", "ALA", 'A', 1, "C", 0.0)[..46].to_string();
        assert!(read_pdb(&cut).is_err());
    }

    #[test]
    fn the_bad_line_is_counted_from_the_top_of_the_file() {
        let mut bad = atom(2, "CA", "ALA", 'A', 2, "C", 0.0);
        bad.replace_range(30..38, "********");
        let pdb = format!("REMARK x\n{}{bad}", atom(1, "CA", "ALA", 'A', 1, "C", 0.0));
        let e = read_pdb(&pdb).unwrap_err().to_string();
        assert!(e.starts_with("line 3: columns 31-38: an overflowed"), "{e}");
    }

    #[test]
    fn write_psfs_names_the_file_with_the_bad_coordinate() -> Result<()> {
        let d = tempfile::tempdir()?;
        let (full, min) = (d.path().join("full.pdb"), d.path().join("minimal.pdb"));
        let mut bad = atom(1, "CA", "ALA", 'A', 1, "C", 0.0);
        bad.replace_range(46..54, "********");
        fs::write(&full, &bad)?;
        fs::write(&min, &bad)?;
        fs::write(d.path().join("bonds.tsv"), "")?;
        let e = write_psfs(
            &full,
            &min,
            &d.path().join("bonds.tsv"),
            &d.path().join("full.psf"),
            &d.path().join("minimal.psf"),
            "t",
        )
        .unwrap_err()
        .to_string();
        assert!(
            e.contains("full.pdb: line 1: columns 47-54: an overflowed"),
            "{e}"
        );
        assert!(!d.path().join("full.psf").exists());
        Ok(())
    }

    #[test]
    fn with_no_chain_id_at_all_ter_blocks_are_segments_but_water_is_wat() {
        let atoms = read_pdb(&blank_chain_pdb()).unwrap();
        let segs: Vec<&str> = atoms.iter().map(|a| a.segid.as_str()).collect();
        assert_eq!(segs, ["A", "A", "B", "B", "WAT", "WAT"]);
        assert_eq!(atoms[4].resid, "1");
        assert_eq!(atoms[4].resname, "TIP3");
        assert_eq!(atoms[5].element, "H");
    }

    #[test]
    fn a_chain_id_is_the_segment() {
        let pdb = atom(1, "N", "ALA", 'X', 1, "N", 0.0)
            + "TER\n"
            + &atom(2, "N", "ALA", 'X', 2, "N", 3.0);
        let atoms = read_pdb(&pdb).unwrap();
        assert_eq!(atoms[0].segid, "X");
        assert_eq!(atoms[1].segid, "X");
    }

    #[test]
    fn blank_atoms_beside_lettered_chains_are_wat_ion_het_renumbered() {
        // Two lettered chains (MDR-106), then a blank two-atom ligand, TER,
        // a lipid, three waters all numbered 1 with a TER after each
        // (MDR00000778's shape), and an ion
        let mut pdb = atom(1, "N", "ALA", 'A', 1, "N", 0.0)
            + &atom(2, "N", "GLY", 'B', 1, "N", 30.0)
            + &atom(3, "C1", "LIG", ' ', 900, "C", 60.0)
            + &atom(4, "O1", "LIG", ' ', 900, "O", 61.0)
            + "TER\n"
            + &atom(5, "P", "POPC", ' ', 7, "P", 70.0)
            + &atom(6, "N", "POPC", ' ', 7, "N", 71.0)
            + "TER\n";
        for (k, x) in [(7, 80.0), (9, 82.0), (11, 84.0)] {
            pdb += &atom(k, "OH2", "TIP3", ' ', 1, "O", x);
            pdb += &atom(k + 1, "H1", "TIP3", ' ', 1, "H", x + 0.96);
            pdb += "TER\n";
        }
        pdb += &atom(13, "SOD", "SOD", ' ', 5, "NA", 90.0);
        let atoms = read_pdb(&pdb).unwrap();
        let got: Vec<(&str, &str)> = atoms
            .iter()
            .map(|a| (a.segid.as_str(), a.resid.as_str()))
            .collect();
        assert_eq!(
            got,
            [
                ("A", "1"),
                ("B", "1"),
                ("HET", "1"),
                ("HET", "1"),
                ("HET", "2"),
                ("HET", "2"),
                ("WAT", "1"),
                ("WAT", "1"),
                ("WAT", "2"),
                ("WAT", "2"),
                ("WAT", "3"),
                ("WAT", "3"),
                ("ION", "1"),
            ]
        );
    }

    #[test]
    fn the_psf_reads_back_with_its_atoms_bonds_and_masses() {
        let atoms = read_pdb(&blank_chain_pdb()).unwrap();
        let bonds = vec![(0, 1), (2, 3), (4, 5)];
        let text = psf_text(&atoms, &bonds, "bonds from test.psf");
        let back = parse_psf(&text).unwrap();
        assert_eq!(back.names, ["N", "CA", "N", "CA", "OH2", "H1"]);
        assert_eq!(back.bonds, bonds);
        assert_eq!(back.charges, [0.0; 6]);
        assert!((back.masses[1] - 12.011).abs() < 1e-6);
        assert!((back.masses[5] - 1.008).abs() < 1e-6);
        assert!(back.residues[0].starts_with("A 1 ALA"));
        assert!(back.residues[4].starts_with("WAT 1 TIP3"));
        assert!(text.contains("* bonds from test.psf"));
    }

    #[test]
    fn bonds_are_checked_against_the_atoms() {
        assert_eq!(
            read_bonds("1\t2\n2 3\n2\t1\n", 3).unwrap(),
            [(0, 1), (1, 2)]
        );
        assert!(read_bonds("1\t4\n", 3).is_err());
        assert!(read_bonds("1\t1\n", 3).is_err());
        assert!(read_bonds("1 2 3\n", 3).is_err());
        assert!(read_bonds("a b\n", 3).is_err());
    }

    #[test]
    fn minimal_atoms_are_found_in_full_in_order() {
        let full = read_pdb(&blank_chain_pdb()).unwrap();
        let min: Vec<PdbAtom> = full[..4].to_vec();
        assert_eq!(find_in_full(&min, &full).unwrap(), [0, 1, 2, 3]);
        let mut wrong = full[..2].to_vec();
        wrong[1].name = "CB".into();
        assert!(find_in_full(&wrong, &full).is_err());
    }

    #[test]
    fn write_psfs_drops_bonds_to_atoms_minimal_does_not_keep() -> Result<()> {
        let dir = tempdir()?;
        let full_pdb = dir.path().join("full.pdb");
        let min_pdb = dir.path().join("minimal.pdb");
        let bonds = dir.path().join("bonds.tsv");
        fs::write(&full_pdb, blank_chain_pdb())?;
        // minimal: the two chains, water stripped, rotated (other xyz)
        let min_text: String = blank_chain_pdb()
            .lines()
            .filter(|l| !l.contains("TIP3"))
            .map(|l| format!("{l}\n"))
            .collect();
        fs::write(&min_pdb, min_text)?;
        fs::write(&bonds, "1\t2\n3\t4\n5\t6\n")?;
        let (full_psf, min_psf) =
            (dir.path().join("full.psf"), dir.path().join("minimal.psf"));
        let (f, m) = write_psfs(&full_pdb, &min_pdb, &bonds, &full_psf, &min_psf, "t")?;
        assert_eq!((f.num_atoms, f.num_bonds), (6, 3));
        assert_eq!((m.num_atoms, m.num_bonds), (4, 2));
        assert_eq!(
            parse_psf(&fs::read_to_string(&min_psf)?).unwrap().bonds,
            [(0, 1), (2, 3)]
        );
        Ok(())
    }

    #[test]
    fn a_minimal_atom_missing_from_full_writes_nothing() -> Result<()> {
        let dir = tempdir()?;
        let full_pdb = dir.path().join("full.pdb");
        let min_pdb = dir.path().join("minimal.pdb");
        let bonds = dir.path().join("bonds.tsv");
        fs::write(&full_pdb, blank_chain_pdb())?;
        fs::write(&min_pdb, atom(1, "ZZ", "UNK", 'A', 1, "C", 0.0))?;
        fs::write(&bonds, "1\t2\n")?;
        let (full_psf, min_psf) =
            (dir.path().join("full.psf"), dir.path().join("minimal.psf"));
        assert!(
            write_psfs(&full_pdb, &min_pdb, &bonds, &full_psf, &min_psf, "t").is_err()
        );
        assert!(!full_psf.exists() && !min_psf.exists());
        Ok(())
    }

    #[test]
    fn long_bonds_are_counted() {
        let atoms = read_pdb(&blank_chain_pdb()).unwrap();
        // N(0) to N(10): a 10 A "bond"
        assert_eq!(count_long(&atoms, &[(0, 1), (0, 2)]), 1);
    }

    #[test]
    fn segments_past_z_are_numbered() {
        assert_eq!(block_letter(0), "A");
        assert_eq!(block_letter(25), "Z");
        assert_eq!(block_letter(26), "S27");
    }

    // ----------------------------------------------
    // The psf from the atom tables (mdrepo-rs#141)

    /// One test atom: (name, resname, resnum, icode, chain, molecule,
    /// element, x); a TER follows it in the pdb when it ends its molecule
    type T<'a> = (&'a str, &'a str, i32, &'a str, &'a str, usize, &'a str, f64);

    /// The pdb cpptraj would write for `atoms`: names cut to 4 columns,
    /// residue numbers wrapped at 10,000, a TER after each molecule
    fn pdb_of(atoms: &[T]) -> String {
        let mut s = String::new();
        for (i, &(name, resname, resnum, icode, chain, mol, element, x)) in
            atoms.iter().enumerate()
        {
            let name: String = name.chars().take(4).collect();
            let field = if name.len() < 4 {
                format!(" {name:<3}")
            } else {
                name
            };
            let chain = if chain.is_empty() { " " } else { chain };
            let icode = if icode.is_empty() { " " } else { icode };
            s += &format!(
                "ATOM  {:5} {field} {resname:<4}{chain}{:4}{icode}   {x:8.3}{:8.3}{:8.3}  1.00  0.00          {element:>2}\n",
                i + 1,
                resnum % 10_000,
                0.0,
                0.0
            );
            if atoms.get(i + 1).is_none_or(|n| n.5 != mol) {
                s += "TER\n";
            }
        }
        s + "END\n"
    }

    /// atom_table.py's text for `atoms`; `full_index` 1-based per atom
    fn table_of(atoms: &[T], full_index: &[usize]) -> String {
        let mut s = format!(
            "{}\n# elements: mass\n{}\n",
            atoms::TABLE_MAGIC,
            atoms::TABLE_COLUMNS.join("\t")
        );
        let mut residue = 0;
        let mut last = None;
        for (i, &(name, resname, resnum, icode, chain, mol, element, _)) in
            atoms.iter().enumerate()
        {
            if last != Some((resnum, icode, resname)) {
                residue += 1;
                last = Some((resnum, icode, resname));
            }
            s += &format!(
                "{}\t{}\t{name}\t{resname}\t{resnum}\t{icode}\t{residue}\t{chain}\t\t{mol}\t{element}\t0\t0\t1\n",
                i + 1,
                full_index[i]
            );
        }
        s
    }

    /// A processed trajectory folder: full.pdb, minimal.pdb (the atoms of
    /// `full` at 0-based `keep`), both tables and both one-frame xtcs
    fn table_dir(full: &[T], keep: &[usize]) -> tempfile::TempDir {
        let dir = tempdir().unwrap();
        let min: Vec<T> = keep.iter().map(|&k| full[k]).collect();
        let all: Vec<usize> = (1..=full.len()).collect();
        let kept: Vec<usize> = keep.iter().map(|k| k + 1).collect();
        for (prefix, atoms, idx) in [("full", full, &all), ("minimal", &min[..], &kept)]
        {
            fs::write(dir.path().join(format!("{prefix}.pdb")), pdb_of(atoms)).unwrap();
            fs::write(
                dir.path().join(format!("{prefix}.atoms.tsv")),
                table_of(atoms, idx),
            )
            .unwrap();
            let xyz: Vec<[f64; 3]> = atoms.iter().map(|a| [a.7, 0.0, 0.0]).collect();
            atoms::testing::write_xtc(
                &dir.path().join(format!("{prefix}.xtc")),
                &xyz,
                [[9.0, 0.0, 0.0], [0.0, 9.0, 0.0], [0.0, 0.0, 9.0]],
            );
        }
        dir
    }

    /// The psf pair written both ways in `dir`: (pdbs full, pdbs min,
    /// tables full, tables min)
    fn both_ways(dir: &Path, bonds: &str) -> (String, String, String, String) {
        let d = |f: &str| dir.join(f);
        fs::write(d("bonds.tsv"), bonds).unwrap();
        write_psfs(
            &d("full.pdb"),
            &d("minimal.pdb"),
            &d("bonds.tsv"),
            &d("a-full.psf"),
            &d("a-min.psf"),
            "t",
        )
        .unwrap();
        let atoms = MmcifAtoms::from_tables(dir).unwrap();
        write_psfs_from_tables(
            &atoms,
            &d("bonds.tsv"),
            &d("b-full.psf"),
            &d("b-min.psf"),
            "t",
        )
        .unwrap();
        let r = |f: &str| fs::read_to_string(d(f)).unwrap();
        (
            r("a-full.psf"),
            r("a-min.psf"),
            r("b-full.psf"),
            r("b-min.psf"),
        )
    }

    /// The psf's atom lines as (segment, resid, resname, name, element, mass)
    fn atom_fields(psf: &str) -> Vec<(String, String, String, String, String, String)> {
        let text = parse_section(psf, "!NATOM");
        text.iter()
            .map(|l| {
                let w: Vec<&str> = l.split_whitespace().collect();
                (
                    w[1].into(),
                    w[2].into(),
                    w[3].into(),
                    w[4].into(),
                    w[5].into(),
                    w[7].into(),
                )
            })
            .collect()
    }

    /// The psf's bonds, 1-based pairs
    fn bond_pairs(psf: &str) -> Vec<(usize, usize)> {
        let mut lines = psf.lines().skip_while(|l| !l.contains("!NBOND"));
        lines.next();
        let ids: Vec<usize> = lines
            .take_while(|l| !l.trim().is_empty())
            .flat_map(|l| {
                l.split_whitespace()
                    .map(|w| w.parse().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect();
        ids.chunks(2).map(|p| (p[0], p[1])).collect()
    }

    fn parse_section<'a>(psf: &'a str, tag: &str) -> Vec<&'a str> {
        let mut lines = psf.lines().skip_while(|l| !l.contains(tag));
        let n: usize = lines
            .next()
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        lines.take(n).collect()
    }

    /// Chain A (ALA, GLY), a ligand, two waters and an ion, each its own
    /// molecule after the chain
    fn system() -> Vec<T<'static>> {
        vec![
            ("N", "ALA", 1, "", "A", 1, "N", 0.0),
            ("CA", "ALA", 1, "", "A", 1, "C", 1.45),
            ("C", "ALA", 1, "", "A", 1, "C", 2.5),
            ("N", "GLY", 2, "", "A", 1, "N", 3.8),
            ("CA", "GLY", 2, "", "A", 1, "C", 5.2),
            ("C1", "LIG", 3, "", "", 2, "C", 10.0),
            ("N1", "LIG", 3, "", "", 2, "N", 11.4),
            ("O1", "LIG", 3, "", "", 2, "O", 12.6),
            ("OW", "HOH", 4, "", "", 3, "O", 20.0),
            ("HW1", "HOH", 4, "", "", 3, "H", 20.96),
            ("HW2", "HOH", 4, "", "", 3, "H", 19.7),
            ("OW", "HOH", 5, "", "", 4, "O", 25.0),
            ("HW1", "HOH", 5, "", "", 4, "H", 25.96),
            ("HW2", "HOH", 5, "", "", 4, "H", 24.7),
            ("NA", "NA", 6, "", "", 5, "NA", 30.0),
        ]
    }

    const SYSTEM_BONDS: &str =
        "1 2\n2 3\n3 4\n4 5\n6 7\n7 8\n9 10\n9 11\n12 13\n12 14\n";

    #[test]
    fn tables_that_match_the_pdbs_give_the_same_psf_pair() {
        // minimal keeps the chain and the ligand (drops water and the ion)
        let dir = table_dir(&system(), &[0, 1, 2, 3, 4, 5, 6, 7]);
        let (af, am, bf, bm) = both_ways(dir.path(), SYSTEM_BONDS);
        assert_eq!(af, bf);
        assert_eq!(am, bm);
        // and the segment rule did its work on both
        let segs: Vec<String> = atom_fields(&bf).into_iter().map(|f| f.0).collect();
        assert_eq!(
            segs,
            [
                "A", "A", "A", "A", "A", "HET", "HET", "HET", "WAT", "WAT", "WAT",
                "WAT", "WAT", "WAT", "ION"
            ]
        );
        // minimal keeps the chain's 4 bonds and the ligand's 2
        assert_eq!(
            bond_pairs(&bm),
            [(1, 2), (2, 3), (3, 4), (4, 5), (6, 7), (7, 8)]
        );
    }

    #[test]
    fn without_chain_ids_the_molecules_stand_in_for_ter_blocks() {
        // Two ligands and a water, no chain ID anywhere: each ligand is
        // its own lettered segment, as by TER block from the pdb
        let atoms: Vec<T> = vec![
            ("C1", "LIG", 1, "", "", 1, "C", 0.0),
            ("O1", "LIG", 1, "", "", 1, "O", 1.2),
            ("C1", "LIG", 2, "", "", 2, "C", 5.0),
            ("O1", "LIG", 2, "", "", 2, "O", 6.2),
            ("OW", "HOH", 3, "", "", 3, "O", 9.0),
            ("HW1", "HOH", 3, "", "", 3, "H", 9.96),
        ];
        let dir = table_dir(&atoms, &[0, 1, 2, 3]);
        let (af, am, bf, bm) = both_ways(dir.path(), "1 2\n3 4\n5 6\n");
        assert_eq!((&af, &am), (&bf, &bm));
        let segs: Vec<String> = atom_fields(&bf).into_iter().map(|f| f.0).collect();
        assert_eq!(segs, ["A", "A", "B", "B", "WAT", "WAT"]);
    }

    #[test]
    fn the_tables_keep_what_the_pdb_loses() {
        // a residue number past 9,999 (the pdb wraps it to 5), an
        // insertion code, a five-letter atom name (the pdb keeps four),
        // and an element the pdb's column gets wrong (gmx wrote C for
        // MDR00004407's NBL, 14.007 Da)
        let atoms: Vec<T> = vec![
            ("N", "ALA", 10005, "", "A", 1, "N", 0.0),
            ("CA", "ALA", 10005, "", "A", 1, "C", 1.45),
            ("N", "GLY", 52, "A", "A", 1, "N", 3.8),
            ("CA", "GLY", 52, "A", "A", 1, "C", 5.2),
            ("C1ABC", "LIG", 3, "", "", 2, "C", 10.0),
            ("NBL", "LIG", 3, "", "", 2, "N", 11.4),
        ];
        let dir = table_dir(&atoms, &[0, 1, 2, 3, 4, 5]);
        // the pdb says carbon for NBL
        let pdb = fs::read_to_string(dir.path().join("full.pdb")).unwrap();
        let pdb = pdb.replacen(
            "  1.00  0.00           N\nTER",
            "  1.00  0.00           C\nTER",
            1,
        );
        fs::write(dir.path().join("full.pdb"), pdb).unwrap();
        let (af, _, bf, bm) = both_ways(dir.path(), "1 2\n3 4\n5 6\n");
        let (a, b) = (atom_fields(&af), atom_fields(&bf));
        assert_eq!((a[0].1.as_str(), b[0].1.as_str()), ("5", "10005"));
        assert_eq!((a[2].1.as_str(), b[2].1.as_str()), ("52A", "52A"));
        assert_eq!((a[4].3.as_str(), b[4].3.as_str()), ("C1AB", "C1ABC"));
        assert_eq!(
            (
                a[5].4.as_str(),
                a[5].5.as_str(),
                b[5].4.as_str(),
                b[5].5.as_str()
            ),
            ("C", "12.0110", "N", "14.0070")
        );
        // minimal takes full's residue numbers
        assert_eq!(atom_fields(&bm)[0].1, "10005");
    }

    #[test]
    fn a_blank_table_element_is_guessed_from_the_name() {
        let s = atoms::Structure {
            atoms: vec![atoms::Atom {
                hetatm: false,
                name: "CA".into(),
                resname: "ALA".into(),
                chain: "A".into(),
                resseq: "1".into(),
                resnum: 1,
                icode: String::new(),
                xyz: [0.0; 3],
                occupancy: 1.0,
                bfactor: 0.0,
                element: String::new(),
                charge: None,
            }],
            cell: None,
        };
        let out = from_structure(&s, &[1]).unwrap();
        assert_eq!(out[0].element, "C");
        assert_eq!(out[0].segid, "A");
    }

    #[test]
    fn molecule_numbers_must_cover_every_atom() {
        let s = atoms::Structure::default();
        let e = from_structure(&s, &[1]).unwrap_err().to_string();
        assert!(e.contains("1 molecule numbers for 0 atoms"), "{e}");
    }

    #[test]
    fn atoms_from_the_pdbs_are_refused() {
        let dir = table_dir(&system(), &[0, 1, 2, 3, 4]);
        let d = |f: &str| dir.path().join(f);
        fs::write(d("bonds.tsv"), "").unwrap();
        let atoms = MmcifAtoms::from_pdbs(&d("full.pdb"), &d("minimal.pdb")).unwrap();
        let e = write_psfs_from_tables(
            &atoms,
            &d("bonds.tsv"),
            &d("f.psf"),
            &d("m.psf"),
            "t",
        )
        .unwrap_err()
        .to_string();
        assert!(e.contains("did not come from the atom tables"), "{e}");
        assert!(!d("f.psf").exists());
    }

    #[test]
    fn minimal_atoms_are_placed_by_the_tables_full_index() {
        // minimal keeps the second water only: by name it would be found
        // at the first; the table's full_index says the second
        let dir = table_dir(&system(), &[11, 12, 13]);
        let (_, am, _, bm) = both_ways(dir.path(), SYSTEM_BONDS);
        let resid = |psf: &str| atom_fields(psf)[0].1.clone();
        assert_eq!((resid(&am).as_str(), resid(&bm).as_str()), ("1", "2"));
        // the second water's two bonds, renumbered into minimal
        assert_eq!(bond_pairs(&bm), [(1, 2), (1, 3)]);
    }

    #[test]
    fn a_bond_past_the_tables_atoms_is_an_error_and_nothing_is_written() {
        let dir = table_dir(&system(), &[0, 1, 2, 3, 4]);
        let d = |f: &str| dir.path().join(f);
        fs::write(d("bonds.tsv"), "1 2\n15 16\n").unwrap();
        let atoms = MmcifAtoms::from_tables(dir.path()).unwrap();
        let e = write_psfs_from_tables(
            &atoms,
            &d("bonds.tsv"),
            &d("f.psf"),
            &d("m.psf"),
            "t",
        )
        .unwrap_err()
        .to_string();
        assert!(e.contains("is not two of 15 atoms"), "{e}");
        assert!(!d("f.psf").exists() && !d("m.psf").exists());
    }

    #[test]
    fn the_hydrogens_go_with_the_atoms_minimal_keeps() {
        let to_min = HashMap::from([(0, 1), (2, 0), (5, 2)]);
        let get = |text: &str| minimal_hydrogens(text, &to_min, 6);
        assert_eq!(get("1\t3\n2\t1\n3\t2\n").unwrap(), "1\t2\n2\t3\n");
        assert_eq!(get("").unwrap(), "");
        assert_eq!(get("6\t1\n\n").unwrap(), "3\t1\n");
        for bad in ["0\t1\n", "7\t1\n", "1 1\n", "x\t1\n", "1\t-1\n"] {
            assert!(get(bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn write_pair_writes_minimal_hydrogens_only_when_full_has_them() {
        let dir = tempdir().unwrap();
        let d = |f: &str| dir.path().join(f);
        fs::write(d("bonds.tsv"), "1\t2\n").unwrap();
        let atom = |name: &str| PdbAtom {
            name: name.into(),
            resname: "MOL".into(),
            resid: "1".into(),
            segid: "A".into(),
            element: "C".into(),
            xyz: [0.0; 3],
        };
        let write = || {
            write_pair(
                vec![atom("C1"), atom("C2")],
                vec![atom("C2")],
                &[1],
                &d("bonds.tsv"),
                &d("full.psf"),
                &d("minimal.psf"),
                "t",
            )
        };
        write().unwrap();
        assert!(!d("minimal.hydrogens.tsv").exists());
        fs::write(d(FULL_HYDROGENS), "1\t3\n2\t2\n").unwrap();
        write().unwrap();
        let got = fs::read_to_string(d("minimal.hydrogens.tsv")).unwrap();
        assert_eq!(got, "1\t2\n");
        // of another structure: no psf rather than a wrong one
        fs::write(d(FULL_HYDROGENS), "3\t3\n").unwrap();
        assert!(write().unwrap_err().to_string().contains("atom 3 of 2"));
    }

    #[test]
    fn write_pair_refuses_a_placement_outside_full() {
        let dir = tempdir().unwrap();
        let bonds = dir.path().join("b.tsv");
        fs::write(&bonds, "").unwrap();
        let atom = |name: &str| PdbAtom {
            name: name.into(),
            resname: "ALA".into(),
            resid: "1".into(),
            segid: "A".into(),
            element: "C".into(),
            xyz: [0.0; 3],
        };
        let (f, m) = (dir.path().join("f.psf"), dir.path().join("m.psf"));
        let e = write_pair(
            vec![atom("CA")],
            vec![atom("CA")],
            &[1],
            &bonds,
            &f,
            &m,
            "t",
        )
        .unwrap_err()
        .to_string();
        assert!(e.contains("full atom 2 of 1"), "{e}");
        let e =
            write_pair(vec![atom("CA")], vec![atom("CA")], &[], &bonds, &f, &m, "t")
                .unwrap_err()
                .to_string();
        assert!(e.contains("0 minimal atoms placed in full, of 1"), "{e}");
        assert!(!f.exists());
    }
}
