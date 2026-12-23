//! Check that a simulation's processed files agree with each other.
//!
//! WHY THIS EXISTS. The checks we had looked at each file alone -- atom
//! counts, coordinate ranges, a .gro box line being present -- and at storage
//! (size, checksum). Nothing read what was inside a trajectory beyond that.
//! So a box-less run whose XTC frames carried an uninitialized box ([inf,
//! -inf, ...], or -7083.2 nm, or -6.9e14 nm) passed everything, for years:
//! cpptraj writes whatever memory holds when told nothing about the box, and
//! an old-vs-new byte comparison could not tell that from noise. Found
//! 2026-11-09 on MDR00105222 (simulation-processing #44).
//!
//! Five checks, each returning [`Finding`]s:
//!
//! - **box**: every frame's box is finite and either zero in every frame or
//!   a real cell in every frame (three vectors 0.1-10,000 nm enclosing a
//!   volume); it matches the pipeline's own box decision when given;
//!   full.pdb's CRYST1 agrees with full.xtc's first frame. Lengths and angles
//!   are compared, not the matrix: the RMS fit rotates the box.
//! - **time**: frame times are finite and never go backwards (fail); a
//!   repeated time (a restart joined with its boundary frame twice) or no
//!   time axis at all (released 2025 sampled.xtc: every frame at 0 ps) warn;
//!   uneven spacing is reported only, since some simulations skip time.
//!   full.xtc and minimal.xtc have the same frames. Given an XTC source, its
//!   times must match full.xtc's: the conversion can stamp an even grid over
//!   a source that skipped time.
//! - **atoms**: every file of a set (full: psf, pdb, mmcif, xtc; minimal: the
//!   same plus sampled.xtc) has the same atoms in the same order as the .psf,
//!   the topology, with the same names and residue names, split into the
//!   same residues (numbering may differ -- .psf restarts it per segment,
//!   cpptraj's .pdb does not -- reported as info); elements are real element
//!   symbols; .pdb and .mmcif coordinates equal the trajectory's first frame
//!   within the formats' precision, after taking out a shift of the whole
//!   structure of up to 0.1 A (gmx trjconv's fit, reported as info). .gro
//!   files are not checked: they are to
//!   be deprecated, and full.gro is the submitter's structure, not frame 0.
//! - **solute**: minimal keeps every residue of full except water, the
//!   stripped ions and lipids, as many of each (fail): a ligand stripped
//!   from minimal (MISATO's MOL, 2025-10-14..2026-04-29) passed every other
//!   check, since those compare files within the full or minimal set.
//! - **solvent**: the other way round, minimal keeps none of what it is
//!   meant to strip: no residue named as water, a stripped ion or a lipid,
//!   and no three-atom residue of one O and two H (fail); a minimal holding
//!   more than half of full's atoms warns. Desmond's water `T3P`, missing
//!   from the strip list, left all of Zenodo 4501408's water in minimal.
//!   minimal_lipid.* is not read.
//!
//! Read-only. A missing file is skipped, so the same checks run on a fresh
//! `process` output (no .psf/.mmcif yet), on an MDR-108 build (orig/ + new/,
//! no full.xtc), or on a release fetched from IRODS. The rules were tuned on
//! real outputs (25 processed folders, 30 MDR-108 builds) on 2026-11-09,
//! first as simulation-processing's check_outputs.py (#47).

use crate::pdb_coords;
use anyhow::{Result, anyhow, bail};
use serde::Serialize;
use std::{
    collections::{HashMap, HashSet},
    fmt, fs,
    path::{Path, PathBuf},
};

/// XTC stores nm to 3 decimals by default (0.01 A steps) and PDB A to 3, so
/// the worst honest disagreement is about 0.01 A; 0.02 A leaves room.
pub const COORD_TOL_A: f64 = 0.02;
/// The most the whole structure may be shifted from frame 0 (see
/// [`compare_coords`]). Seen: 0.028 A (DDD 4gm3); 0.1 A leaves room and is
/// still far below any real misplacement.
pub const SHIFT_TOL_A: f64 = 0.1;
const BOX_LEN_RTOL: f64 = 2e-3;
const BOX_ANGLE_TOL_DEG: f64 = 0.2;
const ZERO: f64 = 1e-6;

const ELEMENTS: &str = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc \
    Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd \
    Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu \
    Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm \
    Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og D";

type Mat3 = [[f64; 3]; 3];
type Xyz = [f64; 3];

// --------------------------------------------------
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Level {
    Fail,
    Warn,
    Info,
}

impl fmt::Display for Level {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Level::Fail => "FAIL",
            Level::Warn => "WARN",
            Level::Info => "INFO",
        })
    }
}

/// One result of one check
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Finding {
    pub check: &'static str,
    pub level: Level,
    pub file: String,
    pub message: String,
}

fn finding(check: &'static str, level: Level, file: &str, message: String) -> Finding {
    Finding {
        check,
        level,
        file: file.to_string(),
        message,
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Atom {
    pub name: String,
    pub resname: String,
    pub resid: i64,
    pub element: String,
}

/// A structure or topology file's atoms; coordinates in angstroms, or None
#[derive(Debug, Clone)]
pub struct Structure {
    pub name: String,
    pub atoms: Vec<Atom>,
    pub xyz: Option<Vec<Xyz>>,
    /// Residue numbers wrap at this (the .pdb's 4 columns)
    pub resid_wrap: Option<i64>,
    /// The widest residue and atom names the format can hold
    pub resname_width: Option<usize>,
    pub name_width: Option<usize>,
}

/// What the checks need from a trajectory, read once
#[derive(Debug, Clone)]
pub struct Frames {
    pub name: String,
    pub natoms: usize,
    pub times: Vec<f64>,
    /// One 3x3 box per frame, nm, rows the box vectors
    pub boxes: Vec<Mat3>,
    /// The first frame's coordinates, angstroms
    pub first_xyz: Option<Vec<Xyz>>,
}

// --- readers ---------------------------------------------------------------
fn base_name(path: &Path) -> String {
    path.file_name().map_or(path.display().to_string(), |n| {
        n.to_string_lossy().to_string()
    })
}

/// Times, boxes and the first frame of an XTC.
///
/// molly asserts on a frame header whose two atom counts disagree, which on
/// a damaged file would panic; that is caught here and reported as an
/// unreadable file like any other read error.
pub fn read_xtc(path: &Path) -> Result<Frames> {
    let path_buf = path.to_path_buf();
    let read = std::panic::catch_unwind(move || -> Result<Frames> {
        let mut reader = molly::XTCReader::open(&path_buf)?;
        let mut frames = Frames {
            name: base_name(&path_buf),
            natoms: 0,
            times: vec![],
            boxes: vec![],
            first_xyz: None,
        };
        loop {
            let mut frame = molly::Frame::default();
            match reader.read_frame(&mut frame) {
                Ok(()) => {}
                Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
                Err(e) => return Err(e.into()),
            }
            let b = frame.boxvec_cols_2d();
            frames.boxes.push(b.map(|row| row.map(f64::from)));
            frames.times.push(f64::from(frame.time));
            if frames.first_xyz.is_none() {
                frames.natoms = frame.natoms();
                frames.first_xyz = Some(
                    frame
                        .coords()
                        .map(|p| p.map(|v| f64::from(v) * 10.0))
                        .collect(),
                );
            }
        }
        Ok(frames)
    });
    match read {
        Ok(r) => r,
        Err(_) => bail!(
            "{}: the XTC reader stopped on a damaged frame",
            path.display()
        ),
    }
}

/// The atoms of an XTC, from its first frame alone
pub fn count_xtc_atoms(path: &Path) -> Result<usize> {
    let path_buf = path.to_path_buf();
    let read = std::panic::catch_unwind(move || -> Result<usize> {
        let mut frame = molly::Frame::default();
        molly::XTCReader::open(&path_buf)?.read_frame(&mut frame)?;
        Ok(frame.natoms())
    });
    match read {
        Ok(r) => r,
        Err(_) => bail!("the XTC reader stopped on a damaged frame"),
    }
}

/// The ATOM/HETATM records of a PDB's first model. Read line by line, and
/// not as UTF-8: a full.pdb can be hundreds of MB.
pub fn count_pdb_atoms(path: &Path) -> Result<usize> {
    use std::io::BufRead;
    let mut reader = std::io::BufReader::new(fs::File::open(path)?);
    let (mut line, mut count) = (vec![], 0);
    while reader.read_until(b'\n', &mut line)? > 0 {
        if line.starts_with(b"ATOM  ") || line.starts_with(b"HETATM") {
            count += 1;
        } else if line.starts_with(b"ENDMDL") {
            break;
        }
        line.clear();
    }
    Ok(count)
}

fn int(s: &str) -> i64 {
    s.trim().parse().unwrap_or(0)
}

fn float(s: &str) -> Result<f64> {
    s.trim()
        .parse()
        .map_err(|e| anyhow!("not a number {:?}: {e}", s.trim()))
}

/// Columns `a..b` of a line, as far as the line reaches
fn cols(line: &str, a: usize, b: usize) -> &str {
    let n = line.len();
    if a >= n {
        ""
    } else {
        line.get(a..b.min(n)).unwrap_or("")
    }
}

/// ATOM/HETATM records of the first model. cpptraj writes a 4-letter
/// residue name from column 17 (TIP3), so the name is read from there.
pub fn read_pdb(path: &Path) -> Result<Structure> {
    let text = fs::read_to_string(path)?;
    let (mut atoms, mut xyz) = (vec![], vec![]);
    for (i, line) in text.lines().enumerate() {
        if line.starts_with("ATOM  ") || line.starts_with("HETATM") {
            atoms.push(Atom {
                name: cols(line, 12, 16).trim().to_string(),
                resname: cols(line, 16, 21).trim().to_string(),
                resid: int(cols(line, 22, 26)),
                element: cols(line, 76, 78).trim().to_string(),
            });
            xyz.push(pdb_coords::read_xyz_at(i, line)?);
        } else if line.starts_with("ENDMDL") {
            break;
        }
    }
    Ok(Structure {
        name: base_name(path),
        atoms,
        xyz: Some(xyz),
        resid_wrap: Some(10000),
        resname_width: Some(4),
        name_width: Some(4),
    })
}

/// CRYST1 a b c alpha beta gamma, or None if there is none before the atoms
pub fn read_pdb_cryst1(path: &Path) -> Result<Option<[f64; 6]>> {
    for line in fs::read_to_string(path)?.lines() {
        if line.starts_with("CRYST1") {
            let spans = [(6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54)];
            let mut c = [0.0; 6];
            for (v, (a, b)) in c.iter_mut().zip(spans) {
                *v = float(cols(line, a, b))?;
            }
            return Ok(Some(c));
        }
        if line.starts_with("ATOM  ") || line.starts_with("HETATM") {
            return Ok(None);
        }
    }
    Ok(None)
}

/// The !NATOM section: id segid resid resname name type charge mass
pub fn read_psf(path: &Path) -> Result<Structure> {
    let text = fs::read_to_string(path)?;
    let mut lines = text.lines();
    let mut atoms = vec![];
    while let Some(line) = lines.next() {
        if line.contains("!NATOM") {
            let n: usize = line
                .split_whitespace()
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| anyhow!("unreadable !NATOM line {line:?}"))?;
            for _ in 0..n {
                let f: Vec<&str> = lines
                    .next()
                    .ok_or_else(|| anyhow!("fewer than {n} atom lines"))?
                    .split_whitespace()
                    .collect();
                if f.len() < 5 {
                    bail!("short atom line: {}", f.join(" "));
                }
                atoms.push(Atom {
                    name: f[4].to_string(),
                    resname: f[3].to_string(),
                    resid: int(f[2]),
                    element: String::new(),
                });
            }
            break;
        }
    }
    Ok(Structure {
        name: base_name(path),
        atoms,
        xyz: None,
        resid_wrap: None,
        resname_width: None,
        name_width: None,
    })
}

/// Whitespace-separated mmCIF values; '...' and "..." may hold spaces and
/// end at a quote followed by whitespace or the end of the line.
fn cif_tokens(line: &str) -> Vec<String> {
    let chars: Vec<char> = line.chars().collect();
    let (mut out, mut i) = (vec![], 0);
    while i < chars.len() {
        if chars[i].is_whitespace() {
            i += 1;
            continue;
        }
        let q = chars[i];
        if q == '\'' || q == '"' {
            let mut j = i + 1;
            while j < chars.len()
                && !(chars[j] == q
                    && (j + 1 == chars.len() || chars[j + 1].is_whitespace()))
            {
                j += 1;
            }
            out.push(chars[i + 1..j.min(chars.len())].iter().collect());
            i = j + 1;
        } else {
            let mut j = i;
            while j < chars.len() && !chars[j].is_whitespace() {
                j += 1;
            }
            out.push(chars[i..j].iter().collect());
            i = j;
        }
    }
    out
}

/// _atom_site, first model
pub fn read_mmcif(path: &Path) -> Result<Structure> {
    let text = fs::read_to_string(path)?;
    let lines: Vec<&str> = text.lines().collect();
    let start = lines
        .iter()
        .position(|l| l.trim_start().starts_with("_atom_site."))
        .ok_or_else(|| anyhow!("no _atom_site table"))?;
    let mut names = vec![];
    let mut i = start;
    while i < lines.len() && lines[i].trim_start().starts_with("_atom_site.") {
        names.push(lines[i].trim()["_atom_site.".len()..].to_string());
        i += 1;
    }
    let col =
        |keys: &[&str]| keys.iter().find_map(|k| names.iter().position(|n| n == k));
    let c_name = col(&["auth_atom_id", "label_atom_id"])
        .ok_or_else(|| anyhow!("no atom names"))?;
    let c_comp = col(&["auth_comp_id", "label_comp_id"])
        .ok_or_else(|| anyhow!("no residue names"))?;
    let c_seq = col(&["auth_seq_id", "label_seq_id"])
        .ok_or_else(|| anyhow!("no residue numbers"))?;
    let c_el = col(&["type_symbol"]);
    let c_model = col(&["pdbx_PDB_model_num"]);
    let cx = col(&["Cartn_x"]).ok_or_else(|| anyhow!("no Cartn_x"))?;
    let cy = col(&["Cartn_y"]).ok_or_else(|| anyhow!("no Cartn_y"))?;
    let cz = col(&["Cartn_z"]).ok_or_else(|| anyhow!("no Cartn_z"))?;

    let (mut atoms, mut xyz, mut first_model) = (vec![], vec![], None::<String>);
    let mut pending: Vec<String> = vec![];
    for line in &lines[i..] {
        let t = line.trim();
        if t.is_empty()
            || t.starts_with('#')
            || t.starts_with('_')
            || t.starts_with("loop_")
            || t.starts_with("data_")
        {
            break;
        }
        pending.extend(cif_tokens(line));
        while pending.len() >= names.len() {
            let row: Vec<String> = pending.drain(..names.len()).collect();
            if let Some(m) = c_model {
                match &first_model {
                    None => first_model = Some(row[m].clone()),
                    Some(fm) if *fm != row[m] => return finish_mmcif(path, atoms, xyz),
                    _ => {}
                }
            }
            let el = c_el.map_or("", |c| row[c].as_str());
            atoms.push(Atom {
                name: row[c_name].clone(),
                resname: row[c_comp].clone(),
                resid: int(&row[c_seq]),
                element: if el == "?" || el == "." {
                    String::new()
                } else {
                    el.to_string()
                },
            });
            xyz.push([float(&row[cx])?, float(&row[cy])?, float(&row[cz])?]);
        }
    }
    if !pending.is_empty() {
        bail!("the _atom_site table ends part way through a row");
    }
    finish_mmcif(path, atoms, xyz)
}

fn finish_mmcif(path: &Path, atoms: Vec<Atom>, xyz: Vec<Xyz>) -> Result<Structure> {
    Ok(Structure {
        name: base_name(path),
        atoms,
        xyz: Some(xyz),
        resid_wrap: None,
        resname_width: None,
        name_width: None,
    })
}

/// Stored frame times of an XTC source; None for any other format (a DCD
/// carries only a header spacing, so it cannot have skipped time).
pub fn read_source_times(path: &Path) -> Result<Option<Vec<f64>>> {
    let ext = path
        .extension()
        .map(|e| e.to_string_lossy().to_lowercase())
        .unwrap_or_default();
    if ext != "xtc" {
        return Ok(None);
    }
    Ok(Some(read_xtc(path)?.times))
}

// --- box geometry ------------------------------------------------------------
fn norm(v: &Xyz) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn dot(a: &Xyz, b: &Xyz) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn det(m: &Mat3) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// zero, cell, bad or non-finite, for one 3x3 box in nm
pub fn box_kind(b: &Mat3) -> &'static str {
    if b.iter().flatten().any(|v| !v.is_finite()) {
        return "non-finite";
    }
    if b.iter().flatten().all(|v| v.abs() < ZERO) {
        return "zero";
    }
    let lens = b.map(|r| norm(&r));
    let (lo, hi) = lens
        .iter()
        .fold((f64::MAX, 0.0f64), |(lo, hi), &l| (lo.min(l), hi.max(l)));
    if lo < 0.1 || hi > 1e4 {
        return "bad";
    }
    if det(b).abs() < 0.1 * lens[0] * lens[1] * lens[2] {
        return "bad"; // nearly flat: not a cell
    }
    "cell"
}

/// Vector lengths (nm) and alpha, beta, gamma (degrees)
pub fn lengths_angles(b: &Mat3) -> ([f64; 3], [f64; 3]) {
    let l = b.map(|r| norm(&r));
    let ang = |u: &Xyz, v: &Xyz, lu: f64, lv: f64| {
        (dot(u, v) / (lu * lv)).clamp(-1.0, 1.0).acos().to_degrees()
    };
    (
        l,
        [
            ang(&b[1], &b[2], l[1], l[2]),
            ang(&b[0], &b[2], l[0], l[2]),
            ang(&b[0], &b[1], l[0], l[1]),
        ],
    )
}

/// 3x3 box (nm) from CRYST1 a b c (A) alpha beta gamma (degrees)
pub fn box_from_cryst1(c: &[f64; 6]) -> Mat3 {
    let (a, b, cc) = (c[0] / 10.0, c[1] / 10.0, c[2] / 10.0);
    let (al, be, ga) = (c[3].to_radians(), c[4].to_radians(), c[5].to_radians());
    let cx = cc * be.cos();
    let cy = cc * (al.cos() - be.cos() * ga.cos()) / ga.sin();
    [
        [a, 0.0, 0.0],
        [b * ga.cos(), b * ga.sin(), 0.0],
        [cx, cy, (cc * cc - cx * cx - cy * cy).max(0.0).sqrt()],
    ]
}

pub fn same_cell(b1: &Mat3, b2: &Mat3) -> bool {
    let ((l1, a1), (l2, a2)) = (lengths_angles(b1), lengths_angles(b2));
    (0..3).all(|i| {
        (l1[i] - l2[i]).abs() <= BOX_LEN_RTOL * l1[i].max(l2[i])
            && (a1[i] - a2[i]).abs() <= BOX_ANGLE_TOL_DEG
    })
}

fn fmt_box(b: &Mat3) -> String {
    let v: Vec<String> = b
        .iter()
        .flatten()
        .map(|x| format!("{}", fmt_g(*x)))
        .collect();
    format!("[{}]", v.join(", "))
}

/// A short number: 4 significant figures, "inf" and "-inf" as such
fn fmt_g(x: f64) -> String {
    if !x.is_finite() || x == 0.0 {
        return format!("{x}");
    }
    let mag = x.abs().log10().floor() as i32;
    if !(-4..6).contains(&mag) {
        format!("{x:.3e}")
    } else {
        let dp = (3 - mag).max(0) as usize;
        let s = format!("{x:.dp$}");
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    }
}

// --- check 1: box --------------------------------------------------------------
pub fn check_box(
    trajs: &[Frames],
    files: &HashMap<String, PathBuf>,
    box_present: Option<bool>,
) -> Result<Vec<Finding>> {
    let mut out = vec![];
    let mut summary = vec![];
    for fr in trajs {
        let kinds: Vec<&str> = fr.boxes.iter().map(box_kind).collect();
        let count = |k: &str| kinds.iter().filter(|&&x| x == k).count();
        let present: Vec<&str> = ["zero", "cell", "bad", "non-finite"]
            .into_iter()
            .filter(|k| count(k) > 0)
            .collect();
        summary.push(format!(
            "{}: {}",
            fr.name,
            present
                .iter()
                .map(|k| format!("{k} {}", count(k)))
                .collect::<Vec<_>>()
                .join(", ")
        ));
        for k in ["non-finite", "bad"] {
            if let Some(i) = kinds.iter().position(|&x| x == k) {
                out.push(finding(
                    "box",
                    Level::Fail,
                    &fr.name,
                    format!(
                        "{} of {} frames have a {k} box (first at frame {i}: {})",
                        count(k),
                        kinds.len(),
                        fmt_box(&fr.boxes[i])
                    ),
                ));
            }
        }
        let (zeros, cells) = (count("zero"), count("cell"));
        if zeros > 0 && cells > 0 {
            out.push(finding(
                "box",
                Level::Fail,
                &fr.name,
                format!("{zeros} frames have no box and {cells} have one"),
            ));
        }
        if let Some(bp) = box_present
            && count("bad") + count("non-finite") == 0
        {
            if bp && zeros > 0 && fr.name != "sampled.xtc" {
                out.push(finding(
                    "box",
                    Level::Fail,
                    &fr.name,
                    "the run has a box but these frames have none".into(),
                ));
            }
            if !bp && cells > 0 {
                out.push(finding(
                    "box",
                    Level::Fail,
                    &fr.name,
                    "the run has no box but these frames have one".into(),
                ));
            }
        }
    }

    let full = trajs.iter().find(|f| f.name == "full.xtc");
    if let (Some(fx), Some(pdb)) = (full, files.get("full.pdb"))
        && let Some(first) = fx.boxes.first()
    {
        let cryst1 = read_pdb_cryst1(pdb)?;
        if box_kind(first) == "cell" {
            match cryst1 {
                None => out.push(finding(
                    "box",
                    Level::Warn,
                    "full.pdb",
                    "no CRYST1 although full.xtc has a box".into(),
                )),
                Some(c) if !same_cell(&box_from_cryst1(&c), first) => {
                    out.push(finding(
                        "box",
                        Level::Fail,
                        "full.pdb",
                        format!(
                            "CRYST1 {c:?} differs from full.xtc frame 0 {}",
                            fmt_box(first)
                        ),
                    ))
                }
                _ => {}
            }
        } else if let Some(c) = cryst1 {
            // cpptraj's "no box" is a 1 A cube or zero lengths
            let no_box = (c[0] == 1.0 && c[1] == 1.0 && c[2] == 1.0)
                || c[..3].iter().all(|v| *v == 0.0);
            if !no_box && box_kind(&box_from_cryst1(&c)) != "zero" {
                out.push(finding(
                    "box",
                    Level::Fail,
                    "full.pdb",
                    format!("CRYST1 {c:?} although full.xtc has no box"),
                ));
            }
        }
    }
    if out.is_empty() {
        let msg = if summary.is_empty() {
            "no trajectory to check".into()
        } else {
            summary.join("; ")
        };
        out.push(finding("box", Level::Info, "", msg));
    }
    Ok(out)
}

// --- check 2: time ---------------------------------------------------------------
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.total_cmp(b));
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

pub fn check_time(
    trajs: &[Frames],
    source_times: Option<&[f64]>,
    source_name: &str,
) -> Vec<Finding> {
    let mut out = vec![];
    for fr in trajs {
        let t = &fr.times;
        let bad = t.iter().filter(|x| !x.is_finite()).count();
        if bad > 0 {
            out.push(finding(
                "time",
                Level::Fail,
                &fr.name,
                format!("{bad} frame times are not finite"),
            ));
            continue;
        }
        if t.len() > 1 && t.iter().all(|x| *x == t[0]) {
            out.push(finding(
                "time",
                Level::Warn,
                &fr.name,
                format!(
                    "no time axis: all {} frames are at {} ps",
                    t.len(),
                    fmt_g(t[0])
                ),
            ));
            continue;
        }
        let d: Vec<f64> = t.windows(2).map(|w| w[1] - w[0]).collect();
        let back: Vec<usize> = (0..d.len()).filter(|&i| d[i] < 0.0).collect();
        let same: Vec<usize> = (0..d.len()).filter(|&i| d[i] == 0.0).collect();
        if let Some(&i) = back.first() {
            out.push(finding(
                "time",
                Level::Fail,
                &fr.name,
                format!(
                    "time goes backwards {} times (first at frame {}: {} -> {} ps)",
                    back.len(),
                    i + 1,
                    fmt_g(t[i]),
                    fmt_g(t[i + 1])
                ),
            ));
        }
        if let Some(&i) = same.first() {
            out.push(finding("time", Level::Warn, &fr.name, format!(
                "{} frames repeat the previous frame's time (first at frame {}, {} ps)", same.len(), i + 1, fmt_g(t[i]))));
        }
        let pos: Vec<f64> = d.iter().copied().filter(|x| *x > 0.0).collect();
        if !pos.is_empty() {
            let step = median(pos.clone());
            let gaps = pos
                .iter()
                .filter(|x| (*x - step).abs() > 1e-3 * step.max(1e-9))
                .count();
            if gaps > 0 {
                let largest = pos.iter().copied().fold(0.0, f64::max);
                out.push(finding("time", Level::Info, &fr.name, format!(
                    "uneven spacing: {gaps} of {} steps differ from the median {} ps (largest {} ps)", pos.len(), fmt_g(step), fmt_g(largest))));
            }
        }
    }

    let full = trajs.iter().find(|f| f.name == "full.xtc");
    let mini = trajs.iter().find(|f| f.name == "minimal.xtc");
    if let (Some(f), Some(m)) = (full, mini) {
        if f.times.len() != m.times.len() {
            out.push(finding(
                "time",
                Level::Fail,
                "minimal.xtc",
                format!("{} frames; full.xtc has {}", m.times.len(), f.times.len()),
            ));
        } else if f
            .times
            .iter()
            .zip(&m.times)
            .any(|(a, b)| (a - b).abs() > 1e-3)
        {
            out.push(finding(
                "time",
                Level::Fail,
                "minimal.xtc",
                "frame times differ from full.xtc's".into(),
            ));
        }
    }

    if let (Some(f), Some(src)) = (full, source_times) {
        if src.len() != f.times.len() {
            out.push(finding(
                "time",
                Level::Warn,
                "full.xtc",
                format!(
                    "{} frames; the source {source_name} has {}",
                    f.times.len(),
                    src.len()
                ),
            ));
        } else if !src.is_empty() {
            let s: Vec<f64> = src.iter().map(|x| x - src[0]).collect();
            let g: Vec<f64> = f.times.iter().map(|x| x - f.times[0]).collect();
            let spacing = if s.len() > 1 {
                median(s.windows(2).map(|w| w[1] - w[0]).collect())
            } else {
                1.0
            };
            let tol = 1e-3 * spacing.max(1e-3);
            let bad: Vec<usize> = (0..s.len())
                .filter(|&i| (s[i] - g[i]).abs() > tol)
                .collect();
            if let Some(&i) = bad.first() {
                out.push(finding("time", Level::Fail, "full.xtc", format!(
                    "{} frame times differ from the source's (first at frame {i}: source {} ps from its start, full.xtc {} ps)",
                    bad.len(), fmt_g(s[i]), fmt_g(g[i]))));
            }
        }
    }
    if out.is_empty() {
        out.push(finding(
            "time",
            Level::Info,
            "",
            "frame times in order".into(),
        ));
    }
    out
}

// --- check 3: atoms ----------------------------------------------------------------
/// Equal, or equal as far as the narrower format can hold
fn same_name(a: &str, b: &str, width: usize) -> bool {
    if a == b {
        return true;
    }
    if a.chars().count() > width || b.chars().count() > width {
        return a.chars().take(width).eq(b.chars().take(width));
    }
    false
}

/// 1-based index of each residue's first atom: a new residue starts where
/// the residue number or name changes
pub fn residue_starts(atoms: &[Atom]) -> Vec<usize> {
    let mut starts = vec![];
    let mut prev: Option<(i64, &str)> = None;
    for (i, a) in atoms.iter().enumerate() {
        let key = (a.resid, a.resname.as_str());
        if prev != Some(key) {
            starts.push(i + 1);
            prev = Some(key);
        }
    }
    starts
}

fn is_element(s: &str) -> bool {
    ELEMENTS
        .split_whitespace()
        .any(|e| e.eq_ignore_ascii_case(s))
}

pub fn check_atom_set(
    label: &str,
    structs: &[Structure],
    trajs: &[&Frames],
) -> Vec<Finding> {
    let mut out = vec![];
    let mut counts: Vec<(String, usize)> = structs
        .iter()
        .map(|s| (s.name.clone(), s.atoms.len()))
        .collect();
    counts.extend(trajs.iter().map(|f| (f.name.clone(), f.natoms)));
    if counts.iter().map(|c| c.1).collect::<HashSet<_>>().len() > 1 {
        let list: Vec<String> =
            counts.iter().map(|(n, c)| format!("{n} {c}")).collect();
        out.push(finding(
            "atoms",
            Level::Fail,
            label,
            format!("atom counts differ: {}", list.join(", ")),
        ));
        return out;
    }

    // Narrowest format in the whole set: the .mmcif takes its names from the
    // .pdb, so a long .psf name reaches it already cut to 4.
    let nw = structs
        .iter()
        .filter_map(|s| s.name_width)
        .chain([8])
        .min()
        .unwrap_or(8);
    let rw = structs
        .iter()
        .filter_map(|s| s.resname_width)
        .chain([8])
        .min()
        .unwrap_or(8);
    let wrap = structs.iter().filter_map(|s| s.resid_wrap).min();

    let reference = structs.first();
    for s in structs {
        let mut bad_el: Vec<&str> = s
            .atoms
            .iter()
            .map(|a| a.element.as_str())
            .filter(|e| !e.is_empty() && !is_element(e))
            .collect();
        bad_el.sort();
        bad_el.dedup();
        if !bad_el.is_empty() {
            out.push(finding(
                "atoms",
                Level::Fail,
                &s.name,
                format!("not element symbols: {}", bad_el.join(", ")),
            ));
        }
        let Some(r) = reference else { continue };
        if std::ptr::eq(r, s) {
            continue;
        }
        let num = |x: i64| wrap.map_or(x, |w| x.rem_euclid(w));
        let mut renumbered = None;
        let mut differs = None;
        for (i, (a, b)) in r.atoms.iter().zip(&s.atoms).enumerate() {
            let what = if !same_name(&a.name, &b.name, nw) {
                Some(format!("atom name {:?} vs {:?}", a.name, b.name))
            } else if !same_name(&a.resname, &b.resname, rw) {
                Some(format!("residue name {:?} vs {:?}", a.resname, b.resname))
            } else if !a.element.is_empty()
                && !b.element.is_empty()
                && !a.element.eq_ignore_ascii_case(&b.element)
            {
                Some(format!("element {:?} vs {:?}", a.element, b.element))
            } else {
                if num(a.resid) != num(b.resid) && renumbered.is_none() {
                    renumbered = Some((i, a.resid, b.resid));
                }
                None
            };
            if let Some(w) = what {
                differs = Some(format!("atom {} differs from {}: {w}", i + 1, r.name));
                break;
            }
        }
        if let Some(d) = differs {
            out.push(finding("atoms", Level::Fail, &s.name, d));
            continue;
        }
        let (rb, sb) = (residue_starts(&r.atoms), residue_starts(&s.atoms));
        if rb != sb {
            let i = (0..rb.len().max(sb.len()))
                .find(|&k| rb.get(k) != sb.get(k))
                .unwrap_or(0);
            out.push(finding("atoms", Level::Fail, &s.name, format!(
                "residues split differently from {} (residue {}: starts at atom {:?} vs {:?})", r.name, i + 1, rb.get(i), sb.get(i))));
        } else if let Some((i, x, y)) = renumbered {
            out.push(finding("atoms", Level::Info, &s.name, format!(
                "residues numbered differently from {} (from atom {}: residue {x} vs {y})", r.name, i + 1)));
        }
    }

    if let Some(first) = trajs
        .iter()
        .find_map(|f| f.first_xyz.as_ref().map(|x| (f, x)))
    {
        let (tr, fx) = first;
        for s in structs {
            let Some(xyz) = &s.xyz else { continue };
            if xyz.len() != fx.len() {
                continue;
            }
            if let Some(f) = coord_finding(&compare_coords(xyz, fx), &s.name, &tr.name)
            {
                out.push(f);
            }
        }
    }
    out
}

/// How a structure's coordinates differ from a trajectory's first frame
#[derive(Debug, Clone, PartialEq)]
pub struct CoordDiff {
    /// Mean of (structure - frame) per axis: a shift of the whole structure
    pub shift: Xyz,
    /// Largest per-axis difference before the shift is taken out
    pub raw_max: f64,
    /// Largest per-axis difference after the shift is taken out, its atom
    /// (0-based), and how many atoms are beyond COORD_TOL_A after it
    pub max: f64,
    pub worst: usize,
    pub beyond: usize,
    /// A coordinate or the shift is NaN or infinite
    pub non_finite: bool,
}

/// Compare per atom after taking out the mean difference. gmx trjconv's
/// `-fit rot+trans` (minimal.xtc) can leave frame 0 shifted as a whole by a
/// few hundredths of an angstrom from minimal.pdb on large systems (DDD 4gm3:
/// 0.028 A in z over 37,690 atoms, 0.0055 A left after the shift; 3tpu
/// 0.018 A). A shift moves every atom the same way; damage does not, so it
/// stays in what is left. The two lists must be the same length.
pub fn compare_coords(xyz: &[Xyz], frame: &[Xyz]) -> CoordDiff {
    let n = xyz.len().min(frame.len());
    let mut shift = [0.0; 3];
    let mut non_finite = false;
    for (a, b) in xyz.iter().zip(frame).take(n) {
        for k in 0..3 {
            let d = a[k] - b[k];
            if !d.is_finite() {
                non_finite = true;
            }
            shift[k] += d;
        }
    }
    if n > 0 {
        for s in shift.iter_mut() {
            *s /= n as f64;
        }
    }
    let (mut raw_max, mut max, mut worst, mut beyond) = (0.0f64, 0.0f64, 0, 0);
    for (i, (a, b)) in xyz.iter().zip(frame).take(n).enumerate() {
        let mut dev = 0.0f64;
        for k in 0..3 {
            let d = a[k] - b[k];
            raw_max = raw_max.max(d.abs());
            dev = dev.max((d - shift[k]).abs());
        }
        if dev > max {
            (max, worst) = (dev, i);
        }
        if dev > COORD_TOL_A {
            beyond += 1;
        }
    }
    non_finite |= shift.iter().any(|s| !s.is_finite());
    CoordDiff {
        shift,
        raw_max,
        max,
        worst,
        beyond,
        non_finite,
    }
}

/// FAIL when the coordinates are not finite, when the whole-structure shift
/// is over SHIFT_TOL_A on any axis, or when any atom is still more than
/// COORD_TOL_A off after the shift; INFO when a shift alone put the raw
/// difference over COORD_TOL_A; else nothing.
pub fn coord_finding(d: &CoordDiff, file: &str, traj: &str) -> Option<Finding> {
    let shift_txt = format!(
        "({:.3}, {:.3}, {:.3}) A",
        d.shift[0], d.shift[1], d.shift[2]
    );
    let big_shift = d.shift.iter().map(|s| s.abs()).fold(0.0, f64::max);
    if d.non_finite {
        Some(finding(
            "atoms",
            Level::Fail,
            file,
            format!("coordinates vs {traj} frame 0 are not finite (NaN or infinite)"),
        ))
    } else if big_shift > SHIFT_TOL_A {
        Some(finding(
            "atoms",
            Level::Fail,
            file,
            format!(
                "shifted as a whole from {traj} frame 0 by {shift_txt}, over {SHIFT_TOL_A} A"
            ),
        ))
    } else if d.max > COORD_TOL_A {
        Some(finding(
            "atoms",
            Level::Fail,
            file,
            format!(
                "coordinates differ from {traj} frame 0 by up to {:.3} A (atom {}) after a whole-structure shift of {shift_txt}; {} atoms beyond {COORD_TOL_A} A",
                d.max,
                d.worst + 1,
                d.beyond
            ),
        ))
    } else if d.raw_max > COORD_TOL_A {
        Some(finding(
            "atoms",
            Level::Info,
            file,
            format!(
                "shifted as a whole from {traj} frame 0 by {shift_txt} (raw difference up to {:.3} A); every atom within {COORD_TOL_A} A after the shift",
                d.raw_max
            ),
        ))
    } else {
        None
    }
}

pub fn check_atoms(files: &HashMap<String, PathBuf>, trajs: &[Frames]) -> Vec<Finding> {
    let mut out = vec![];
    for label in ["full", "minimal"] {
        let mut structs = vec![];
        // .psf first: it is the topology the others are checked against.
        let readers: [(&str, fn(&Path) -> Result<Structure>); 3] =
            [("psf", read_psf), ("pdb", read_pdb), ("mmcif", read_mmcif)];
        for (ext, reader) in readers {
            let name = format!("{label}.{ext}");
            if let Some(p) = files.get(&name) {
                match reader(p) {
                    Ok(s) => structs.push(s),
                    Err(e) => out.push(finding(
                        "atoms",
                        Level::Fail,
                        &name,
                        format!("cannot be read: {e}"),
                    )),
                }
            }
        }
        let mut names = vec![format!("{label}.xtc")];
        if label == "minimal" {
            names.push("sampled.xtc".into());
        }
        let tr: Vec<&Frames> = names
            .iter()
            .filter_map(|n| trajs.iter().find(|f| &f.name == n))
            .collect();
        if structs.len() + tr.len() >= 2 {
            out.extend(check_atom_set(label, &structs, &tr));
        }
    }
    if out.is_empty() {
        out.push(finding("atoms", Level::Info, "", "files agree".into()));
    }
    out
}

// --- check 4: solute ---------------------------------------------------------------
/// Water names `minimal.*` drops, compared without case (simulation-processing
/// `cpptraj_gmx_traj_manipulation.py` KNOWN_WATER; the GROMACS path also
/// drops what `residuetypes.dat` calls Water, which adds OHH and T3H; and
/// [`crate::sequence::WATER`] names the rest). With [`MINIMAL_IONS`] and
/// [`MINIMAL_LIPIDS`] this is everything minimal drops on purpose; every
/// other residue -- a ligand, a cofactor, a bound Zn2+ or Ca2+ -- belongs in
/// minimal.
const MINIMAL_WATER: &[&str] = &[
    "WAT", "HOH", "TIP3", "TIP3P", "TIP4", "TIP4P", "TIP5", "OPC", "SPC", "SOL", "OHH",
    "T3H",
];

/// The ions simulation-processing strips from minimal, spelled exactly as
/// its KNOWN_IONS spells them. Its cpptraj masks and `gmx make_ndx` `r`
/// selections match residue names with their case, so `Mg2+` is stripped
/// and `MG2+` is kept, like any ion the list does not name (a bound Zn2+ or
/// Ca2+).
const MINIMAL_IONS: &[&str] = &[
    "NA", "CL", "K", "SOD", "CLA", "NA+", "CL-", "K+", "Mg2+", "MG", "Na+", "Cl-",
];

/// The lipids simulation-processing strips from minimal (KNOWN_LIPIDS),
/// matched with case like [`MINIMAL_IONS`]
const MINIMAL_LIPIDS: &[&str] = &[
    "DPPC", "POPC", "POPE", "DOPC", "DLPC", "DMPC", "DSPC", "CHOL",
];

fn water_name(r: &str) -> bool {
    MINIMAL_WATER
        .iter()
        .chain(crate::sequence::WATER)
        .any(|d| d.eq_ignore_ascii_case(r))
}

/// True for a residue name minimal MAY drop, compared without case. The
/// lenient reading, for [`check_solute`]: minimal losing one of these is
/// never a fault.
pub fn dropped_from_minimal(resname: &str) -> bool {
    let r = resname.trim();
    water_name(r)
        || MINIMAL_IONS
            .iter()
            .chain(MINIMAL_LIPIDS)
            .any(|d| d.eq_ignore_ascii_case(r))
}

/// True for a residue name minimal MUST NOT keep, for [`check_solvent`]:
/// water under any case (water left in minimal is always a fault), and the
/// ions and lipids simulation-processing strips, with their exact case. An
/// ion or lipid it keeps (`MG2+`, a lower-case `popc`) is not a failure.
pub fn stripped_from_minimal(resname: &str) -> bool {
    let r = resname.trim();
    water_name(r) || MINIMAL_IONS.iter().chain(MINIMAL_LIPIDS).any(|d| *d == r)
}

/// {residue name: residues of that name}, residues split as
/// [`residue_starts`] splits them
pub fn residue_counts(atoms: &[Atom]) -> std::collections::BTreeMap<String, usize> {
    let mut counts = std::collections::BTreeMap::new();
    for start in residue_starts(atoms) {
        *counts.entry(atoms[start - 1].resname.clone()).or_insert(0) += 1;
    }
    counts
}

/// Every residue of `full` that minimal is not meant to drop is in
/// `minimal` as often. Found 2026-11-13: from 2025-10-14 to 2026-04-29 the
/// GROMACS path stripped residue MOL from minimal, so 16,149 MISATO sims
/// (MDR00015163: full 5,146 atoms with MOL, minimal 5,136) were released
/// with no ligand in minimal.pdb/.xtc and sampled.xtc, and nothing noticed:
/// the atom check compares the files within each set, not full with
/// minimal. Extra residues in minimal are not this check's business.
pub fn check_solute(full: &Structure, minimal: &Structure) -> Vec<Finding> {
    let have = residue_counts(&minimal.atoms);
    let mut missing = vec![];
    let mut kept = 0;
    for (name, n) in residue_counts(&full.atoms) {
        if dropped_from_minimal(&name) {
            continue;
        }
        let m = have.get(&name).copied().unwrap_or(0);
        if m < n {
            missing.push(format!("{name} ({m} of {n})"));
        } else {
            kept += 1;
        }
    }
    if missing.is_empty() {
        vec![finding(
            "solute",
            Level::Info,
            &minimal.name,
            format!(
                "keeps every residue name of {} it should ({kept})",
                full.name
            ),
        )]
    } else {
        vec![finding(
            "solute",
            Level::Fail,
            &minimal.name,
            format!(
                "lacks residues {} has that are not water, a stripped ion or a \
                lipid (a ligand or other solute was dropped): {}",
                full.name,
                missing.join(", ")
            ),
        )]
    }
}

/// The first full/minimal pair found, .pdb, then .mmcif, then .psf; None
/// when there is no pair or one cannot be read (the atom check reports
/// that)
fn read_pair(files: &HashMap<String, PathBuf>) -> Option<(Structure, Structure)> {
    let readers: [(&str, fn(&Path) -> Result<Structure>); 3] =
        [("pdb", read_pdb), ("mmcif", read_mmcif), ("psf", read_psf)];
    for (ext, reader) in readers {
        let (Some(f), Some(m)) = (
            files.get(&format!("full.{ext}")),
            files.get(&format!("minimal.{ext}")),
        ) else {
            continue;
        };
        return match (reader(f), reader(m)) {
            (Ok(full), Ok(minimal)) => Some((full, minimal)),
            _ => None,
        };
    }
    None
}

/// [`check_solute`] on the pair [`read_pair`] finds; nothing without one
pub fn check_solute_files(files: &HashMap<String, PathBuf>) -> Vec<Finding> {
    read_pair(files).map_or(vec![], |(full, minimal)| check_solute(&full, &minimal))
}

// --- check 5: solvent -------------------------------------------------------------
/// A minimal holding more than this share of full's atoms is reported (a
/// warning), when full holds something to strip. In an explicit-solvent run
/// the water alone is most of the atoms: MDR00004692's minimal kept 190,491
/// of 221,089 (86%) with its water left in. A run with nothing to strip
/// (implicit solvent, vacuum, a deposit stripped before upload) keeps all
/// of them and is not reported.
pub const MINIMAL_SHARE_WARN: f64 = 0.5;

/// Each residue's atoms, residues split as [`residue_starts`] splits them
fn residues(atoms: &[Atom]) -> Vec<&[Atom]> {
    let starts = residue_starts(atoms);
    let ends = starts.iter().skip(1).map(|s| s - 1).chain([atoms.len()]);
    starts
        .iter()
        .zip(ends)
        .map(|(s, e)| &atoms[s - 1..e])
        .collect()
}

/// Three atoms, one O and two H (or D) by element: water, whatever its
/// residue is called. False when the file gives no elements (.psf).
fn water_shaped(residue: &[Atom]) -> bool {
    if residue.len() != 3 {
        return false;
    }
    let (mut o, mut h) = (0, 0);
    for a in residue {
        match a.element.trim().to_ascii_uppercase().as_str() {
            "O" => o += 1,
            "H" | "D" => h += 1,
            _ => {}
        }
    }
    o == 1 && h == 2
}

/// "NAME (n), NAME (n)"
fn name_counts(counts: &std::collections::BTreeMap<String, usize>) -> String {
    counts
        .iter()
        .map(|(name, n)| format!("{name} ({n})"))
        .collect::<Vec<_>>()
        .join(", ")
}

/// Minimal holds none of what it is meant to strip: [`check_solute`]
/// turned around. Found 2026-11-17: Zenodo 4501408's 20 staging deposits
/// kept all their water in minimal (MDR00004692: 190,491 of 221,089
/// atoms), because Desmond names TIP3P `T3P` and simulation-processing's
/// KNOWN_WATER did not have it (simulation-processing#59, fixed in #60).
/// Nothing caught it until the viewer showed the protein buried in solvent.
///
/// - FAIL: a residue [`stripped_from_minimal`] names: water under any
///   case, or an ion or lipid simulation-processing strips, with its exact
///   case (it keeps `MG2+` and strips `Mg2+`). Those lists are kept apart
///   from simulation-processing's; the ignored test
///   `strip_lists_match_simulation_processing` compares them.
/// - FAIL: a residue of one O and two H, water under a name neither list
///   has (needs elements, so not from a .psf pair).
/// - WARN, when neither failed: full holds something to strip (a residue
///   [`stripped_from_minimal`] names, or a water-shaped one), and minimal
///   still keeps more than [`MINIMAL_SHARE_WARN`] of full's atoms, which
///   is how solvent or lipids under a name no list has would show. It only
///   warns because the share is a guess. A full with nothing to strip
///   (implicit solvent, vacuum, a deposit stripped before upload; DDD and
///   PLAS-20K all are) is not reported: minimal is rightly all of it. The
///   cost: a full whose only solvent is under names no list has, and not
///   water-shaped (an unlisted lipid or organic solvent), is not reported
///   either.
///
/// minimal_lipid.* keeps lipids on purpose and is not read here.
pub fn check_solvent(full: &Structure, minimal: &Structure) -> Vec<Finding> {
    let (mut listed, mut shaped) = (
        std::collections::BTreeMap::new(),
        std::collections::BTreeMap::new(),
    );
    for res in residues(&minimal.atoms) {
        let name = res[0].resname.clone();
        if stripped_from_minimal(&name) {
            *listed.entry(name).or_insert(0) += 1;
        } else if water_shaped(res) {
            *shaped.entry(name).or_insert(0) += 1;
        }
    }
    let mut out = vec![];
    if !listed.is_empty() {
        out.push(finding(
            "solvent",
            Level::Fail,
            &minimal.name,
            format!(
                "keeps residues minimal is meant to strip (water, a stripped \
                ion or a lipid): {}",
                name_counts(&listed)
            ),
        ));
    }
    if !shaped.is_empty() {
        out.push(finding(
            "solvent",
            Level::Fail,
            &minimal.name,
            format!(
                "keeps residues of one O and two H, water under a name the \
                strip lists do not have: {}",
                name_counts(&shaped)
            ),
        ));
    }
    let (n_min, n_full) = (minimal.atoms.len(), full.atoms.len());
    // One pass over full, already in memory: is there anything to strip?
    let full_has_solvent = residues(&full.atoms)
        .iter()
        .any(|res| stripped_from_minimal(&res[0].resname) || water_shaped(res));
    let share = if n_full == 0 {
        0.0
    } else {
        n_min as f64 / n_full as f64
    };
    if out.is_empty() && full_has_solvent && share > MINIMAL_SHARE_WARN {
        out.push(finding(
            "solvent",
            Level::Warn,
            &minimal.name,
            format!(
                "keeps {n_min} of the {n_full} atoms of {} ({:.0}%) though \
                {} holds water, ions or lipids to strip: solvent or lipids \
                under names the strip lists do not have?",
                full.name,
                100.0 * share,
                full.name
            ),
        ));
    }
    if out.is_empty() && !full_has_solvent && n_full > 0 {
        out.push(finding(
            "solvent",
            Level::Info,
            &minimal.name,
            format!(
                "nothing to strip: {} holds no water, stripped ion or lipid \
                ({n_min} of its {n_full} atoms kept)",
                full.name
            ),
        ));
    }
    if out.is_empty() {
        out.push(finding(
            "solvent",
            Level::Info,
            &minimal.name,
            format!(
                "keeps no water, stripped ion or lipid ({n_min} of the \
                {n_full} atoms of {})",
                full.name
            ),
        ));
    }
    out
}

/// [`check_solvent`] on the pair [`read_pair`] finds; nothing without one
pub fn check_solvent_files(files: &HashMap<String, PathBuf>) -> Vec<Finding> {
    read_pair(files).map_or(vec![], |(full, minimal)| check_solvent(&full, &minimal))
}

// --------------------------------------------------
/// {file name: path} for the names the checks know, in `dir` only
pub fn find_files(dir: &Path) -> HashMap<String, PathBuf> {
    let mut names: Vec<String> = ["full", "minimal"]
        .iter()
        .flat_map(|s| ["xtc", "pdb", "psf", "mmcif"].map(|e| format!("{s}.{e}")))
        .collect();
    names.push("sampled.xtc".into());
    names
        .into_iter()
        .map(|n| (dir.join(&n), n))
        .filter(|(p, _)| p.is_file())
        .map(|(p, n)| (n, p))
        .collect()
}

/// Every check over the files found in `dir` (one replicate's folder).
/// A missing folder is an error; a folder holding none of the files is a
/// failure, not a pass with nothing to compare.
pub fn run_checks(
    dir: &Path,
    box_present: Option<bool>,
    source_trajectory: Option<&Path>,
) -> Result<Vec<Finding>> {
    if !dir.is_dir() {
        bail!("{}: not a folder", dir.display());
    }
    let files = find_files(dir);
    if files.is_empty() {
        return Ok(vec![finding(
            "files",
            Level::Fail,
            "",
            format!(
                "{}: none of full/minimal .xtc/.pdb/.psf/.mmcif or sampled.xtc",
                dir.display()
            ),
        )]);
    }
    let (mut trajs, mut out) = (vec![], vec![]);
    for n in ["full.xtc", "minimal.xtc", "sampled.xtc"] {
        if let Some(p) = files.get(n) {
            match read_xtc(p) {
                Ok(f) => trajs.push(f),
                Err(e) => out.push(finding(
                    "read",
                    Level::Fail,
                    n,
                    format!("cannot be read: {e}"),
                )),
            }
        }
    }
    out.extend(check_box(&trajs, &files, box_present)?);
    let mut source_name = String::new();
    let mut source = None;
    if let Some(src) = source_trajectory {
        source_name = base_name(src);
        match read_source_times(src) {
            Ok(t) => source = t,
            Err(e) => out.push(finding(
                "time",
                Level::Warn,
                &source_name,
                format!("source times not read: {e}"),
            )),
        }
    }
    out.extend(check_time(&trajs, source.as_deref(), &source_name));
    out.extend(check_atoms(&files, &trajs));
    if let Some((full, minimal)) = read_pair(&files) {
        out.extend(check_solute(&full, &minimal));
        out.extend(check_solvent(&full, &minimal));
    }
    Ok(out)
}

// --------------------------------------------------
/// Every rule both ways, with files built here: XTCs written through molly
/// (3 atoms, uncompressed, and 12, compressed), PDB/PSF/mmCIF as text in the
/// shapes our pipeline writes. The cases that shaped the rules on real
/// outputs (2026-11-09) are here too: cpptraj's 4-letter residue names from
/// column 17 (TIP3, MDR00001511), .psf numbering restarting per segment
/// (info), a box rotated by the RMS fit, released sampled.xtc with every
/// frame at 0 ps, and MDR00105222's box.
#[cfg(test)]
mod tests {
    use super::*;

    type A = (&'static str, &'static str, i64, &'static str);
    const ATOMS: [A; 6] = [
        ("N", "LYS", 15, "N"),
        ("CA", "LYS", 15, "C"),
        ("C", "LYS", 15, "C"),
        ("N", "GLY", 16, "N"),
        ("CA", "GLY", 16, "C"),
        ("OH2", "TIP3", 17, "O"),
    ];
    const XYZ: [Xyz; 6] = [
        [1.0, 2.0, 3.0],
        [2.4, 2.1, 3.0],
        [3.0, 3.4, 3.1],
        [4.2, 3.6, 3.2],
        [5.0, 4.8, 3.4],
        [9.0, 9.0, 9.0],
    ];
    const CUBE: Mat3 = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]];
    const ZERO_BOX: Mat3 = [[0.0; 3]; 3];
    const INF_BOX: Mat3 = [
        [f64::INFINITY, f64::INFINITY, 0.0],
        [2.06, f64::NEG_INFINITY, f64::NEG_INFINITY],
        [0.0; 3],
    ];

    fn write_xtc(path: &Path, xyz: &[Xyz], boxes: &[Mat3], times: &[f64]) -> PathBuf {
        let mut w = molly::XTCWriter::create(path).unwrap();
        for (i, (b, t)) in boxes.iter().zip(times).enumerate() {
            w.write_frame(&molly::Frame {
                step: i as u32,
                time: *t as f32,
                boxvec: b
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
        path.to_path_buf()
    }

    fn xtc(path: &Path, n: usize, b: Mat3) -> PathBuf {
        let times: Vec<f64> = (0..3).map(|i| 10.0 * i as f64).collect();
        write_xtc(path, &XYZ[..n], &[b; 3], &times)
    }

    fn pdb_line(i: usize, a: &A, x: &Xyz) -> String {
        // cpptraj: a 4-letter atom name from column 13, else 14; a 4-letter
        // residue name from column 17.
        let name = if a.0.len() == 4 {
            a.0.to_string()
        } else {
            format!(" {:<3}", a.0)
        };
        let res = if a.1.len() == 4 {
            format!("{:>4}", a.1)
        } else {
            format!(" {:<3}", a.1)
        };
        format!(
            "ATOM  {i:5} {name}{res} A{:4}    {:8.3}{:8.3}{:8.3}  1.00  0.00          {:>2}\n",
            a.2, x[0], x[1], x[2], a.3
        )
    }

    fn write_pdb(
        path: &Path,
        atoms: &[A],
        xyz: &[Xyz],
        cryst1: Option<[f64; 6]>,
        models: usize,
    ) -> PathBuf {
        let mut s = String::new();
        if let Some(c) = cryst1 {
            s += &format!(
                "CRYST1{:9.3}{:9.3}{:9.3}{:7.2}{:7.2}{:7.2} P 1           1\n",
                c[0], c[1], c[2], c[3], c[4], c[5]
            );
        }
        for m in 0..models {
            if models > 1 {
                s += &format!("MODEL     {:4}\n", m + 1);
            }
            for (i, (a, x)) in atoms.iter().zip(xyz).enumerate() {
                s += &pdb_line(i + 1, a, &x.map(|v| v + m as f64));
            }
            if models > 1 {
                s += "ENDMDL\n";
            }
        }
        fs::write(path, s + "END\n").unwrap();
        path.to_path_buf()
    }

    fn write_psf(path: &Path, atoms: &[A]) -> PathBuf {
        let mut s = format!(
            "PSF EXT\n\n       1 !NTITLE\n REMARKS test\n\n{:10} !NATOM\n",
            atoms.len()
        );
        for (i, a) in atoms.iter().enumerate() {
            s += &format!(
                "{:10} PROA     {:<8} {:<8} {:<8} {:<6}  0.000000  12.0110  0\n",
                i + 1,
                a.2,
                a.1,
                a.0,
                a.0
            );
        }
        fs::write(path, s + "\n         0 !NBOND: bonds\n").unwrap();
        path.to_path_buf()
    }

    fn write_mmcif(path: &Path, atoms: &[A], xyz: &[Xyz]) -> PathBuf {
        let mut s = String::from(
            "data_test\n#\n_struct.title 'a title with spaces'\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n\
             _atom_site.type_symbol\n_atom_site.auth_atom_id\n_atom_site.auth_comp_id\n\
             _atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.Cartn_x\n\
             _atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.pdbx_PDB_model_num\n",
        );
        for (i, (a, x)) in atoms.iter().zip(xyz).enumerate() {
            let name = if a.0.contains('\'') {
                format!("\"{}\"", a.0)
            } else {
                a.0.to_string()
            };
            s += &format!(
                "ATOM {} {} {name} {} A {} {:.3} {:.3} {:.3} 1\n",
                i + 1,
                a.3,
                a.1,
                a.2,
                x[0],
                x[1],
                x[2]
            );
        }
        fs::write(path, s + "#\n").unwrap();
        path.to_path_buf()
    }

    fn full_set(d: &Path, b: Mat3, cryst1: Option<[f64; 6]>) -> PathBuf {
        fs::create_dir_all(d).unwrap();
        write_psf(&d.join("full.psf"), &ATOMS);
        write_pdb(&d.join("full.pdb"), &ATOMS, &XYZ, cryst1, 1);
        write_mmcif(&d.join("full.mmcif"), &ATOMS, &XYZ);
        xtc(&d.join("full.xtc"), 6, b);
        write_psf(&d.join("minimal.psf"), &ATOMS[..5]);
        write_pdb(&d.join("minimal.pdb"), &ATOMS[..5], &XYZ[..5], None, 1);
        xtc(&d.join("minimal.xtc"), 5, b);
        d.to_path_buf()
    }

    const C50: Option<[f64; 6]> = Some([50.0, 50.0, 50.0, 90.0, 90.0, 90.0]);

    fn run(d: &Path, bp: Option<bool>) -> Vec<Finding> {
        run_checks(d, bp, None).unwrap()
    }

    fn levels(f: &[Finding], check: Option<&str>) -> Vec<(Level, String)> {
        f.iter()
            .filter(|x| x.level != Level::Info && check.is_none_or(|c| x.check == c))
            .map(|x| (x.level, x.file.clone()))
            .collect()
    }

    fn fail(file: &str) -> (Level, String) {
        (Level::Fail, file.into())
    }

    /// What a whole run over [`full_set`] reports besides infos: full is
    /// five protein atoms and one water, so minimal keeps 5 of its 6 atoms,
    /// and the solvent check warns as it should for a solvated system
    fn toy_set_warns() -> Vec<(Level, String)> {
        vec![(Level::Warn, "minimal.pdb".into())]
    }

    // --- without the pdbs (mdrepo-rs#141 part 3) ---------------------------
    #[test]
    fn a_folder_without_pdbs_is_checked_from_the_rest() {
        let d = tempfile::tempdir().unwrap();
        let d = full_set(d.path(), CUBE, C50);
        let with = run(&d, None);
        for f in ["full.pdb", "minimal.pdb"] {
            fs::remove_file(d.join(f)).unwrap();
        }
        let without = run(&d, None);
        let fails: Vec<_> = without.iter().filter(|x| x.level == Level::Fail).collect();
        assert!(fails.is_empty(), "{fails:?}");
        // the solute and solvent checks read the psf pair instead
        assert_eq!(
            levels(&without, None),
            vec![(Level::Warn, "minimal.psf".into())]
        );
        assert_eq!(levels(&with, None), toy_set_warns());
        // every check that ran with the pdbs still runs (the box check
        // still compares the trajectories' boxes)
        let checks = |f: &[Finding]| -> std::collections::BTreeSet<String> {
            f.iter().map(|x| x.check.to_string()).collect()
        };
        let mut lost: Vec<_> = checks(&with)
            .difference(&checks(&without))
            .cloned()
            .collect();
        lost.sort();
        assert!(lost.is_empty(), "{lost:?}");
    }

    // --- box geometry ------------------------------------------------------
    #[test]
    fn read_pdb_names_a_bad_coordinate() -> Result<()> {
        let d = tempfile::tempdir()?;
        let p = d.path().join("o.pdb");
        let mut line =
            "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C  "
                .to_string();
        line.replace_range(46..54, "********");
        fs::write(&p, format!("{line}\nEND\n"))?;
        let e = read_pdb(&p).unwrap_err().to_string();
        assert!(
            e.starts_with("line 1: columns 47-54: an overflowed coordinate"),
            "{e}"
        );
        line.replace_range(46..54, "  12.3ab");
        fs::write(&p, format!("{line}\nEND\n"))?;
        let e = read_pdb(&p).unwrap_err().to_string();
        assert!(e.starts_with("line 1: columns 47-54: "), "{e}");
        assert!(!e.contains("overflowed"), "{e}");
        Ok(())
    }

    #[test]
    fn box_kinds() {
        let rows = |a: Xyz, b: Xyz, c: Xyz| [a, b, c];
        for (b, kind) in [
            (ZERO_BOX, "zero"),
            ([[1e-8; 3]; 3], "zero"),
            (CUBE, "cell"),
            (INF_BOX, "non-finite"),
            ([[f64::NAN; 3]; 3], "non-finite"),
            (rows([-7083.2, 0.0, 0.0], [0.0; 3], [0.0; 3]), "bad"), // 105222 rep_10
            (
                rows([1992603.5, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]),
                "bad",
            ),
            (
                rows([5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 0.01]),
                "bad",
            ),
            (
                rows([5.0, 0.0, 0.0], [5.0, 0.001, 0.0], [0.0, 0.0, 5.0]),
                "bad",
            ), // flat
            (
                rows([5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [2.5, 2.5, 3.54]),
                "cell",
            ), // triclinic
        ] {
            assert_eq!(box_kind(&b), kind, "{b:?}");
        }
    }

    #[test]
    fn a_rotated_cell_is_the_same_cell() {
        let (s, c) = 37f64.to_radians().sin_cos();
        let b: Mat3 = [[5.0, 0.0, 0.0], [0.0, 6.0, 0.0], [1.0, 1.0, 7.0]];
        let rot = b.map(|r| [c * r[0] - s * r[1], s * r[0] + c * r[1], r[2]]);
        assert_eq!(box_kind(&rot), "cell");
        assert!(same_cell(&b, &rot));
        assert!(!same_cell(&b, &b.map(|r| r.map(|v| v * 1.01))));
    }

    #[test]
    fn cryst1_round_trip() {
        let (l, a) =
            lengths_angles(&box_from_cryst1(&[50.0, 60.0, 70.0, 80.0, 85.0, 95.0]));
        for (x, y) in l
            .iter()
            .zip([5.0, 6.0, 7.0])
            .chain(a.iter().zip([80.0, 85.0, 95.0]))
        {
            assert!((x - y).abs() < 1e-9, "{l:?} {a:?}");
        }
    }

    // --- readers -------------------------------------------------------------
    #[test]
    fn readers_agree_on_our_shapes() {
        let d = tempfile::tempdir().unwrap();
        let p = read_pdb(&write_pdb(&d.path().join("x.pdb"), &ATOMS, &XYZ, None, 1))
            .unwrap();
        let s = read_psf(&write_psf(&d.path().join("x.psf"), &ATOMS)).unwrap();
        let c =
            read_mmcif(&write_mmcif(&d.path().join("x.mmcif"), &ATOMS, &XYZ)).unwrap();
        assert_eq!(p.atoms.last().unwrap().resname, "TIP3"); // column 17
        let key = |s: &Structure| {
            s.atoms
                .iter()
                .map(|a| (a.name.clone(), a.resname.clone(), a.resid))
                .collect::<Vec<_>>()
        };
        assert_eq!(key(&p), key(&s));
        assert_eq!(key(&p), key(&c));
        assert_eq!(p.xyz, c.xyz);
        assert_eq!(c.atoms[0].element, "N");
    }

    #[test]
    fn pdb_reads_the_first_model_only() {
        let d = tempfile::tempdir().unwrap();
        let p = read_pdb(&write_pdb(&d.path().join("m.pdb"), &ATOMS, &XYZ, None, 3))
            .unwrap();
        assert_eq!(p.atoms.len(), 6);
    }

    #[test]
    fn mmcif_quoted_names_and_second_model() {
        let d = tempfile::tempdir().unwrap();
        let atoms: [A; 2] = [("O5'", "DA", 1, "O"), ("C5'", "DA", 1, "C")];
        let p = write_mmcif(&d.path().join("q.mmcif"), &atoms, &XYZ[..2]);
        let mut text = fs::read_to_string(&p).unwrap();
        text = text.replace("#\n", "") + "ATOM 3 C X DA A 1 0 0 0 2\n";
        fs::write(&p, text).unwrap();
        let c = read_mmcif(&p).unwrap();
        assert_eq!(
            c.atoms.iter().map(|a| a.name.as_str()).collect::<Vec<_>>(),
            ["O5'", "C5'"]
        );
    }

    #[test]
    fn cif_tokens_handle_quotes() {
        assert_eq!(
            cif_tokens(r#"ATOM 1 "O5'" 'a b' x"#),
            ["ATOM", "1", "O5'", "a b", "x"]
        );
    }

    #[test]
    fn a_large_compressed_xtc_reads_back() {
        let d = tempfile::tempdir().unwrap();
        let xyz: Vec<Xyz> = (0..12).map(|i| [i as f64, 2.0 * i as f64, 3.0]).collect();
        let p = write_xtc(
            &d.path().join("big.xtc"),
            &xyz,
            &[CUBE; 4],
            &[0.0, 5.0, 10.0, 15.0],
        );
        let f = read_xtc(&p).unwrap();
        assert_eq!((f.natoms, f.times.len()), (12, 4));
        let first = f.first_xyz.unwrap();
        assert!(
            first
                .iter()
                .zip(&xyz)
                .all(|(a, b)| (0..3).all(|k| (a[k] - b[k]).abs() < 0.011))
        );
    }

    #[test]
    fn a_damaged_xtc_is_an_error_not_a_panic() {
        let d = tempfile::tempdir().unwrap();
        let p = xtc(&d.path().join("x.xtc"), 3, CUBE);
        let mut bytes = fs::read(&p).unwrap();
        bytes[55] ^= 0x7f; // the repeated atom count (bytes 52-55)
        fs::write(&p, bytes).unwrap();
        assert!(read_xtc(&p).is_err());
    }

    // --- check 1: box ----------------------------------------------------------
    #[test]
    fn a_consistent_box_passes() {
        let d = tempfile::tempdir().unwrap();
        assert_eq!(
            levels(
                &run(&full_set(&d.path().join("s"), CUBE, C50), Some(true)),
                None
            ),
            toy_set_warns()
        );
    }

    #[test]
    fn no_box_passes_with_no_box() {
        let d = tempfile::tempdir().unwrap();
        assert_eq!(
            levels(
                &run(&full_set(&d.path().join("s"), ZERO_BOX, None), Some(false)),
                None
            ),
            toy_set_warns()
        );
    }

    #[test]
    fn the_105222_box_fails() {
        let d = tempfile::tempdir().unwrap();
        let f = run(&full_set(&d.path().join("s"), INF_BOX, None), None);
        let box_ = levels(&f, Some("box"));
        assert!(
            box_.contains(&fail("full.xtc")) && box_.contains(&fail("minimal.xtc")),
            "{f:?}"
        );
        let m = &f.iter().find(|x| x.file == "full.xtc").unwrap().message;
        assert!(m.starts_with("3 of 3 frames have a non-finite box (first at frame 0: [inf, inf, 0, 2.06"), "{m}");
    }

    #[test]
    fn some_frames_with_a_box_and_some_without_fails() {
        let d = tempfile::tempdir().unwrap();
        let p = write_xtc(
            &d.path().join("full.xtc"),
            &XYZ[..3],
            &[CUBE, ZERO_BOX, CUBE],
            &[0.0, 1.0, 2.0],
        );
        let f = check_box(&[read_xtc(&p).unwrap()], &HashMap::new(), None).unwrap();
        assert_eq!(levels(&f, None), vec![fail("full.xtc")]);
        assert!(f[0].message.contains("1 frames have no box and 2 have one"));
    }

    #[test]
    fn the_box_must_match_the_pipelines_decision() {
        for (bp, b) in [(true, ZERO_BOX), (false, CUBE)] {
            let d = tempfile::tempdir().unwrap();
            let fr = read_xtc(&xtc(&d.path().join("full.xtc"), 3, b)).unwrap();
            let f = check_box(&[fr], &HashMap::new(), Some(bp)).unwrap();
            assert_eq!(levels(&f, None), vec![fail("full.xtc")], "{bp}");
        }
    }

    #[test]
    fn sampled_may_have_no_box_when_the_run_has_one() {
        let d = tempfile::tempdir().unwrap();
        let fr = read_xtc(&xtc(&d.path().join("sampled.xtc"), 3, ZERO_BOX)).unwrap();
        assert_eq!(
            levels(
                &check_box(&[fr], &HashMap::new(), Some(true)).unwrap(),
                None
            ),
            vec![]
        );
    }

    #[test]
    fn cryst1_must_match_the_first_frame() {
        let d = tempfile::tempdir().unwrap();
        let f = run(
            &full_set(
                &d.path().join("s"),
                CUBE,
                Some([52.0, 50.0, 50.0, 90.0, 90.0, 90.0]),
            ),
            None,
        );
        assert!(levels(&f, Some("box")).contains(&fail("full.pdb")), "{f:?}");
    }

    #[test]
    fn missing_cryst1_with_a_box_warns() {
        let d = tempfile::tempdir().unwrap();
        let f = run(&full_set(&d.path().join("s"), CUBE, None), None);
        assert_eq!(
            levels(&f, Some("box")),
            vec![(Level::Warn, "full.pdb".into())]
        );
    }

    #[test]
    fn a_cryst1_without_a_box_fails_but_the_no_box_cryst1_passes() {
        let d = tempfile::tempdir().unwrap();
        let f = run(&full_set(&d.path().join("a"), ZERO_BOX, C50), None);
        assert!(levels(&f, Some("box")).contains(&fail("full.pdb")), "{f:?}");
        let f = run(
            &full_set(
                &d.path().join("b"),
                ZERO_BOX,
                Some([1.0, 1.0, 1.0, 90.0, 90.0, 90.0]),
            ),
            None,
        );
        assert_eq!(levels(&f, Some("box")), vec![]);
    }

    // --- check 2: time -----------------------------------------------------------
    fn frames(d: &Path, name: &str, times: &[f64]) -> Frames {
        read_xtc(&write_xtc(
            &d.join(name),
            &XYZ[..3],
            &vec![CUBE; times.len()],
            times,
        ))
        .unwrap()
    }

    #[test]
    fn times_in_order_pass() {
        let d = tempfile::tempdir().unwrap();
        assert_eq!(
            levels(
                &check_time(
                    &[frames(d.path(), "full.xtc", &[0.0, 10.0, 20.0])],
                    None,
                    ""
                ),
                None
            ),
            vec![]
        );
    }

    #[test]
    fn time_going_backwards_fails() {
        let d = tempfile::tempdir().unwrap();
        let f = check_time(
            &[frames(d.path(), "full.xtc", &[0.0, 10.0, 5.0, 20.0])],
            None,
            "",
        );
        assert_eq!(levels(&f, None), vec![fail("full.xtc")]);
        assert!(f[0].message.contains("10 -> 5 ps"), "{}", f[0].message);
    }

    #[test]
    fn a_repeated_frame_time_warns() {
        let d = tempfile::tempdir().unwrap();
        let f = check_time(
            &[frames(d.path(), "full.xtc", &[0.0, 10.0, 10.0, 20.0])],
            None,
            "",
        );
        assert_eq!(levels(&f, None), vec![(Level::Warn, "full.xtc".into())]);
        assert!(f[0].message.contains("repeat"));
    }

    #[test]
    fn no_time_axis_warns_once() {
        let d = tempfile::tempdir().unwrap();
        let f = check_time(&[frames(d.path(), "sampled.xtc", &[0.0; 5])], None, "");
        assert_eq!(levels(&f, None), vec![(Level::Warn, "sampled.xtc".into())]);
        assert_eq!(f[0].message, "no time axis: all 5 frames are at 0 ps");
    }

    #[test]
    fn non_finite_times_fail() {
        let d = tempfile::tempdir().unwrap();
        let f = check_time(
            &[frames(d.path(), "full.xtc", &[0.0, f64::NAN, 2.0])],
            None,
            "",
        );
        assert_eq!(levels(&f, None), vec![fail("full.xtc")]);
    }

    #[test]
    fn skipped_time_is_only_reported() {
        let d = tempfile::tempdir().unwrap();
        let f = check_time(
            &[frames(
                d.path(),
                "full.xtc",
                &[0.0, 10.0, 20.0, 100.0, 110.0],
            )],
            None,
            "",
        );
        assert_eq!(levels(&f, None), vec![]);
        assert!(f.iter().any(|x| x.level == Level::Info && x.message.contains("uneven spacing")));
    }

    #[test]
    fn full_and_minimal_must_have_the_same_frames() {
        let d = tempfile::tempdir().unwrap();
        let f = check_time(
            &[
                frames(d.path(), "full.xtc", &[0.0, 10.0, 20.0]),
                frames(d.path(), "minimal.xtc", &[0.0, 10.0]),
            ],
            None,
            "",
        );
        assert_eq!(levels(&f, None), vec![fail("minimal.xtc")]);
        let f = check_time(
            &[
                frames(d.path(), "full.xtc", &[0.0, 10.0, 20.0]),
                frames(d.path(), "minimal.xtc", &[0.0, 10.0, 30.0]),
            ],
            None,
            "",
        );
        assert_eq!(levels(&f, None), vec![fail("minimal.xtc")]);
    }

    #[test]
    fn source_times_match_from_any_start() {
        let d = tempfile::tempdir().unwrap();
        let f = check_time(
            &[frames(d.path(), "full.xtc", &[0.0, 10.0, 20.0, 100.0])],
            Some(&[1000.0, 1010.0, 1020.0, 1100.0]),
            "s.xtc",
        );
        assert_eq!(levels(&f, None), vec![]);
    }

    #[test]
    fn a_grid_stamped_over_skipped_source_time_fails() {
        let d = tempfile::tempdir().unwrap();
        let f = check_time(
            &[frames(d.path(), "full.xtc", &[0.0, 10.0, 20.0, 30.0])],
            Some(&[0.0, 10.0, 20.0, 100.0]),
            "s.xtc",
        );
        assert_eq!(levels(&f, None), vec![fail("full.xtc")]);
        assert!(f[0].message.contains("source 100 ps"), "{}", f[0].message);
    }

    #[test]
    fn a_different_frame_count_from_the_source_warns() {
        let d = tempfile::tempdir().unwrap();
        let src: Vec<f64> = (0..130).map(f64::from).collect();
        let f = check_time(
            &[frames(d.path(), "full.xtc", &[0.0, 10.0, 20.0])],
            Some(&src),
            "s.xtc",
        );
        assert_eq!(levels(&f, None), vec![(Level::Warn, "full.xtc".into())]);
    }

    #[test]
    fn source_times_come_from_xtc_only() {
        let d = tempfile::tempdir().unwrap();
        let p = write_xtc(
            &d.path().join("src.xtc"),
            &XYZ[..3],
            &[CUBE; 3],
            &[5.0, 15.0, 25.0],
        );
        assert_eq!(read_source_times(&p).unwrap(), Some(vec![5.0, 15.0, 25.0]));
        assert_eq!(read_source_times(&d.path().join("src.dcd")).unwrap(), None);
    }

    // --- check 3: atoms ------------------------------------------------------------
    #[test]
    fn files_that_agree_pass() {
        let d = tempfile::tempdir().unwrap();
        assert_eq!(
            levels(
                &run(&full_set(&d.path().join("s"), CUBE, C50), None),
                Some("atoms")
            ),
            vec![]
        );
    }

    #[test]
    fn atom_counts_must_agree() {
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        write_pdb(&s.join("full.pdb"), &ATOMS[..5], &XYZ[..5], C50, 1);
        assert!(levels(&run(&s, None), Some("atoms")).contains(&fail("full")));
    }

    #[test]
    fn one_wrong_atom_fails() {
        for (i, field, value, expect) in [
            (1, 0, "CB", "atom name"),
            (3, 1, "ALA", "residue name"),
            (0, 3, "XP", "not element symbols"),
        ] {
            let d = tempfile::tempdir().unwrap();
            let s = full_set(&d.path().join("s"), CUBE, C50);
            let mut atoms = ATOMS;
            match field {
                0 => atoms[i].0 = value,
                1 => atoms[i].1 = value,
                _ => atoms[i].3 = value,
            }
            write_mmcif(&s.join("full.mmcif"), &atoms, &XYZ);
            let f: Vec<Finding> = run(&s, None)
                .into_iter()
                .filter(|x| x.level == Level::Fail)
                .collect();
            assert!(
                !f.is_empty()
                    && f[0].file == "full.mmcif"
                    && f[0].message.contains(expect),
                "{expect}: {f:?}"
            );
        }
    }

    #[test]
    fn long_names_compare_as_far_as_the_narrow_format_holds() {
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        let mut atoms = ATOMS;
        atoms[5].1 = "TIP3XX";
        write_psf(&s.join("full.psf"), &atoms);
        assert_eq!(levels(&run(&s, None), Some("atoms")), vec![]);
    }

    #[test]
    fn psf_numbering_per_segment_is_info() {
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        let mut atoms = ATOMS;
        atoms[5].2 = 1;
        write_psf(&s.join("full.psf"), &atoms);
        let f = run(&s, None);
        assert_eq!(levels(&f, Some("atoms")), vec![]);
        assert!(
            f.iter().any(|x| x.level == Level::Info
                && x.message.contains("numbered differently")),
            "{f:?}"
        );
    }

    #[test]
    fn residues_split_differently_fails() {
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        let mut atoms: Vec<A> = ATOMS.to_vec();
        atoms[3] = ("N", "LYS", 15, "N"); // GLY's N put in LYS
        atoms[4] = ("CA", "LYS", 16, "C");
        let atoms: Vec<A> = atoms
            .into_iter()
            .map(|a| (a.0, if a.1 == "TIP3" { "TIP3" } else { "LYS" }, a.2, a.3))
            .collect();
        write_pdb(&s.join("full.pdb"), &atoms, &XYZ, C50, 1);
        let f: Vec<Finding> = run(&s, None)
            .into_iter()
            .filter(|x| x.level == Level::Fail && x.check == "atoms")
            .collect();
        assert!(!f.is_empty() && f[0].file == "full.pdb", "{f:?}");
    }

    #[test]
    fn structure_coordinates_must_equal_frame_0() {
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        let mut moved = XYZ;
        moved[2][0] += 0.5;
        write_pdb(&s.join("full.pdb"), &ATOMS, &moved, C50, 1);
        let f: Vec<Finding> = run(&s, None)
            .into_iter()
            .filter(|x| x.level == Level::Fail)
            .collect();
        assert!(
            f[0].file == "full.pdb" && f[0].message.contains("atom 3"),
            "{f:?}"
        );
    }

    #[test]
    fn xtc_precision_is_not_a_difference() {
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        let nudged = XYZ.map(|x| x.map(|v| v + 0.004));
        write_pdb(&s.join("full.pdb"), &ATOMS, &nudged, C50, 1);
        assert_eq!(levels(&run(&s, None), Some("atoms")), vec![]);
    }

    #[test]
    fn gro_files_are_ignored() {
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        fs::write(s.join("full.gro"), "garbage\n 1\n").unwrap();
        assert!(!find_files(&s).contains_key("full.gro"));
        assert_eq!(levels(&run(&s, None), None), toy_set_warns());
    }

    #[test]
    fn only_the_given_folder_is_read() {
        // A bad replicate next to a good one is not looked at: one call
        // checks one folder (`check-outputs rep_*` used to check rep_1 only)
        let d = tempfile::tempdir().unwrap();
        let good = full_set(&d.path().join("rep_1"), CUBE, C50);
        let bad = full_set(&d.path().join("rep_2"), CUBE, C50);
        write_pdb(&bad.join("minimal.pdb"), &ATOMS[..4], &XYZ[..4], None, 1);
        assert!(find_files(&good).values().all(|p| p.starts_with(&good)));
        assert_eq!(levels(&run(&good, None), None), toy_set_warns());
        assert!(levels(&run(&bad, None), Some("atoms")).contains(&fail("minimal")));
    }

    #[test]
    fn files_in_subfolders_are_not_found() {
        let d = tempfile::tempdir().unwrap();
        full_set(&d.path().join("rep_1"), CUBE, C50);
        assert!(find_files(d.path()).is_empty());
        let f = run(d.path(), None);
        assert_eq!(f.len(), 1, "{f:?}");
        assert_eq!((f[0].level, f[0].check), (Level::Fail, "files"));
    }

    #[test]
    fn an_empty_folder_is_a_failure() {
        let d = tempfile::tempdir().unwrap();
        fs::write(d.path().join("full.gro"), "only a gro\n 0\n").unwrap();
        let f = run(d.path(), None);
        assert_eq!(f.len(), 1, "{f:?}");
        assert_eq!(f[0].level, Level::Fail);
        assert!(f[0].message.contains("none of"), "{f:?}");
    }

    #[test]
    fn a_missing_folder_is_an_error() {
        let d = tempfile::tempdir().unwrap();
        let missing = d.path().join("nope");
        let e = run_checks(&missing, None, None).unwrap_err();
        assert!(e.to_string().contains("not a folder"), "{e}");
        fs::write(&missing, "a file").unwrap();
        assert!(run_checks(&missing, None, None).is_err());
    }

    #[test]
    fn an_unreadable_file_is_a_failure_not_an_error() {
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        fs::write(s.join("full.mmcif"), "not a cif").unwrap();
        assert!(levels(&run(&s, None), Some("atoms")).contains(&fail("full.mmcif")));
    }

    #[test]
    fn findings_serialize_for_json() {
        let f = finding("box", Level::Fail, "full.xtc", "m".into());
        assert_eq!(
            serde_json::to_string(&f).unwrap(),
            r#"{"check":"box","level":"fail","file":"full.xtc","message":"m"}"#
        );
    }

    #[test]
    fn short_numbers() {
        assert_eq!(fmt_g(2.0635762214660645), "2.064");
        assert_eq!(fmt_g(f64::NEG_INFINITY), "-inf");
        assert_eq!(fmt_g(0.0), "0");
        assert_eq!(fmt_g(-6.9e14), "-6.900e14");
        assert_eq!(fmt_g(100.0), "100");
    }

    /// The outputs this was tuned on, when present (the ddd host):
    /// MDR_CHECK_OUTPUTS_DIRS=dir:dir cargo test -p mdr-process -- --ignored real_outputs
    #[test]
    #[ignore = "needs processed folders in MDR_CHECK_OUTPUTS_DIRS"]
    fn real_outputs_pass() {
        let dirs =
            std::env::var("MDR_CHECK_OUTPUTS_DIRS").expect("MDR_CHECK_OUTPUTS_DIRS");
        for d in dirs.split(':') {
            let fails: Vec<Finding> = run(Path::new(d), None)
                .into_iter()
                .filter(|x| x.level == Level::Fail)
                .collect();
            assert!(fails.is_empty(), "{d}: {fails:?}");
        }
    }

    // --- whole-structure shift (DDD 3tpu/4gm3, 2026-11-12) -------------------
    fn shifted(xyz: &[Xyz], t: Xyz) -> Vec<Xyz> {
        xyz.iter()
            .map(|a| [a[0] + t[0], a[1] + t[1], a[2] + t[2]])
            .collect()
    }

    /// A deterministic +-0.004 A pattern, like XTC/PDB rounding
    fn jitter(xyz: &[Xyz]) -> Vec<Xyz> {
        xyz.iter()
            .enumerate()
            .map(|(i, a)| {
                let j = |k: usize| if (i + k) % 2 == 0 { 0.004 } else { -0.004 };
                [a[0] + j(0), a[1] + j(1), a[2] + j(2)]
            })
            .collect()
    }

    fn big(n: usize) -> Vec<Xyz> {
        (0..n)
            .map(|i| {
                let f = i as f64;
                [
                    20.0 + (f * 0.37) % 80.0,
                    21.0 + (f * 0.53) % 117.0,
                    22.0 + (f * 0.71) % 143.0,
                ]
            })
            .collect()
    }

    #[test]
    fn compare_identical_is_all_zero() {
        let d = compare_coords(&XYZ, &XYZ);
        assert_eq!(
            (d.shift, d.raw_max, d.max, d.beyond),
            ([0.0; 3], 0.0, 0.0, 0)
        );
        assert!(!d.non_finite);
        assert_eq!(coord_finding(&d, "minimal.pdb", "minimal.xtc"), None);
    }

    #[test]
    fn compare_takes_out_a_uniform_shift() {
        let frame = big(1000);
        let pdb = shifted(&frame, [0.0, -0.003, 0.028]);
        let d = compare_coords(&pdb, &frame);
        assert!((d.shift[2] - 0.028).abs() < 1e-9 && (d.shift[1] + 0.003).abs() < 1e-9);
        assert!((d.raw_max - 0.028).abs() < 1e-9);
        assert!(d.max < 1e-9 && d.beyond == 0);
    }

    #[test]
    fn a_4gm3_like_shift_is_info_not_fail() {
        // 0.028 A in z plus rounding noise, as minimal.pdb vs minimal.xtc
        let frame = big(5000);
        let pdb = jitter(&shifted(&frame, [-0.0005, -0.0033, 0.0276]));
        let d = compare_coords(&pdb, &frame);
        assert!(d.raw_max > COORD_TOL_A, "{d:?}");
        assert!(d.max < 0.006, "{d:?}");
        let f = coord_finding(&d, "minimal.pdb", "minimal.xtc").unwrap();
        assert_eq!(f.level, Level::Info, "{f:?}");
        assert!(
            f.message.contains("shifted as a whole") && f.message.contains("0.028"),
            "{}",
            f.message
        );
    }

    #[test]
    fn a_shift_over_the_shift_limit_fails() {
        let frame = big(100);
        let d = compare_coords(&shifted(&frame, [0.0, 0.15, 0.0]), &frame);
        let f = coord_finding(&d, "minimal.pdb", "minimal.xtc").unwrap();
        assert_eq!(f.level, Level::Fail);
        assert!(f.message.contains("over 0.1 A"), "{}", f.message);
    }

    #[test]
    fn a_negative_shift_over_the_limit_fails() {
        let frame = big(100);
        let d = compare_coords(&shifted(&frame, [-0.2, 0.0, 0.0]), &frame);
        assert_eq!(coord_finding(&d, "a", "b").unwrap().level, Level::Fail);
    }

    #[test]
    fn a_shift_just_under_the_limit_passes_as_info() {
        let frame = big(100);
        let d = compare_coords(&shifted(&frame, [0.0, 0.0, 0.099]), &frame);
        assert_eq!(coord_finding(&d, "a", "b").unwrap().level, Level::Info);
    }

    #[test]
    fn a_small_shift_under_the_tolerance_says_nothing() {
        let frame = big(100);
        let d = compare_coords(&shifted(&frame, [0.01, 0.0, 0.0]), &frame);
        assert_eq!(coord_finding(&d, "a", "b"), None);
    }

    #[test]
    fn one_moved_atom_still_fails_in_a_big_structure() {
        let frame = big(5000);
        let mut pdb = jitter(&frame);
        pdb[1234][0] += 0.05;
        let d = compare_coords(&pdb, &frame);
        assert_eq!((d.worst, d.beyond), (1234, 1), "{d:?}");
        let f = coord_finding(&d, "minimal.pdb", "minimal.xtc").unwrap();
        assert_eq!(f.level, Level::Fail);
        assert!(
            f.message.contains("atom 1235") && f.message.contains("1 atoms beyond"),
            "{}",
            f.message
        );
    }

    #[test]
    fn a_moved_atom_on_top_of_a_shift_still_fails() {
        let frame = big(5000);
        let mut pdb = shifted(&frame, [0.0, 0.0, 0.028]);
        pdb[7][1] += 0.04;
        let d = compare_coords(&pdb, &frame);
        let f = coord_finding(&d, "a", "b").unwrap();
        assert_eq!(f.level, Level::Fail, "{f:?}");
        assert!(
            f.message.contains("after a whole-structure shift"),
            "{}",
            f.message
        );
    }

    #[test]
    fn a_moved_chain_is_not_a_shift() {
        // A quarter of the atoms moved 2 A: the mean is 0.5 A (over the
        // shift limit) and the rest is 1.5 A off either way
        let frame = big(400);
        let mut pdb = frame.clone();
        for a in pdb.iter_mut().take(100) {
            a[0] += 2.0;
        }
        let f = coord_finding(&compare_coords(&pdb, &frame), "a", "b").unwrap();
        assert_eq!(f.level, Level::Fail);
    }

    #[test]
    fn a_far_moved_chain_in_a_huge_system_still_fails() {
        // Damaged DDD last frames: a chain 1e4 A away. Even as 1% of the
        // atoms the mean shift is far over the limit, and so is the rest.
        let frame = big(10000);
        let mut pdb = frame.clone();
        for a in pdb.iter_mut().take(100) {
            a[2] += 1.0e4;
        }
        let d = compare_coords(&pdb, &frame);
        assert!(d.max > 1000.0);
        assert_eq!(coord_finding(&d, "a", "b").unwrap().level, Level::Fail);
    }

    #[test]
    fn a_small_spread_damage_that_averages_out_still_fails() {
        // Half the atoms +0.05, half -0.05 in x: mean 0, every atom off
        let frame = big(1000);
        let pdb: Vec<Xyz> = frame
            .iter()
            .enumerate()
            .map(|(i, a)| [a[0] + if i % 2 == 0 { 0.05 } else { -0.05 }, a[1], a[2]])
            .collect();
        let d = compare_coords(&pdb, &frame);
        assert!(d.shift[0].abs() < 1e-9 && d.beyond == 1000, "{d:?}");
        assert_eq!(coord_finding(&d, "a", "b").unwrap().level, Level::Fail);
    }

    #[test]
    fn non_finite_coordinates_fail() {
        let mut pdb = XYZ.to_vec();
        pdb[2][1] = f64::NAN;
        let d = compare_coords(&pdb, &XYZ);
        assert!(d.non_finite);
        let f = coord_finding(&d, "minimal.pdb", "minimal.xtc").unwrap();
        assert!(
            f.level == Level::Fail && f.message.contains("not finite"),
            "{f:?}"
        );
    }

    #[test]
    fn infinite_frame_coordinates_fail() {
        let mut frame = XYZ.to_vec();
        frame[0][0] = f64::INFINITY;
        let d = compare_coords(&XYZ, &frame);
        assert_eq!(coord_finding(&d, "a", "b").unwrap().level, Level::Fail);
    }

    #[test]
    fn empty_lists_compare_clean() {
        let d = compare_coords(&[], &[]);
        assert_eq!(
            (d.shift, d.max, d.beyond, d.non_finite),
            ([0.0; 3], 0.0, 0, false)
        );
        assert_eq!(coord_finding(&d, "a", "b"), None);
    }

    #[test]
    fn a_single_atom_off_is_only_a_shift() {
        // One atom: any difference is its own mean; within the shift limit
        // it is reported, not failed
        let d = compare_coords(&[[1.0, 1.0, 1.05]], &[[1.0, 1.0, 1.0]]);
        assert!(d.max < 1e-9);
        assert_eq!(coord_finding(&d, "a", "b").unwrap().level, Level::Info);
    }

    #[test]
    fn shifted_minimal_pdb_set_passes_with_info() {
        // Whole file set: minimal.pdb shifted 0.03 A in z vs minimal.xtc
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        let moved: Vec<Xyz> = shifted(&XYZ[..5], [0.0, 0.0, 0.03]);
        write_pdb(&s.join("minimal.pdb"), &ATOMS[..5], &moved, None, 1);
        let all = run(&s, None);
        assert_eq!(levels(&all, Some("atoms")), vec![], "{all:?}");
        assert!(
            all.iter().any(|x| x.level == Level::Info
                && x.file == "minimal.pdb"
                && x.message.contains("shifted as a whole")),
            "{all:?}"
        );
    }

    #[test]
    fn far_shifted_minimal_pdb_set_fails() {
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        let moved: Vec<Xyz> = shifted(&XYZ[..5], [0.0, 0.0, 0.3]);
        write_pdb(&s.join("minimal.pdb"), &ATOMS[..5], &moved, None, 1);
        assert_eq!(
            levels(&run(&s, None), Some("atoms")),
            vec![(Level::Fail, "minimal.pdb".to_string())]
        );
    }

    #[test]
    fn shifted_mmcif_set_passes_with_info() {
        let d = tempfile::tempdir().unwrap();
        let s = full_set(&d.path().join("s"), CUBE, C50);
        write_mmcif(
            &s.join("full.mmcif"),
            &ATOMS,
            &shifted(&XYZ, [0.025, 0.0, 0.0]),
        );
        assert_eq!(levels(&run(&s, None), Some("atoms")), vec![]);
    }

    /// Real outputs that failed only by a whole-structure shift before
    /// 0.38.0 must now pass (the ddd host:
    /// /mdrepotmp/work-coordtol-2026-11-12/{4gm3,3tpu}/out):
    /// MDR_CHECK_OUTPUTS_SHIFTED=dir:dir cargo test -p mdr-process -- --ignored real_shifted
    #[test]
    #[ignore = "needs processed folders in MDR_CHECK_OUTPUTS_SHIFTED"]
    fn real_shifted_outputs_pass() {
        let dirs = std::env::var("MDR_CHECK_OUTPUTS_SHIFTED")
            .expect("MDR_CHECK_OUTPUTS_SHIFTED");
        for d in dirs.split(':') {
            let all = run(Path::new(d), None);
            let fails: Vec<&Finding> =
                all.iter().filter(|x| x.level == Level::Fail).collect();
            assert!(fails.is_empty(), "{d}: {fails:?}");
            assert!(
                all.iter().any(|x| x.file == "minimal.pdb"
                    && x.message.contains("shifted as a whole")),
                "{d}: {all:?}"
            );
        }
    }

    // --- solute ---------------------------------------------------------------

    /// A structure from (atom, residue, resid) triples; coordinates unused
    fn st(name: &str, atoms: &[(&str, &str, i64)]) -> Structure {
        Structure {
            name: name.into(),
            atoms: atoms
                .iter()
                .map(|(a, r, i)| Atom {
                    name: a.to_string(),
                    resname: r.to_string(),
                    resid: *i,
                    element: String::new(),
                })
                .collect(),
            xyz: None,
            resid_wrap: None,
            resname_width: None,
            name_width: None,
        }
    }

    /// Protein, then a ligand MOL (3 atoms), then the given extras
    fn solvated(
        extra: &[(&'static str, &'static str, i64)],
    ) -> Vec<(&'static str, &'static str, i64)> {
        let mut v = vec![
            ("N", "ALA", 1),
            ("CA", "ALA", 1),
            ("N", "GLY", 2),
            ("C1", "MOL", 3),
            ("C2", "MOL", 3),
            ("O1", "MOL", 3),
        ];
        v.extend_from_slice(extra);
        v
    }

    fn fails(f: &[Finding]) -> Vec<&Finding> {
        f.iter().filter(|x| x.level == Level::Fail).collect()
    }

    #[test]
    fn solute_ligand_kept_passes() {
        let full = st(
            "full.pdb",
            &solvated(&[("OW", "SOL", 4), ("NA", "NA", 5), ("CL", "CL", 6)]),
        );
        let min = st("minimal.pdb", &solvated(&[]));
        let f = check_solute(&full, &min);
        assert!(fails(&f).is_empty(), "{f:?}");
        assert_eq!(f[0].level, Level::Info);
        assert!(f[0].message.contains("(3)"), "{f:?}"); // ALA GLY MOL
    }

    #[test]
    fn solute_ligand_dropped_fails() {
        // MDR00015163's shape: minimal is full without MOL
        let full = st("full.pdb", &solvated(&[]));
        let min = st("minimal.pdb", &solvated(&[])[..3]);
        let f = check_solute(&full, &min);
        assert_eq!(fails(&f).len(), 1, "{f:?}");
        assert_eq!(f[0].file, "minimal.pdb");
        assert_eq!(f[0].check, "solute");
        assert!(f[0].message.contains("MOL (0 of 1)"), "{f:?}");
        assert!(!f[0].message.contains("ALA"), "{f:?}");
    }

    #[test]
    fn solute_fewer_copies_fails() {
        // three copies of a probe in full, two in minimal
        let lig = |i| ("C1", "LIG", i);
        let full = st("full.pdb", &[("N", "ALA", 1), lig(2), lig(3), lig(4)]);
        let min = st("minimal.pdb", &[("N", "ALA", 1), lig(2), lig(3)]);
        let f = check_solute(&full, &min);
        assert!(fails(&f)[0].message.contains("LIG (2 of 3)"), "{f:?}");
    }

    #[test]
    fn solute_every_dropped_name_passes() {
        // each name minimal may drop, in the case the pipelines write it
        let mut extra = vec![];
        for (i, name) in [
            "WAT", "HOH", "TIP3", "TIP3P", "TIP4", "TIP4P", "TIP5", "OPC", "SPC",
            "SOL", "OHH", "T3H", "T3P", "TP3", "SPCE", "H2O", "NA", "CL", "K", "SOD",
            "CLA", "Na+", "Cl-", "K+", "Mg2+", "MG", "NA+", "CL-", "DPPC", "POPC",
            "POPE", "DOPC", "DLPC", "DMPC", "DSPC", "CHOL", "sol", "wat",
        ]
        .into_iter()
        .enumerate()
        {
            extra.push(("X", name, 10 + i as i64));
        }
        let full = st("full.pdb", &solvated(&extra));
        let min = st("minimal.pdb", &solvated(&[]));
        let f = check_solute(&full, &min);
        assert!(fails(&f).is_empty(), "{f:?}");
    }

    #[test]
    fn solute_bound_metal_must_stay() {
        // Zn2+ and Ca2+ are kept in minimal (FIT_EXCLUDED_IONS, review #8):
        // dropping one is a failure
        let full = st("full.pdb", &solvated(&[("ZN", "ZN", 4), ("CA", "CA", 5)]));
        let min = st("minimal.pdb", &solvated(&[("CA", "CA", 5)]));
        let f = check_solute(&full, &min);
        let msg = &fails(&f)[0].message;
        assert!(
            msg.contains("ZN (0 of 1)") && !msg.contains("CA ("),
            "{f:?}"
        );
    }

    #[test]
    fn solute_extra_in_minimal_is_not_a_failure() {
        let full = st("full.pdb", &solvated(&[]));
        let min = st("minimal.pdb", &solvated(&[("X", "EXT", 9)]));
        assert!(fails(&check_solute(&full, &min)).is_empty());
    }

    #[test]
    fn solute_empty_minimal_lists_everything() {
        let full = st("full.pdb", &solvated(&[("OW", "SOL", 4)]));
        let min = st("minimal.pdb", &[]);
        let f = check_solute(&full, &min);
        let msg = &fails(&f)[0].message;
        for r in ["ALA (0 of 1)", "GLY (0 of 1)", "MOL (0 of 1)"] {
            assert!(msg.contains(r), "{r}: {f:?}");
        }
        assert!(!msg.contains("SOL"), "{f:?}");
    }

    #[test]
    fn solute_residues_split_by_number_and_name() {
        // two MOL residues numbered alike but apart are still two
        let full = st(
            "full.pdb",
            &[
                ("C1", "MOL", 1),
                ("C2", "MOL", 1),
                ("N", "ALA", 2),
                ("C1", "MOL", 1),
            ],
        );
        assert_eq!(residue_counts(&full.atoms).get("MOL"), Some(&2));
        let min = st(
            "minimal.pdb",
            &[("C1", "MOL", 1), ("C2", "MOL", 1), ("N", "ALA", 2)],
        );
        assert!(
            fails(&check_solute(&full, &min))[0]
                .message
                .contains("MOL (1 of 2)")
        );
    }

    #[test]
    fn dropped_names_ignore_case_and_spaces() {
        assert!(dropped_from_minimal("tip3"));
        assert!(dropped_from_minimal(" SOL "));
        assert!(dropped_from_minimal("cl-"));
        assert!(!dropped_from_minimal("MOL"));
        assert!(!dropped_from_minimal("ZN"));
        assert!(!dropped_from_minimal("CA"));
        assert!(!dropped_from_minimal(""));
    }

    #[test]
    fn solute_in_run_checks_from_pdb_files() {
        // ATOMS ends in a TIP3 water (4-letter name from column 17)
        let d = tempfile::tempdir().unwrap();
        write_pdb(&d.path().join("full.pdb"), &ATOMS, &XYZ, None, 1);
        write_pdb(
            &d.path().join("minimal.pdb"),
            &ATOMS[..5],
            &XYZ[..5],
            None,
            1,
        );
        assert_eq!(levels(&run(d.path(), None), Some("solute")), vec![]);
        // now minimal also loses the GLY
        write_pdb(
            &d.path().join("minimal.pdb"),
            &ATOMS[..3],
            &XYZ[..3],
            None,
            1,
        );
        assert_eq!(
            levels(&run(d.path(), None), Some("solute")),
            vec![(Level::Fail, "minimal.pdb".to_string())]
        );
    }

    #[test]
    fn solute_falls_back_to_psf_pair() {
        let d = tempfile::tempdir().unwrap();
        write_psf(&d.path().join("full.psf"), &ATOMS);
        write_psf(&d.path().join("minimal.psf"), &ATOMS[..3]);
        let f = check_solute_files(&find_files(d.path()));
        assert_eq!(f.len(), 1);
        assert_eq!(f[0].file, "minimal.psf");
        assert!(f[0].message.contains("GLY (0 of 1)"), "{f:?}");
    }

    #[test]
    fn solute_needs_a_pair() {
        let d = tempfile::tempdir().unwrap();
        write_pdb(&d.path().join("full.pdb"), &ATOMS, &XYZ, None, 1);
        write_psf(&d.path().join("minimal.psf"), &ATOMS[..3]);
        assert!(check_solute_files(&find_files(d.path())).is_empty());
    }

    #[test]
    fn solute_unreadable_pair_is_left_to_the_atom_check() {
        let d = tempfile::tempdir().unwrap();
        write_pdb(&d.path().join("full.pdb"), &ATOMS, &XYZ, None, 1);
        fs::write(
            d.path().join("minimal.pdb"),
            "ATOM      1  N   LYS A  15    xxxxxxxx   2.000   3.000\n",
        )
        .unwrap();
        assert!(check_solute_files(&find_files(d.path())).is_empty());
    }

    /// Real MDR-108 folders (orig/ holds the released full.pdb and
    /// minimal.pdb): MISATO lost MOL, others keep everything. On the ddd host:
    /// MDR_SOLUTE_BAD=/mdrepotmp/work-chain-ids-psf-2026-11/prod/b03/sims/MDR00015163/orig
    /// MDR_SOLUTE_GOOD=<dir>:<dir> cargo test -p mdr-process -- --ignored real_solute
    #[test]
    #[ignore = "needs MDR_SOLUTE_BAD and MDR_SOLUTE_GOOD folders"]
    fn real_solute_folders() {
        for d in std::env::var("MDR_SOLUTE_BAD")
            .expect("MDR_SOLUTE_BAD")
            .split(':')
        {
            let f = check_solute_files(&find_files(Path::new(d)));
            assert!(
                fails(&f).iter().any(|x| x.message.contains("MOL (0 of 1)")),
                "{d}: {f:?}"
            );
        }
        for d in std::env::var("MDR_SOLUTE_GOOD")
            .expect("MDR_SOLUTE_GOOD")
            .split(':')
        {
            let f = check_solute_files(&find_files(Path::new(d)));
            assert!(!f.is_empty() && fails(&f).is_empty(), "{d}: {f:?}");
        }
    }

    // --- solvent --------------------------------------------------------------

    /// A structure from (atom, residue, resid, element) quadruples
    fn ste(name: &str, atoms: &[A]) -> Structure {
        let mut s = st(
            name,
            &atoms.iter().map(|a| (a.0, a.1, a.2)).collect::<Vec<_>>(),
        );
        for (atom, a) in s.atoms.iter_mut().zip(atoms) {
            atom.element = a.3.to_string();
        }
        s
    }

    const PROTEIN: [A; 4] = [
        ("N", "ALA", 1, "N"),
        ("CA", "ALA", 1, "C"),
        ("N", "GLY", 2, "N"),
        ("CA", "GLY", 2, "C"),
    ];

    /// `n` three-site waters named `name`, numbered from 10
    fn waters(name: &'static str, n: i64) -> Vec<A> {
        (0..n)
            .flat_map(|i| {
                [
                    ("O", name, 10 + i, "O"),
                    ("H1", name, 10 + i, "H"),
                    ("H2", name, 10 + i, "H"),
                ]
            })
            .collect()
    }

    fn with(extra: &[A]) -> Vec<A> {
        let mut v = PROTEIN.to_vec();
        v.extend_from_slice(extra);
        v
    }

    fn solvent_levels(f: &[Finding]) -> Vec<Level> {
        f.iter().map(|x| x.level).collect()
    }

    #[test]
    fn solvent_stripped_minimal_is_info() {
        let full = ste("full.pdb", &with(&waters("SOL", 4)));
        let min = ste("minimal.pdb", &PROTEIN);
        let f = check_solvent(&full, &min);
        assert_eq!(solvent_levels(&f), vec![Level::Info], "{f:?}");
        assert!(f[0].message.contains("4 of the 16 atoms"), "{f:?}");
    }

    #[test]
    fn solvent_desmond_water_left_in_minimal_fails() {
        // Zenodo 4501408's shape: T3P kept, minimal the whole system
        let all = with(&waters("T3P", 5));
        let f = check_solvent(&ste("full.pdb", &all), &ste("minimal.pdb", &all));
        // one failure, and no share warning on top of it
        assert_eq!(solvent_levels(&f), vec![Level::Fail], "{f:?}");
        assert_eq!((f[0].check, f[0].file.as_str()), ("solvent", "minimal.pdb"));
        assert!(f[0].message.contains("T3P (5)"), "{f:?}");
        assert!(!f[0].message.contains("ALA"), "{f:?}");
    }

    #[test]
    fn solvent_every_dropped_name_fails() {
        for name in MINIMAL_WATER
            .iter()
            .chain(MINIMAL_IONS)
            .chain(MINIMAL_LIPIDS)
            .chain(crate::sequence::WATER)
        {
            let min = ste("minimal.pdb", &with(&[("X", name, 9, "")]));
            let f = check_solvent(&ste("full.pdb", &with(&waters("SOL", 9))), &min);
            assert!(
                fails(&f)
                    .iter()
                    .any(|x| x.message.contains(&format!("{name} (1)"))),
                "{name}: {f:?}"
            );
        }
    }

    #[test]
    fn solvent_kept_ions_and_ligands_pass() {
        // a bound Zn2+, Ca2+ and a ligand belong in minimal
        let keep = [
            ("ZN", "ZN", 5, "Zn"),
            ("CA", "CA", 6, "Ca"),
            ("C1", "MOL", 7, "C"),
            ("O1", "MOL", 7, "O"),
        ];
        let full = ste("full.pdb", &with(&[&keep[..], &waters("WAT", 9)].concat()));
        let f = check_solvent(&full, &ste("minimal.pdb", &with(&keep)));
        assert_eq!(solvent_levels(&f), vec![Level::Info], "{f:?}");
    }

    /// The solvent findings for a minimal of the protein plus one atom of
    /// residue `name` (no element, so only the name can fail it), against a
    /// full system with water so the share never warns
    fn solvent_one_residue(name: &'static str) -> Vec<Finding> {
        let min = ste("minimal.pdb", &with(&[("X", name, 9, "")]));
        check_solvent(&ste("full.pdb", &with(&waters("SOL", 9))), &min)
    }

    #[test]
    fn solvent_ions_match_with_case_like_simulation_processing() {
        // stripped by simulation-processing, so a failure when kept
        for name in [
            "Mg2+", "MG", "NA", "Na+", "NA+", "CL", "Cl-", "CL-", "K", "K+",
        ] {
            let f = solvent_one_residue(name);
            assert_eq!(fails(&f).len(), 1, "{name}: {f:?}");
            assert!(f[0].message.contains(&format!("{name} (1)")), "{f:?}");
        }
        // kept by simulation-processing (cpptraj and make_ndx match case)
        for name in ["MG2+", "mg", "na+", "Na", "ZN", "Ca2+"] {
            let f = solvent_one_residue(name);
            assert!(fails(&f).is_empty(), "{name}: {f:?}");
        }
    }

    #[test]
    fn solvent_lipids_match_with_case() {
        assert_eq!(fails(&solvent_one_residue("POPC")).len(), 1);
        assert_eq!(fails(&solvent_one_residue("CHOL")).len(), 1);
        assert!(fails(&solvent_one_residue("popc")).is_empty());
        assert!(fails(&solvent_one_residue("Chol")).is_empty());
    }

    #[test]
    fn solvent_water_names_fail_in_any_case() {
        // water left in minimal is a fault whatever its case or path; OHH and
        // T3H only the GROMACS path strips, and they still fail elsewhere
        for name in [
            "sol", "Wat", "hoh", "T3P", "t3p", "OHH", "T3H", "tip3p", "SPCE",
        ] {
            let f = solvent_one_residue(name);
            assert_eq!(fails(&f).len(), 1, "{name}: {f:?}");
        }
    }

    #[test]
    fn solute_still_lets_minimal_drop_any_case() {
        // the lenient reading is unchanged: minimal dropping these is fine
        for name in ["MG2+", "Mg2+", "mg2+", "popc", "na+", "Cl-", "sol", " OHH "] {
            assert!(dropped_from_minimal(name), "{name}");
        }
        for name in ["MG2+", "popc", "na+", "ZN", "MOL"] {
            assert!(!stripped_from_minimal(name), "{name}");
        }
        assert!(!dropped_from_minimal("ZN") && !dropped_from_minimal("MOL"));
    }

    #[test]
    fn solvent_stripped_names_are_a_subset_of_dropped() {
        for name in MINIMAL_WATER
            .iter()
            .chain(MINIMAL_IONS)
            .chain(MINIMAL_LIPIDS)
            .chain(crate::sequence::WATER)
        {
            assert!(stripped_from_minimal(name), "{name}");
            assert!(dropped_from_minimal(name), "{name}");
        }
    }

    /// The quoted names in a Python list `NAME = [ ... ]` in `text`
    fn python_list(text: &str, name: &str) -> Vec<String> {
        let start = text
            .find(&format!("\n{name} = ["))
            .unwrap_or_else(|| panic!("{name} not found"));
        let body = &text[start..];
        let body = &body[body.find('[').unwrap() + 1..body.find(']').unwrap()];
        body.lines()
            .map(|l| l.split('#').next().unwrap())
            .flat_map(|l| l.split(','))
            .map(|s| s.trim().trim_matches('"').to_string())
            .filter(|s| !s.is_empty())
            .collect()
    }

    #[test]
    #[ignore = "needs a simulation-processing checkout: MDR_SIMPROC_DIR"]
    fn strip_lists_match_simulation_processing() {
        let dir = std::env::var("MDR_SIMPROC_DIR").expect("MDR_SIMPROC_DIR");
        let path = Path::new(&dir).join("python/cpptraj_gmx_traj_manipulation.py");
        let text = fs::read_to_string(&path).expect("read the strip lists");
        let sorted = |v: Vec<String>| {
            let mut v = v;
            v.sort();
            v
        };
        let ours = |l: &[&str]| sorted(l.iter().map(|s| s.to_string()).collect());
        assert_eq!(sorted(python_list(&text, "KNOWN_IONS")), ours(MINIMAL_IONS));
        assert_eq!(
            sorted(python_list(&text, "KNOWN_LIPIDS")),
            ours(MINIMAL_LIPIDS)
        );
        for name in python_list(&text, "KNOWN_WATER") {
            assert!(water_name(&name), "KNOWN_WATER {name} is not water here");
        }
    }

    #[test]
    fn python_list_reads_names_and_skips_comments() {
        let text =
            "x\nKNOWN_IONS = [\n    \"NA\",\n    \"Mg2+\",  # Amber\n    \"Cl-\",\n]\n";
        assert_eq!(python_list(text, "KNOWN_IONS"), vec!["NA", "Mg2+", "Cl-"]);
    }

    #[test]
    fn solvent_water_under_an_unlisted_name_fails() {
        let min = with(&waters("XWT", 2));
        let full = [&min[..], &waters("XWT", 9)].concat();
        let f = check_solvent(&ste("full.pdb", &full), &ste("minimal.pdb", &min));
        assert_eq!(solvent_levels(&f), vec![Level::Fail], "{f:?}");
        assert!(f[0].message.contains("one O and two H"), "{f:?}");
        assert!(f[0].message.contains("XWT (2)"), "{f:?}");
    }

    #[test]
    fn solvent_listed_and_unlisted_water_are_two_failures() {
        let min = with(&[waters("TIP3", 1), waters("XWT", 1)].concat());
        let full = [&min[..], &waters("TIP3", 9)].concat();
        let f = check_solvent(&ste("full.pdb", &full), &ste("minimal.pdb", &min));
        assert_eq!(solvent_levels(&f), vec![Level::Fail, Level::Fail], "{f:?}");
        assert!(f[0].message.contains("TIP3 (1)") && !f[0].message.contains("XWT"));
        assert!(f[1].message.contains("XWT (1)") && !f[1].message.contains("TIP3"));
    }

    #[test]
    fn water_shape_is_one_oxygen_and_two_hydrogens() {
        let res = |e: [&'static str; 3]| -> Vec<Atom> {
            ste(
                "x",
                &[
                    ("A", "R", 1, e[0]),
                    ("B", "R", 1, e[1]),
                    ("C", "R", 1, e[2]),
                ],
            )
            .atoms
        };
        assert!(water_shaped(&res(["O", "H", "H"])));
        assert!(water_shaped(&res(["H", "O", "H"])));
        assert!(water_shaped(&res(["o", "h", "h"])));
        assert!(water_shaped(&res(["O", "D", "D"]))); // heavy water
        assert!(!water_shaped(&res(["C", "O", "H"])));
        assert!(!water_shaped(&res(["O", "O", "H"])));
        assert!(!water_shaped(&res(["", "", ""]))); // .psf: no elements
        // a four-site water (TIP4P's massless site) is not three atoms
        let tip4 = ste(
            "x",
            &[
                ("O", "R", 1, "O"),
                ("H1", "R", 1, "H"),
                ("H2", "R", 1, "H"),
                ("M", "R", 1, ""),
            ],
        );
        assert!(!water_shaped(&tip4.atoms));
    }

    #[test]
    fn solvent_residues_split_like_the_atom_check() {
        // two waters numbered alike but apart are two residues
        let atoms = ste(
            "x",
            &[
                ("O", "XWT", 1, "O"),
                ("H1", "XWT", 1, "H"),
                ("H2", "XWT", 1, "H"),
                ("N", "ALA", 2, "N"),
                ("O", "XWT", 1, "O"),
                ("H1", "XWT", 1, "H"),
                ("H2", "XWT", 1, "H"),
            ],
        )
        .atoms;
        let r = residues(&atoms);
        assert_eq!(r.iter().map(|x| x.len()).collect::<Vec<_>>(), vec![3, 1, 3]);
        assert!(residues(&[]).is_empty());
    }

    #[test]
    fn solvent_nothing_to_strip_is_info() {
        // implicit solvent or vacuum: minimal is full, and rightly so
        let f =
            check_solvent(&ste("full.pdb", &PROTEIN), &ste("minimal.pdb", &PROTEIN));
        assert_eq!(solvent_levels(&f), vec![Level::Info], "{f:?}");
        assert!(f[0].message.contains("nothing to strip"), "{f:?}");
        assert!(f[0].message.contains("4 of its 4 atoms kept"), "{f:?}");
    }

    #[test]
    fn solvent_prestripped_deposit_with_ligand_and_ions_is_info() {
        // DDD / PLAS-20K shape: full arrives stripped, keeps a ligand and a
        // bound Zn2+ (and an MG2+ simulation-processing keeps)
        let keep = [
            ("C1", "MOL", 7, "C"),
            ("O1", "MOL", 7, "O"),
            ("ZN", "ZN", 8, "Zn"),
            ("MG", "MG2+", 9, "Mg"),
        ];
        let all = with(&keep);
        let f = check_solvent(&ste("full.pdb", &all), &ste("minimal.pdb", &all));
        assert_eq!(solvent_levels(&f), vec![Level::Info], "{f:?}");
        assert!(f[0].message.contains("nothing to strip"), "{f:?}");
    }

    #[test]
    fn solvent_full_with_only_unlisted_solvent_is_not_reported() {
        // the cost of not warning on a full with nothing to strip: beads and
        // a lower-case lipid no list names go by unreported
        let mut extra: Vec<A> = (0..6).map(|i| ("W", "W", 10 + i, "")).collect();
        extra.push(("P", "popc", 20, "P"));
        let all = with(&extra);
        let f = check_solvent(&ste("full.pdb", &all), &ste("minimal.pdb", &all));
        assert_eq!(solvent_levels(&f), vec![Level::Info], "{f:?}");
    }

    #[test]
    fn solvent_any_strippable_residue_in_full_arms_the_warning() {
        // one stripped ion, a listed lipid, or one water-shaped residue under
        // an unlisted name each make full "has something to strip"
        let beads: Vec<A> = (0..6).map(|i| ("W", "W", 30 + i, "")).collect();
        let min = with(&beads);
        for strip in [
            vec![("NA", "NA", 40, "Na")],
            vec![("P", "POPC", 40, "P")],
            waters("XWT", 1),
        ] {
            let full = [&min[..], &strip[..]].concat();
            let f = check_solvent(&ste("full.pdb", &full), &ste("minimal.pdb", &min));
            assert_eq!(solvent_levels(&f), vec![Level::Warn], "{strip:?}: {f:?}");
            assert!(
                f[0].message.contains("holds water, ions or lipids"),
                "{f:?}"
            );
        }
    }

    #[test]
    fn solvent_kept_mg2_in_full_does_not_arm_the_warning() {
        // MG2+ is kept by simulation-processing, so it is not "to strip"
        let all = with(&[("MG", "MG2+", 9, "Mg")]);
        let f = check_solvent(&ste("full.pdb", &all), &ste("minimal.pdb", &all));
        assert_eq!(solvent_levels(&f), vec![Level::Info], "{f:?}");
    }

    #[test]
    fn solvent_unlisted_solvent_warns() {
        // a coarse-grained water bead (one atom) no list names, and an
        // unlisted lipid: neither is water-shaped, so only the share shows
        let mut extra: Vec<A> = (0..6).map(|i| ("W", "W", 10 + i, "")).collect();
        extra.push(("P", "XLIP", 20, "P"));
        let min = with(&extra);
        let full = [&min[..], &waters("SOL", 2)].concat();
        let f = check_solvent(&ste("full.pdb", &full), &ste("minimal.pdb", &min));
        assert_eq!(solvent_levels(&f), vec![Level::Warn], "{f:?}");
        assert!(f[0].message.contains("11 of the 17 atoms"), "{f:?}");
    }

    #[test]
    fn solvent_share_warns_only_above_half() {
        let full = ste("full.pdb", &with(&waters("SOL", 2)[..4]));
        let half = check_solvent(&full, &ste("minimal.pdb", &PROTEIN));
        assert_eq!(solvent_levels(&half), vec![Level::Info], "{half:?}");
        let full = ste("full.pdb", &with(&waters("SOL", 1)));
        let more = check_solvent(&full, &ste("minimal.pdb", &PROTEIN));
        assert_eq!(solvent_levels(&more), vec![Level::Warn], "{more:?}");
    }

    #[test]
    fn solvent_empty_full_says_nothing_wrong() {
        let f = check_solvent(&ste("full.pdb", &[]), &ste("minimal.pdb", &[]));
        assert_eq!(solvent_levels(&f), vec![Level::Info], "{f:?}");
    }

    #[test]
    fn solvent_in_run_checks_from_pdb_files() {
        // ATOMS ends in a TIP3 water, cpptraj's 4-letter name from column 17
        let d = tempfile::tempdir().unwrap();
        write_pdb(&d.path().join("full.pdb"), &ATOMS, &XYZ, None, 1);
        write_pdb(&d.path().join("minimal.pdb"), &ATOMS, &XYZ, None, 1);
        let f = run(d.path(), None);
        assert_eq!(levels(&f, Some("solvent")), vec![fail("minimal.pdb")]);
        assert!(
            f.iter()
                .any(|x| x.check == "solvent" && x.message.contains("TIP3 (1)")),
            "{f:?}"
        );
    }

    #[test]
    fn solvent_reads_elements_from_mmcif() {
        let d = tempfile::tempdir().unwrap();
        let min = with(&waters("XWT", 1));
        let full = [&min[..], &waters("XWT", 9)].concat();
        let xyz = |n: usize| vec![[1.0, 2.0, 3.0]; n];
        write_mmcif(&d.path().join("full.mmcif"), &full, &xyz(full.len()));
        write_mmcif(&d.path().join("minimal.mmcif"), &min, &xyz(min.len()));
        let f = check_solvent_files(&find_files(d.path()));
        assert_eq!(solvent_levels(&f), vec![Level::Fail], "{f:?}");
        assert_eq!(f[0].file, "minimal.mmcif");
        assert!(f[0].message.contains("XWT (1)"), "{f:?}");
    }

    #[test]
    fn solvent_leaves_minimal_lipid_alone() {
        // minimal_lipid.* keeps its lipids on purpose
        let d = tempfile::tempdir().unwrap();
        let lipids: Vec<A> = (0..4).map(|i| ("P", "POPC", 5 + i, "P")).collect();
        let full = [&with(&lipids)[..], &waters("SOL", 4)].concat();
        let xyz = |n: usize| vec![[1.0, 2.0, 3.0]; n];
        write_pdb(&d.path().join("full.pdb"), &full, &xyz(full.len()), None, 1);
        write_pdb(&d.path().join("minimal.pdb"), &PROTEIN, &xyz(4), None, 1);
        let ml = with(&lipids);
        write_pdb(
            &d.path().join("minimal_lipid.pdb"),
            &ml,
            &xyz(ml.len()),
            None,
            1,
        );
        let f = run(d.path(), None);
        assert_eq!(levels(&f, Some("solvent")), vec![], "{f:?}");
    }

    /// Real processed folders: MDR_SOLVENT_BAD kept their water in minimal
    /// (Zenodo 4501408's staging deposits before simulation-processing#60),
    /// MDR_SOLVENT_GOOD did not.
    /// MDR_SOLVENT_BAD=<dir>:<dir> MDR_SOLVENT_GOOD=<dir>:<dir>
    ///     cargo test -p mdr-process -- --ignored real_solvent
    #[test]
    #[ignore = "needs MDR_SOLVENT_BAD and MDR_SOLVENT_GOOD folders"]
    fn real_solvent_folders() {
        for d in std::env::var("MDR_SOLVENT_BAD")
            .expect("MDR_SOLVENT_BAD")
            .split(':')
        {
            let f = check_solvent_files(&find_files(Path::new(d)));
            assert!(!fails(&f).is_empty(), "{d}: {f:?}");
        }
        for d in std::env::var("MDR_SOLVENT_GOOD")
            .expect("MDR_SOLVENT_GOOD")
            .split(':')
        {
            let f = check_solvent_files(&find_files(Path::new(d)));
            assert!(!f.is_empty() && fails(&f).is_empty(), "{d}: {f:?}");
        }
    }
}
