//! The standard mmCIF: `full.mmcif` beside `full.pdb`, `minimal.mmcif`
//! beside `minimal.pdb` (MDR-110; plan PLAN-2026-11-03-mmcif-writer.md,
//! Ken's answers 2026-11-03).
//!
//! The same atoms as the pdb beside it, in the same order with the same
//! coordinates, so the trajectories match either file. Added to what a pdb
//! can hold:
//!
//!   - entities: one per polymer (same polymer type, caps and residues = the
//!     same entity, so a homodimer's chains share one), one per ligand
//!     residue name, one for water, one per ion name;
//!   - chains: `auth_asym_id` is the pdb's chain ID, so Mol* colors as
//!     with the pdb; a blank one outside every chain is WAT, ION or HET,
//!     the psf's segments; `label_asym_id` is one per polymer
//!     chain, one per other molecule (residue), one for all water, one per
//!     ion name, as the PDB does;
//!   - the chain table's sequences (`_entity_poly`, `_entity_poly_seq`;
//!     caps included, as the PDB lists them);
//!   - UniProt references (`_struct_ref`, `_struct_ref_seq`);
//!   - ligand identity: name, SMILES, InChIKey (`_pdbx_entity_nonpoly`,
//!     `_pdbx_chem_comp_descriptor`), where the caller knows the residue
//!     name of a ligand;
//!   - the bonds a reader cannot work out from residue names: between two
//!     residues, other than a chain's own backbone (`_struct_conn`:
//!     disulfides, a ligand on the protein, ...). The full bond graph is
//!     the psf's.
//!
//! No simulation metadata. The chains are the splitter's
//! (`sequence::residue_layout`), so the file and md_chain agree.
//!
//! Each file written is read back: the atom count, and every atom's name,
//! residue name and coordinates must be the pdb's, or it is removed.

use anyhow::{Result, anyhow, bail};
use log::{info, warn};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, HashMap},
    fmt::Write as _,
    fs,
    path::Path,
};

use crate::{
    atoms, psf_writer,
    sequence::{self, PolymerType},
    structure_check,
};

/// One UniProt range on a chain: positions in the chain's residues (caps
/// excluded, 1-based) and in the UniProt sequence, as md_polymer_uniprot
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct UniprotRef {
    pub accession: String,
    pub query_start: i32,
    pub query_end: i32,
    pub reference_start: i32,
    pub reference_end: i32,
}

/// A ligand whose residue name in the pdb is known
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct LigandInfo {
    pub resname: String,
    pub name: String,
    pub smiles: Option<String>,
    pub inchikey: Option<String>,
}

/// What the writer needs besides the pdb
#[derive(Debug, Default, Deserialize, Serialize)]
pub struct MmcifInput {
    /// `_entry.id`: the MDR accession, e.g. MDR00105918
    pub entry_id: String,
    /// `_struct.title`
    pub title: String,
    /// UniProt ranges per chain, by the chain's index among the splitter's
    /// chains (missing or empty: none)
    pub references: Vec<Vec<UniprotRef>>,
    pub ligands: Vec<LigandInfo>,
}

/// What a written mmCIF holds
#[derive(Debug, PartialEq)]
pub struct MmcifCounts {
    pub num_atoms: usize,
    pub num_entities: usize,
    pub num_chains: usize,
    pub num_links: usize,
    /// Residues of each non-polymer, non-water residue name: a ligand's
    /// copies (mdrepo-rs#105). Ions included, though their copies share one
    /// asym per ion type. A molecule split over several residues counts once
    /// per residue.
    pub residues_by_comp: BTreeMap<String, usize>,
}

// --------------------------------------------------
/// One ATOM/HETATM record, every column the mmCIF needs
#[derive(Debug, Clone)]
struct Atom {
    hetatm: bool,
    name: String,
    resname: String,
    chain: String,
    resseq: String,
    icode: String,
    xyz: [f64; 3],
    occupancy: f64,
    bfactor: f64,
    element: String,
    charge: Option<i32>,
}

/// The ATOM/HETATM records of a pdb's first model. A coordinate that does
/// not parse is an error (`atoms::read_pdb`): it was read as 0.0 and
/// published, an atom at the origin (mdrepo-rs#89).
#[cfg(test)]
fn read_atoms(text: &str) -> Result<Vec<Atom>> {
    Ok(atoms_of(&atoms::read_pdb(text)?))
}

/// The writer's view of each atom: an element for one written blank
fn atoms_of(structure: &atoms::Structure) -> Vec<Atom> {
    structure
        .atoms
        .iter()
        .map(|a| Atom {
            hetatm: a.hetatm,
            element: psf_writer::element_of(&a.element, &a.name),
            name: a.name.clone(),
            resname: a.resname.clone(),
            chain: a.chain.clone(),
            resseq: a.resseq.clone(),
            icode: a.icode.clone(),
            xyz: a.xyz,
            occupancy: a.occupancy,
            bfactor: a.bfactor,
            charge: a.charge,
        })
        .collect()
}

// --------------------------------------------------
/// A CIF value: `?` for nothing, quoted when it must be
fn cif(value: &str) -> String {
    if value.is_empty() {
        return "?".to_string();
    }
    let lower = value.to_ascii_lowercase();
    // A quote anywhere is quoted too, as the PDB writes "O5'"
    let needs_quote = value
        .chars()
        .any(|c| c.is_whitespace() || c == '\'' || c == '"')
        || value.starts_with(['_', '#', '$', '\'', '"', ';', '[', ']'])
        || ["data_", "loop_", "save_", "global_", "stop_"]
            .iter()
            .any(|w| lower.starts_with(w))
        || value == "?"
        || value == ".";
    if !needs_quote {
        value.to_string()
    } else if !value.contains('\'') {
        format!("'{value}'")
    } else if !value.contains('"') {
        format!("\"{value}\"")
    } else {
        format!("\n;{value}\n;\n")
    }
}

/// `A`, `B`, ..., `Z`, `AA`, `AB`, ...: label_asym_id in order
fn asym_name(mut n: usize) -> String {
    let mut out = vec![];
    loop {
        out.push((b'A' + (n % 26) as u8) as char);
        if n < 26 {
            break;
        }
        n = n / 26 - 1;
    }
    out.iter().rev().collect()
}

/// A loop of rows, columns padded only by a space
fn write_loop(out: &mut String, category: &str, fields: &[&str], rows: &[Vec<String>]) {
    if rows.is_empty() {
        return;
    }
    out.push_str("loop_\n");
    for f in fields {
        let _ = writeln!(out, "_{category}.{f}");
    }
    for row in rows {
        out.push_str(&row.join(" "));
        out.push('\n');
    }
    out.push_str("#\n");
}

/// A category with one row, as `_category.field value` lines
fn write_pairs(out: &mut String, category: &str, pairs: &[(&str, String)]) {
    for (f, v) in pairs {
        let _ = writeln!(out, "_{category}.{f} {v}");
    }
    out.push_str("#\n");
}

const STANDARD_AMINO: &[&str] = &[
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
    "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
];
const STANDARD_DNA: &[&str] = &["DA", "DC", "DG", "DT"];
const STANDARD_RNA: &[&str] = &["A", "C", "G", "U"];

fn standard(code: &str, ptype: PolymerType) -> bool {
    match ptype {
        PolymerType::Protein => STANDARD_AMINO.contains(&code),
        PolymerType::Dna => STANDARD_DNA.contains(&code),
        PolymerType::Rna => STANDARD_RNA.contains(&code),
    }
}

// --------------------------------------------------
/// What each residue becomes in the file
#[derive(Debug, Clone)]
struct ResidueSite {
    entity: usize,
    asym: String,
    /// label_seq_id: 1, 2, ... within a polymer chain; None otherwise
    seq: Option<usize>,
    /// label_comp_id: the chain table's code in a polymer, else the name
    comp: String,
}

enum EntityKind {
    Polymer {
        ptype: PolymerType,
        /// caps included
        monomers: Vec<String>,
        sequence: String,
        chains: Vec<usize>,
    },
    NonPolymer {
        comp: String,
    },
    Water,
}

// --------------------------------------------------
/// The mmCIF text for one pdb's text
pub fn mmcif_text(
    pdb: &str,
    input: &MmcifInput,
    bonds: &[(usize, usize)],
) -> Result<(String, MmcifCounts)> {
    mmcif_text_of(&atoms::read_pdb(pdb)?, input, bonds)
}

/// The mmCIF text for a structure's atoms and box
pub fn mmcif_text_of(
    structure: &atoms::Structure,
    input: &MmcifInput,
    bonds: &[(usize, usize)],
) -> Result<(String, MmcifCounts)> {
    let atoms = atoms_of(structure);
    if atoms.is_empty() {
        bail!("no atoms");
    }
    let (chains, residues) = sequence::residue_layout_of(structure);
    let num_res_atoms: usize = residues.iter().map(|r| r.num_atoms).sum();
    if num_res_atoms != atoms.len() {
        bail!("{} atoms but {num_res_atoms} in residues", atoms.len());
    }

    // ---- Entities, asym ids, label_seq_ids, per residue
    let mut entities: Vec<EntityKind> = vec![];
    let mut polymer_entity: HashMap<(String, Vec<String>), usize> = HashMap::new();
    let mut nonpoly_entity: HashMap<String, usize> = HashMap::new();
    let mut residues_by_comp: BTreeMap<String, usize> = BTreeMap::new();
    let mut water_entity: Option<usize> = None;
    let mut chain_monomers: Vec<Vec<String>> = vec![vec![]; chains.len()];
    for res in &residues {
        if let Some(c) = res.chain {
            chain_monomers[c].push(String::new());
        }
    }
    // The monomers of each chain, caps included, in file order
    for (c, chain) in chains.iter().enumerate() {
        let mut mons = vec![];
        if let Some(cap) = &chain.n_terminal_cap {
            mons.push(cap.clone());
        }
        mons.extend(chain.residues.iter().cloned());
        if let Some(cap) = &chain.c_terminal_cap {
            mons.push(cap.clone());
        }
        if mons.len() != chain_monomers[c].len() {
            bail!(
                "chain {} has {} residues in the file, {} in the chain table",
                c + 1,
                chain_monomers[c].len(),
                mons.len()
            );
        }
        chain_monomers[c] = mons;
    }
    let mut chain_entity = vec![0usize; chains.len()];
    for (c, chain) in chains.iter().enumerate() {
        let key = (chain.polymer_type.to_string(), chain_monomers[c].clone());
        let e = *polymer_entity.entry(key).or_insert_with(|| {
            entities.push(EntityKind::Polymer {
                ptype: chain.polymer_type,
                monomers: chain_monomers[c].clone(),
                sequence: chain.sequence.clone(),
                chains: vec![],
            });
            entities.len() - 1
        });
        if let EntityKind::Polymer { chains: cs, .. } = &mut entities[e] {
            cs.push(c);
        }
        chain_entity[c] = e;
    }

    let mut next_asym = 0usize;
    let mut new_asym = || {
        let a = asym_name(next_asym);
        next_asym += 1;
        a
    };
    let chain_asym: Vec<String> = (0..chains.len()).map(|_| new_asym()).collect();
    let mut water_asym: Option<String> = None;
    let mut ion_asym: HashMap<String, String> = HashMap::new();
    let mut seq_in_chain = vec![0usize; chains.len()];
    let mut sites: Vec<ResidueSite> = vec![];
    let mut asym_entity: BTreeMap<String, usize> = BTreeMap::new();
    for (c, a) in chain_asym.iter().enumerate() {
        asym_entity.insert(a.clone(), chain_entity[c]);
    }
    for res in &residues {
        let first = &atoms[res.first_atom];
        let site = if let Some(c) = res.chain {
            seq_in_chain[c] += 1;
            let n = seq_in_chain[c];
            ResidueSite {
                entity: chain_entity[c],
                asym: chain_asym[c].clone(),
                seq: Some(n),
                comp: chain_monomers[c][n - 1].clone(),
            }
        } else if res.water {
            let e = *water_entity.get_or_insert_with(|| {
                entities.push(EntityKind::Water);
                entities.len() - 1
            });
            let a = water_asym.get_or_insert_with(&mut new_asym).clone();
            asym_entity.insert(a.clone(), e);
            ResidueSite {
                entity: e,
                asym: a,
                seq: None,
                comp: "HOH".to_string(),
            }
        } else {
            let comp = first.resname.clone();
            *residues_by_comp.entry(comp.clone()).or_default() += 1;
            let e = *nonpoly_entity.entry(comp.clone()).or_insert_with(|| {
                entities.push(EntityKind::NonPolymer { comp: comp.clone() });
                entities.len() - 1
            });
            let a = if res.ion {
                ion_asym
                    .entry(comp.clone())
                    .or_insert_with(&mut new_asym)
                    .clone()
            } else {
                new_asym()
            };
            asym_entity.insert(a.clone(), e);
            ResidueSite {
                entity: e,
                asym: a,
                seq: None,
                comp,
            }
        };
        sites.push(site);
    }
    // Residue of each atom
    let mut atom_res = vec![0usize; atoms.len()];
    for (r, res) in residues.iter().enumerate() {
        for slot in &mut atom_res[res.first_atom..res.first_atom + res.num_atoms] {
            *slot = r;
        }
    }

    // auth_asym_id: the pdb's chain ID. Blank on a chain (a file left as
    // written): the chain's label. Blank outside every chain: WAT, ION or
    // HET, the psf's segments for the same atoms (Ken, 2026-11-03), so a
    // membrane is not hundreds of chains
    let auth_asym = |r: usize| -> String {
        let a = &atoms[residues[r].first_atom];
        if !a.chain.is_empty() {
            a.chain.clone()
        } else if residues[r].chain.is_some() {
            sites[r].asym.clone()
        } else if residues[r].water {
            "WAT".to_string()
        } else if residues[r].ion {
            "ION".to_string()
        } else {
            "HET".to_string()
        }
    };
    let ligand_of: HashMap<&str, &LigandInfo> = input
        .ligands
        .iter()
        .map(|l| (l.resname.as_str(), l))
        .collect();

    // ---- Write
    let mut out = String::new();
    let entry = if input.entry_id.is_empty() {
        "MDREPO"
    } else {
        input.entry_id.as_str()
    };
    let _ = writeln!(out, "data_{}", entry.replace(char::is_whitespace, "_"));
    out.push_str("#\n");
    write_pairs(&mut out, "entry", &[("id", cif(entry))]);
    write_pairs(
        &mut out,
        "struct",
        &[("entry_id", cif(entry)), ("title", cif(&input.title))],
    );
    // GROMACS writes CRYST1 1.000 1.000 1.000 for no box: not a box
    // (`sequence::MIN_CELL_EDGE`'s reasoning), so no _cell
    if let Some((len, ang)) = structure
        .cell
        .filter(|(len, _)| len.iter().all(|&l| l >= 10.0))
    {
        write_pairs(
            &mut out,
            "cell",
            &[
                ("entry_id", cif(entry)),
                ("length_a", format!("{:.3}", len[0])),
                ("length_b", format!("{:.3}", len[1])),
                ("length_c", format!("{:.3}", len[2])),
                ("angle_alpha", format!("{:.2}", ang[0])),
                ("angle_beta", format!("{:.2}", ang[1])),
                ("angle_gamma", format!("{:.2}", ang[2])),
            ],
        );
        write_pairs(
            &mut out,
            "symmetry",
            &[
                ("entry_id", cif(entry)),
                ("space_group_name_H-M", cif("P 1")),
            ],
        );
    }

    // _entity
    let mut molecules = vec![0usize; entities.len()];
    for e in asym_entity.values() {
        molecules[*e] += 1;
    }
    let rows: Vec<Vec<String>> = entities
        .iter()
        .enumerate()
        .map(|(i, e)| {
            let (kind, desc) = match e {
                EntityKind::Polymer { .. } => ("polymer", "?".to_string()),
                EntityKind::NonPolymer { comp } => (
                    "non-polymer",
                    ligand_of
                        .get(comp.as_str())
                        .map(|l| cif(&l.name))
                        .unwrap_or_else(|| cif(comp)),
                ),
                EntityKind::Water => ("water", "water".to_string()),
            };
            vec![
                (i + 1).to_string(),
                kind.to_string(),
                desc,
                molecules[i].to_string(),
            ]
        })
        .collect();
    write_loop(
        &mut out,
        "entity",
        &["id", "type", "pdbx_description", "pdbx_number_of_molecules"],
        &rows,
    );

    // _entity_poly, _entity_poly_seq
    let mut poly_rows = vec![];
    let mut seq_rows = vec![];
    for (i, e) in entities.iter().enumerate() {
        if let EntityKind::Polymer {
            ptype,
            monomers,
            sequence,
            chains: cs,
        } = e
        {
            let kind = match ptype {
                PolymerType::Protein => "polypeptide(L)",
                PolymerType::Dna => "polydeoxyribonucleotide",
                PolymerType::Rna => "polyribonucleotide",
            };
            let nonstd = monomers.iter().any(|m| !standard(m, *ptype));
            // One letter per residue (the chain table's); a cap or a
            // non-standard residue as (CODE), as RCSB writes it
            let chain0 = &chains[cs[0]];
            let mut code = String::new();
            let mut can = String::new();
            if let Some(cap) = &chain0.n_terminal_cap {
                let _ = write!(code, "({cap})");
            }
            for (res, letter) in chain0.residues.iter().zip(sequence.chars()) {
                if standard(res, *ptype) {
                    code.push(letter);
                } else {
                    let _ = write!(code, "({res})");
                }
                can.push(letter);
            }
            if let Some(cap) = &chain0.c_terminal_cap {
                let _ = write!(code, "({cap})");
            }
            let strands: Vec<String> = cs
                .iter()
                .map(|&c| {
                    let r = residues
                        .iter()
                        .position(|x| x.chain == Some(c))
                        .unwrap_or(0);
                    auth_asym(r)
                })
                .collect();
            poly_rows.push(vec![
                (i + 1).to_string(),
                cif(kind),
                if nonstd { "yes" } else { "no" }.to_string(),
                cif(&code),
                cif(&can),
                cif(&strands.join(",")),
            ]);
            for (n, m) in monomers.iter().enumerate() {
                seq_rows.push(vec![
                    (i + 1).to_string(),
                    (n + 1).to_string(),
                    cif(m),
                    "n".into(),
                ]);
            }
        }
    }
    write_loop(
        &mut out,
        "entity_poly",
        &[
            "entity_id",
            "type",
            "nstd_monomer",
            "pdbx_seq_one_letter_code",
            "pdbx_seq_one_letter_code_can",
            "pdbx_strand_id",
        ],
        &poly_rows,
    );
    write_loop(
        &mut out,
        "entity_poly_seq",
        &["entity_id", "num", "mon_id", "hetero"],
        &seq_rows,
    );

    // _pdbx_entity_nonpoly
    let rows: Vec<Vec<String>> = entities
        .iter()
        .enumerate()
        .filter_map(|(i, e)| match e {
            EntityKind::NonPolymer { comp } => Some(vec![
                (i + 1).to_string(),
                ligand_of
                    .get(comp.as_str())
                    .map(|l| cif(&l.name))
                    .unwrap_or_else(|| cif(comp)),
                cif(comp),
            ]),
            EntityKind::Water => {
                Some(vec![(i + 1).to_string(), "water".into(), "HOH".into()])
            }
            _ => None,
        })
        .collect();
    write_loop(
        &mut out,
        "pdbx_entity_nonpoly",
        &["entity_id", "name", "comp_id"],
        &rows,
    );

    // _struct_asym
    let rows: Vec<Vec<String>> = asym_entity
        .iter()
        .map(|(a, e)| vec![cif(a), "N".into(), (e + 1).to_string()])
        .collect();
    let mut rows = rows;
    rows.sort_by_key(|r| (r[0].len(), r[0].clone()));
    write_loop(
        &mut out,
        "struct_asym",
        &["id", "pdbx_blank_PDB_chainid_flag", "entity_id"],
        &rows,
    );

    // _chem_comp: every label_comp_id
    let mut comps: BTreeMap<String, String> = BTreeMap::new();
    for (r, site) in sites.iter().enumerate() {
        let kind = match residues[r].chain.map(|c| chains[c].polymer_type) {
            Some(PolymerType::Protein) => "'L-peptide linking'",
            Some(PolymerType::Dna) => "'DNA linking'",
            Some(PolymerType::Rna) => "'RNA linking'",
            None => "non-polymer",
        };
        comps
            .entry(site.comp.clone())
            .or_insert_with(|| kind.to_string());
    }
    let rows: Vec<Vec<String>> = comps
        .iter()
        .map(|(c, kind)| {
            let name = ligand_of
                .get(c.as_str())
                .map(|l| cif(&l.name))
                .unwrap_or_else(|| "?".into());
            vec![cif(c), kind.clone(), name]
        })
        .collect();
    write_loop(&mut out, "chem_comp", &["id", "type", "name"], &rows);

    // _pdbx_chem_comp_descriptor: the ligands' SMILES and InChIKey
    let mut rows = vec![];
    for l in &input.ligands {
        if !comps.contains_key(&l.resname) {
            continue;
        }
        if let Some(s) = &l.smiles {
            rows.push(vec![
                cif(&l.resname),
                "SMILES".into(),
                "MDRepo".into(),
                cif(s),
            ]);
        }
        if let Some(k) = &l.inchikey {
            rows.push(vec![
                cif(&l.resname),
                "InChIKey".into(),
                "MDRepo".into(),
                cif(k),
            ]);
        }
    }
    write_loop(
        &mut out,
        "pdbx_chem_comp_descriptor",
        &["comp_id", "type", "program", "descriptor"],
        &rows,
    );

    // _struct_ref, _struct_ref_seq: per entity from its first chain, per chain
    let mut ref_rows = vec![];
    let mut seq_rows = vec![];
    let mut ref_id: HashMap<(usize, String), usize> = HashMap::new();
    for (c, refs) in input.references.iter().enumerate().take(chains.len()) {
        let n_cap = usize::from(chains[c].n_terminal_cap.is_some());
        let r0 = residues
            .iter()
            .position(|x| x.chain == Some(c))
            .unwrap_or(0);
        let chain_res: Vec<usize> = (0..residues.len())
            .filter(|&r| residues[r].chain == Some(c))
            .collect();
        for u in refs {
            let key = (chain_entity[c], u.accession.clone());
            let id = *ref_id.entry(key).or_insert_with(|| {
                ref_rows.push(vec![
                    (ref_rows.len() + 1).to_string(),
                    "UNP".into(),
                    cif(&u.accession),
                    cif(&u.accession),
                    (chain_entity[c] + 1).to_string(),
                ]);
                ref_rows.len()
            });
            let beg = u.query_start.max(1) as usize + n_cap;
            let end = u.query_end.max(1) as usize + n_cap;
            let auth = |seq: usize| {
                chain_res
                    .get(seq - 1)
                    .map(|&r| atoms[residues[r].first_atom].resseq.clone())
                    .unwrap_or_default()
            };
            seq_rows.push(vec![
                (seq_rows.len() + 1).to_string(),
                id.to_string(),
                cif(&auth_asym(r0)),
                beg.to_string(),
                end.to_string(),
                u.reference_start.to_string(),
                u.reference_end.to_string(),
                cif(&auth(beg)),
                cif(&auth(end)),
            ]);
        }
    }
    write_loop(
        &mut out,
        "struct_ref",
        &["id", "db_name", "db_code", "pdbx_db_accession", "entity_id"],
        &ref_rows,
    );
    write_loop(
        &mut out,
        "struct_ref_seq",
        &[
            "align_id",
            "ref_id",
            "pdbx_strand_id",
            "seq_align_beg",
            "seq_align_end",
            "db_align_beg",
            "db_align_end",
            "pdbx_auth_seq_align_beg",
            "pdbx_auth_seq_align_end",
        ],
        &seq_rows,
    );

    // _struct_conn: bonds between residues, not a chain's own backbone
    let backbone = |a: usize, b: usize| -> bool {
        let (ra, rb) = (atom_res[a], atom_res[b]);
        let (Some(ca), Some(cb)) = (residues[ra].chain, residues[rb].chain) else {
            return false;
        };
        if ca != cb || ra.abs_diff(rb) != 1 {
            return false;
        }
        let names = [atoms[a].name.as_str(), atoms[b].name.as_str()];
        matches!(names, ["C", "N"] | ["N", "C"] | ["O3'", "P"] | ["P", "O3'"] | ["O3*", "P"] | ["P", "O3*"])
            // a cap's own link to its residue
            || chains[ca].n_terminal_cap.is_some() || chains[ca].c_terminal_cap.is_some()
    };
    let mut conn_rows = vec![];
    let mut kinds: Vec<&str> = vec![];
    for &(i, j) in bonds {
        if i >= atoms.len() || j >= atoms.len() || atom_res[i] == atom_res[j] {
            continue;
        }
        let (ri, rj) = (atom_res[i], atom_res[j]);
        if residues[ri].water || residues[rj].water || backbone(i, j) {
            continue;
        }
        let kind = if atoms[i].name == "SG" && atoms[j].name == "SG" {
            "disulf"
        } else {
            "covale"
        };
        if !kinds.contains(&kind) {
            kinds.push(kind);
        }
        let ptnr = |a: usize, r: usize| -> Vec<String> {
            vec![
                cif(&sites[r].asym),
                cif(&sites[r].comp),
                sites[r]
                    .seq
                    .map(|n| n.to_string())
                    .unwrap_or_else(|| ".".into()),
                cif(&atoms[a].name),
                cif(&auth_asym(r)),
                cif(&atoms[a].resseq),
            ]
        };
        let mut row = vec![format!("{kind}{}", conn_rows.len() + 1), kind.to_string()];
        row.extend(ptnr(i, ri));
        row.extend(ptnr(j, rj));
        conn_rows.push(row);
    }
    write_loop(
        &mut out,
        "struct_conn",
        &[
            "id",
            "conn_type_id",
            "ptnr1_label_asym_id",
            "ptnr1_label_comp_id",
            "ptnr1_label_seq_id",
            "ptnr1_label_atom_id",
            "ptnr1_auth_asym_id",
            "ptnr1_auth_seq_id",
            "ptnr2_label_asym_id",
            "ptnr2_label_comp_id",
            "ptnr2_label_seq_id",
            "ptnr2_label_atom_id",
            "ptnr2_auth_asym_id",
            "ptnr2_auth_seq_id",
        ],
        &conn_rows,
    );
    let rows: Vec<Vec<String>> = kinds.iter().map(|k| vec![k.to_string()]).collect();
    write_loop(&mut out, "struct_conn_type", &["id"], &rows);

    // _atom_site
    out.push_str("loop_\n");
    for f in [
        "group_PDB",
        "id",
        "type_symbol",
        "label_atom_id",
        "label_alt_id",
        "label_comp_id",
        "label_asym_id",
        "label_entity_id",
        "label_seq_id",
        "pdbx_PDB_ins_code",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
        "occupancy",
        "B_iso_or_equiv",
        "pdbx_formal_charge",
        "auth_seq_id",
        "auth_comp_id",
        "auth_asym_id",
        "auth_atom_id",
        "pdbx_PDB_model_num",
    ] {
        let _ = writeln!(out, "_atom_site.{f}");
    }
    for (k, a) in atoms.iter().enumerate() {
        let r = atom_res[k];
        let s = &sites[r];
        let _ = writeln!(
            out,
            "{} {} {} {} . {} {} {} {} {} {:.3} {:.3} {:.3} {:.2} {:.2} {} {} {} {} {} 1",
            if a.hetatm { "HETATM" } else { "ATOM" },
            k + 1,
            cif(if a.element.is_empty() {
                "X"
            } else {
                &a.element
            }),
            cif(&a.name),
            cif(&s.comp),
            cif(&s.asym),
            s.entity + 1,
            s.seq.map(|n| n.to_string()).unwrap_or_else(|| ".".into()),
            if a.icode.is_empty() {
                "?".to_string()
            } else {
                cif(&a.icode)
            },
            a.xyz[0],
            a.xyz[1],
            a.xyz[2],
            a.occupancy,
            a.bfactor,
            a.charge
                .map(|c| c.to_string())
                .unwrap_or_else(|| "?".into()),
            cif(&a.resseq),
            cif(&a.resname),
            cif(&auth_asym(r)),
            cif(&a.name),
        );
    }
    out.push_str("#\n");

    let counts = MmcifCounts {
        num_atoms: atoms.len(),
        num_entities: entities.len(),
        num_chains: asym_entity.len(),
        num_links: conn_rows.len(),
        residues_by_comp,
    };
    Ok((out, counts))
}

// --------------------------------------------------
/// Read an mmCIF this module wrote back: each atom's name, residue name
/// (auth) and coordinates, from `_atom_site`
fn read_back(text: &str) -> Result<Vec<(String, String, [f64; 3])>> {
    let mut fields: Vec<&str> = vec![];
    let mut in_loop = false;
    let mut out = vec![];
    for line in text.lines() {
        if line.starts_with("_atom_site.") {
            in_loop = true;
            fields.push(&line["_atom_site.".len()..]);
            continue;
        }
        if !in_loop || fields.is_empty() {
            continue;
        }
        if line.starts_with('#') || line.starts_with("loop_") || line.starts_with('_') {
            break;
        }
        let vals = split_cif(line);
        if vals.len() != fields.len() {
            bail!(
                "_atom_site row with {} values, {} fields: {line}",
                vals.len(),
                fields.len()
            );
        }
        let get = |f: &str| -> Result<&str> {
            let i = fields
                .iter()
                .position(|x| *x == f)
                .ok_or_else(|| anyhow!("no {f}"))?;
            Ok(vals[i].as_str())
        };
        let xyz = [
            get("Cartn_x")?.parse::<f64>()?,
            get("Cartn_y")?.parse::<f64>()?,
            get("Cartn_z")?.parse::<f64>()?,
        ];
        out.push((
            get("auth_atom_id")?.to_string(),
            get("auth_comp_id")?.to_string(),
            xyz,
        ));
    }
    Ok(out)
}

/// Split one CIF data line into values, honouring '...' and "..." quotes
fn split_cif(line: &str) -> Vec<String> {
    let mut vals = vec![];
    let chars: Vec<char> = line.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        if chars[i].is_whitespace() {
            i += 1;
            continue;
        }
        if chars[i] == '\'' || chars[i] == '"' {
            let q = chars[i];
            let mut j = i + 1;
            // a closing quote is one followed by whitespace or the end
            while j < chars.len()
                && !(chars[j] == q
                    && (j + 1 == chars.len() || chars[j + 1].is_whitespace()))
            {
                j += 1;
            }
            vals.push(chars[i + 1..j.min(chars.len())].iter().collect());
            i = j + 1;
        } else {
            let mut j = i;
            while j < chars.len() && !chars[j].is_whitespace() {
                j += 1;
            }
            vals.push(chars[i..j].iter().collect());
            i = j;
        }
    }
    vals
}

/// Write `path` from a structure and check it reads back as its atoms; a
/// file that does not is removed
fn write_checked(
    path: &Path,
    structure: &atoms::Structure,
    input: &MmcifInput,
    bonds: &[(usize, usize)],
) -> Result<MmcifCounts> {
    let (text, counts) = mmcif_text_of(structure, input, bonds)?;
    let atoms = &structure.atoms;
    fs::write(path, &text)?;
    let back = read_back(&fs::read_to_string(path)?);
    let ok = match &back {
        Ok(back) => {
            back.len() == atoms.len()
                && back.iter().zip(atoms).all(|((n, r, xyz), a)| {
                    *n == a.name
                        && *r == a.resname
                        && (0..3).all(|k| (xyz[k] - a.xyz[k]).abs() < 0.0006)
                })
        }
        Err(_) => false,
    };
    if !ok {
        let _ = fs::remove_file(path);
        bail!(
            "{} did not read back as the structure's {} atoms ({})",
            path.display(),
            atoms.len(),
            back.map(|b| format!("{} read", b.len()))
                .unwrap_or_else(|e| e.to_string())
        );
    }
    Ok(counts)
}

// --------------------------------------------------
/// Write `full_mmcif` and `min_mmcif` from the two pdbs. `bonds_tsv` is
/// extract_bonds.py's full.pdb bonds (two 1-based serials per line), as for
/// the psf; None writes no `_struct_conn`. A minimal atom's bonds are its
/// full.pdb atom's (`psf_writer::find_in_full`).
pub fn write_mmcifs(
    full_pdb: &Path,
    min_pdb: &Path,
    bonds_tsv: Option<&Path>,
    full_mmcif: &Path,
    min_mmcif: &Path,
    input: &MmcifInput,
) -> Result<(MmcifCounts, MmcifCounts)> {
    let atoms = MmcifAtoms::from_pdbs(full_pdb, min_pdb)?;
    write_mmcif_pair(&atoms, bonds_tsv, full_mmcif, min_mmcif, input)
}

/// Write `full_mmcif` and `min_mmcif` from `atoms`; `bonds_tsv` as for
/// [`write_mmcifs`]. Both files are written or neither.
pub fn write_mmcif_pair(
    atoms: &MmcifAtoms,
    bonds_tsv: Option<&Path>,
    full_mmcif: &Path,
    min_mmcif: &Path,
    input: &MmcifInput,
) -> Result<(MmcifCounts, MmcifCounts)> {
    let bonds = match bonds_tsv {
        Some(p) => {
            psf_writer::read_bonds(&fs::read_to_string(p)?, atoms.full.atoms.len())?
        }
        None => vec![],
    };
    let min_bonds = if bonds.is_empty() {
        vec![]
    } else {
        let in_full = atoms.min_in_full()?;
        let to_min: HashMap<usize, usize> =
            in_full.iter().enumerate().map(|(m, &f)| (f, m)).collect();
        bonds
            .iter()
            .filter_map(|&(i, j)| Some((*to_min.get(&i)?, *to_min.get(&j)?)))
            .collect()
    };
    let full = write_checked(full_mmcif, &atoms.full, input, &bonds)?;
    let min = match write_checked(min_mmcif, &atoms.min, input, &min_bonds) {
        Ok(c) => c,
        Err(e) => {
            let _ = fs::remove_file(full_mmcif);
            return Err(e);
        }
    };
    Ok((full, min))
}

// --------------------------------------------------
/// Coordinates from a .xtc and from a pdb written from the same frame
/// agree to within half an XTC step (0.005 A at the usual precision of
/// 1000) plus the pdb's own rounding (0.0005 A)
pub const TABLE_PDB_TOLERANCE: f64 = 0.006;

/// Where an mmCIF pair's atoms came from
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AtomSource {
    /// full.pdb and minimal.pdb
    Pdb,
    /// full/minimal.atoms.tsv with frame 1 of full/minimal.xtc
    /// (mdrepo-rs#141 part 2)
    Table,
}

/// The atoms an mmCIF pair is written from
#[derive(Debug)]
pub struct MmcifAtoms {
    pub full: atoms::Structure,
    pub min: atoms::Structure,
    pub source: AtomSource,
    /// Each minimal atom's 0-based index in `full`, when the source says
    /// it (the table's full_index); else found when needed
    in_full: Option<Vec<usize>>,
    /// Each atom's 1-based molecule (the tables' `molecule` column), full
    /// then minimal, when the source says it: what a pdb's TER blocks
    /// tell the psf's segment rule (`psf_writer`)
    pub molecules: Option<(Vec<usize>, Vec<usize>)>,
}

impl MmcifAtoms {
    /// From full.pdb and minimal.pdb. A pdb whose coordinates do not fit its
    /// columns is an error (mdrepo-rs#141): gmx prints a value too wide for
    /// its field as the wider number, the columns run together, and every
    /// 8-column read would be a number, the wrong one. So `for_dir` takes
    /// the tables and frame 1 for it, as for any pdb it cannot read.
    pub fn from_pdbs(full_pdb: &Path, min_pdb: &Path) -> Result<MmcifAtoms> {
        let read = |p: &Path| -> Result<atoms::Structure> {
            let text = fs::read_to_string(p)?;
            let name = p.file_name().unwrap_or_default().to_string_lossy();
            if let Some(why) = structure_check::unfit_coordinates(&name, &text) {
                bail!("{why}");
            }
            atoms::read_pdb(&text).map_err(|e| anyhow!("{}: {e}", p.display()))
        };
        Ok(MmcifAtoms {
            full: read(full_pdb)?,
            min: read(min_pdb)?,
            source: AtomSource::Pdb,
            in_full: None,
            molecules: None,
        })
    }

    /// From full.atoms.tsv and minimal.atoms.tsv in `dir`, with frame 1 of
    /// full.xtc and minimal.xtc there. The chains are lettered by the chain
    /// rule, as `process::label_chains` letters the pdbs: both or neither,
    /// so the two files' chains agree.
    pub fn from_tables(dir: &Path) -> Result<MmcifAtoms> {
        let read = |prefix: &str| -> Result<(atoms::Structure, atoms::Table)> {
            let tsv = dir.join(format!("{prefix}.atoms.tsv"));
            let table = atoms::read_table(&fs::read_to_string(&tsv)?)
                .map_err(|e| anyhow!("{}: {e}", tsv.display()))?;
            let frame = atoms::first_frame(&dir.join(format!("{prefix}.xtc")))?;
            let structure = atoms::from_table(&table, &frame)
                .map_err(|e| anyhow!("{prefix}: {e}"))?;
            Ok((structure, table))
        };
        let (mut full, full_table) = read("full")?;
        let (mut min, min_table) = read("minimal")?;
        let molecule = |t: &atoms::Table| -> Vec<usize> {
            t.rows.iter().map(|r| r.molecule).collect()
        };
        let molecules = Some((molecule(&full_table), molecule(&min_table)));
        let in_full: Vec<usize> =
            min_table.rows.iter().map(|r| r.full_index - 1).collect();
        if let Some(&bad) = in_full.iter().find(|&&f| f >= full.atoms.len()) {
            bail!(
                "minimal.atoms.tsv names full atom {} of {}",
                bad + 1,
                full.atoms.len()
            );
        }
        let (mut f2, mut m2) = (full.clone(), min.clone());
        sequence::letter_chains(&mut f2);
        sequence::letter_chains(&mut m2);
        let key = |s: &atoms::Structure| -> Vec<(String, Vec<String>)> {
            sequence::chains_of(s)
                .into_iter()
                .map(|c| (c.label, c.residues))
                .collect()
        };
        if key(&f2) == key(&m2) {
            (full, min) = (f2, m2);
        } else {
            warn!(
                "mmCIF: the tables' chains differ between full and minimal; chain IDs left as read"
            );
        }
        Ok(MmcifAtoms {
            full,
            min,
            source: AtomSource::Table,
            in_full: Some(in_full),
            molecules,
        })
    }

    /// The atoms for the mmCIF pair of a processed trajectory in `dir`:
    /// from the tables (`from_tables`) when they are there, can be read,
    /// and agree with the pdbs ([`agree`]), with the pdbs' chain IDs and
    /// coordinates (0.001 A, where frame 1 of an .xtc has 0.01 A); else
    /// from the pdbs. When the pdbs cannot be read (a coordinate too wide
    /// for its columns), the tables alone, with frame 1's coordinates.
    /// Returns the atoms and, when the tables were there but not used, why.
    pub fn for_dir(
        dir: &Path,
        full_pdb: &Path,
        min_pdb: &Path,
    ) -> Result<(MmcifAtoms, Option<String>)> {
        let has_tables = ["full.atoms.tsv", "minimal.atoms.tsv"]
            .iter()
            .all(|f| dir.join(f).is_file());
        let pdbs = MmcifAtoms::from_pdbs(full_pdb, min_pdb);
        if !has_tables {
            return Ok((pdbs?, None));
        }
        let tables = match MmcifAtoms::from_tables(dir) {
            Ok(t) => t,
            Err(e) => {
                let why = format!("the atom tables could not be read: {e}");
                return Ok((pdbs.map_err(|p| anyhow!("{p}; {why}"))?, Some(why)));
            }
        };
        match pdbs {
            Err(e) => {
                info!("mmCIF from the atom tables; the pdbs could not be read: {e}");
                Ok((tables, None))
            }
            Ok(pdbs) => match agree(&tables.full, &pdbs.full)
                .map_err(|e| format!("full: {e}"))
                .and_then(|()| {
                    agree(&tables.min, &pdbs.min).map_err(|e| format!("minimal: {e}"))
                }) {
                Ok(()) => {
                    // The chains are the pdbs': in an import,
                    // process::label_chains_in set them from these tables
                    // (a ligand outside the chains keeping the pdb's ID),
                    // and md_chain agrees. For a simulation imported
                    // before, they are what its md_chain was read from.
                    //
                    // So are the coordinates (Ken, 2026-12-16): an .xtc
                    // keeps 0.01 A steps, and the pdbs often 0.001 A
                    // (minimal is written from cpptraj's fitted frame, full
                    // sometimes from a finer source), so frame 1 would
                    // round every atom by up to 0.005 A. They agree
                    // within TABLE_PDB_TOLERANCE; frame 1 is used only
                    // when the pdbs cannot be read.
                    let mut tables = tables;
                    for (t, p) in
                        [(&mut tables.full, &pdbs.full), (&mut tables.min, &pdbs.min)]
                    {
                        for (a, b) in t.atoms.iter_mut().zip(&p.atoms) {
                            a.chain.clone_from(&b.chain);
                            a.xyz = b.xyz;
                        }
                    }
                    Ok((tables, None))
                }
                Err(e) => Ok((
                    pdbs,
                    Some(format!("the atom tables disagree with the pdbs: {e}")),
                )),
            },
        }
    }

    /// Each minimal atom's 0-based index in `full`
    pub fn min_in_full(&self) -> Result<Vec<usize>> {
        if let Some(v) = &self.in_full {
            return Ok(v.clone());
        }
        let names = |s: &atoms::Structure| -> Vec<(String, String)> {
            s.atoms
                .iter()
                .map(|a| (a.name.clone(), a.resname.clone()))
                .collect()
        };
        psf_writer::find_names_in_full(&names(&self.min), &names(&self.full))
            .map_err(|e| anyhow!("minimal: {e}"))
    }
}

/// Does a structure from a table describe the same atoms as the pdb
/// written from the same frame? The same count and order; each name and
/// residue name the same, or cut to what the pdb's columns hold; the same
/// residue number, or the same past the pdb's wrap at 10,000, and
/// insertion code; the coordinates within [`TABLE_PDB_TOLERANCE`]. The
/// first difference, if any.
///
/// The residue numbers are checked so that the tables and full.pdb
/// describe the same residues: before simulation-processing#86 a .tpr's
/// table was numbered from 1 where full.pdb has the submitted structure's
/// numbers (ASP 598).
pub fn agree(table: &atoms::Structure, pdb: &atoms::Structure) -> Result<(), String> {
    if table.atoms.len() != pdb.atoms.len() {
        return Err(format!(
            "{} atoms in the table, {} in the pdb",
            table.atoms.len(),
            pdb.atoms.len()
        ));
    }
    // A pdb holds 4 characters of an atom name and 4 or 5 of a residue name
    let cut = |long: &str, short: &str| {
        long == short
            || (!short.is_empty() && long.starts_with(short) && short.len() >= 4)
    };
    for (i, (t, p)) in table.atoms.iter().zip(&pdb.atoms).enumerate() {
        if !cut(&t.name, &p.name) || !cut(&t.resname, &p.resname) {
            return Err(format!(
                "atom {}: {} {} in the table, {} {} in the pdb",
                i + 1,
                t.resname,
                t.name,
                p.resname,
                p.name
            ));
        }
        if t.resnum.rem_euclid(10_000) != p.resnum.rem_euclid(10_000)
            || t.icode != p.icode
        {
            return Err(format!(
                "atom {}: residue {}{} in the table, {}{} in the pdb",
                i + 1,
                t.resnum,
                t.icode,
                p.resnum,
                p.icode
            ));
        }
        if (0..3).any(|k| (t.xyz[k] - p.xyz[k]).abs() > TABLE_PDB_TOLERANCE) {
            return Err(format!(
                "atom {}: at {:?} in the trajectory, {:?} in the pdb",
                i + 1,
                t.xyz,
                p.xyz
            ));
        }
    }
    Ok(())
}

// --------------------------------------------------
#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    fn atom(
        serial: usize,
        name: &str,
        res: &str,
        chain: char,
        num: i32,
        el: &str,
        x: f64,
    ) -> String {
        format!(
            "ATOM  {serial:>5} {name:<4} {res:>3} {chain}{num:>4}    {x:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {el:>2}\n",
            0.0, 0.0
        )
    }

    /// Two identical chains (a homodimer, blank IDs) with a Cys each,
    /// a ligand, and two waters both numbered 1
    pub(crate) fn dimer() -> String {
        let mut s =
            "CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1           1\n"
                .to_string();
        let mut n = 0;
        for (c, x0) in [(' ', 0.0), (' ', 100.0)] {
            for (i, res) in ["ALA", "CYS", "GLY"].iter().enumerate() {
                for (name, dx) in [("N", 0.0), ("CA", 1.2), ("C", 2.47)] {
                    n += 1;
                    s += &atom(
                        n,
                        name,
                        res,
                        c,
                        i as i32 + 1,
                        &name[..1],
                        x0 + 3.8 * i as f64 + dx,
                    );
                }
                if *res == "CYS" {
                    n += 1;
                    s += &atom(
                        n,
                        "SG",
                        res,
                        c,
                        i as i32 + 1,
                        "S",
                        x0 + 3.8 * i as f64 + 0.5,
                    );
                }
            }
            s += "TER\n";
        }
        n += 1;
        s += &atom(n, "C1", "LIG", ' ', 9, "C", 300.0);
        n += 1;
        s += &atom(n, "O1", "LIG", ' ', 9, "O", 301.2);
        for x in [400.0, 410.0] {
            n += 1;
            s += &atom(n, "O", "HOH", ' ', 1, "O", x);
        }
        s + "END\n"
    }

    #[test]
    fn cif_values_are_quoted_when_they_must_be() {
        assert_eq!(cif("CA"), "CA");
        assert_eq!(cif(""), "?");
        assert_eq!(cif("O5'"), "\"O5'\"");
        assert_eq!(cif("P 1"), "'P 1'");
        assert_eq!(cif("_x"), "'_x'");
        assert_eq!(cif("data_x"), "'data_x'");
        assert_eq!(split_cif("A 'P 1' \"O5'\" x"), ["A", "P 1", "O5'", "x"]);
    }

    #[test]
    fn asym_names_run_on_after_z() {
        assert_eq!(asym_name(0), "A");
        assert_eq!(asym_name(25), "Z");
        assert_eq!(asym_name(26), "AA");
        assert_eq!(asym_name(27), "AB");
        assert_eq!(asym_name(26 + 26 * 26), "AAA");
    }

    #[test]
    fn a_homodimer_is_one_entity_and_links_skip_the_backbone() {
        let pdb = dimer();
        let input = MmcifInput {
            entry_id: "MDR00000001".into(),
            ligands: vec![LigandInfo {
                resname: "LIG".into(),
                name: "a ligand".into(),
                smiles: Some("CO".into()),
                inchikey: Some("OKKJLVBELUTLKV-UHFFFAOYSA-N".into()),
            }],
            references: vec![vec![UniprotRef {
                accession: "P12345".into(),
                query_start: 1,
                query_end: 3,
                reference_start: 10,
                reference_end: 12,
            }]],
            ..Default::default()
        };
        // atoms: chain 1 = 0..10 (SG at 6), chain 2 = 10..20 (SG at 16),
        // the ligand 20-21
        let bonds = vec![(2, 3), (6, 16), (20, 21)];
        let (text, counts) = mmcif_text(&pdb, &input, &bonds).unwrap();
        // polymer, ligand, water
        assert_eq!(counts.num_entities, 3);
        // two chains, the ligand, the water
        assert_eq!(counts.num_chains, 4);
        // only the disulfide: C-N is backbone, the ligand's bond is inside
        // its residue
        assert_eq!(counts.num_links, 1);
        assert!(
            text.contains("disulf1 disulf A CYS 2 SG A 2 B CYS 2 SG B 2"),
            "{}",
            &text[text.find("_struct_conn.ptnr2_auth_seq_id").unwrap_or(0)..][..200]
        );
        assert!(text.contains("_cell.length_a 50.000"));
        assert!(text.contains("1 polymer ? 2"));
        assert!(text.contains("LIG SMILES MDRepo CO"));
        assert!(text.contains("1 1 A 1 3 10 12 1 3"));
        let back = read_back(&text).unwrap();
        assert_eq!(back.len(), 24);
        assert_eq!(back[6].0, "SG");
        // the ligand and the water, blank in the pdb: HET and WAT
        assert!(
            text.lines()
                .any(|l| l.starts_with("ATOM 21 ") && l.contains(" HET "))
        );
        assert!(
            text.lines()
                .any(|l| l.starts_with("ATOM 23 ") && l.contains(" WAT "))
        );
    }

    #[test]
    fn ligand_copies_are_counted_per_residue_name() {
        // The dimer's one LIG, two more copies of it, and two sodium ions;
        // the polymer and the waters are not counted
        let mut pdb = dimer().replace("END\n", "");
        let mut n = 24;
        for num in [10, 11] {
            for (name, el, dx) in [("C1", "C", 0.0), ("O1", "O", 1.2)] {
                n += 1;
                pdb +=
                    &atom(n, name, "LIG", ' ', num, el, 300.0 + 10.0 * num as f64 + dx);
            }
        }
        for num in [20, 21] {
            n += 1;
            pdb += &atom(n, "NA", "NA", ' ', num, "NA", 500.0 + 10.0 * num as f64);
        }
        pdb += "END\n";

        let (_, counts) = mmcif_text(&pdb, &MmcifInput::default(), &[]).unwrap();
        assert_eq!(
            counts.residues_by_comp,
            BTreeMap::from([("LIG".to_string(), 3), ("NA".to_string(), 2)])
        );
    }

    #[test]
    fn a_placeholder_box_is_no_cell() {
        let pdb = dimer()
            .replace("   50.000   50.000   50.000", "    1.000    1.000    1.000");
        let (text, _) = mmcif_text(&pdb, &MmcifInput::default(), &[]).unwrap();
        assert!(!text.contains("_cell."));
        assert!(text.starts_with("data_MDREPO\n"));
    }

    /// `dimer()` with the z field of each line in `lines` (0-based, line 0
    /// is CRYST1) set to `z`
    fn dimer_with_z(lines: &[usize], z: &str) -> String {
        dimer()
            .lines()
            .enumerate()
            .map(|(i, l)| {
                let mut l = l.to_string();
                if lines.contains(&i) {
                    l.replace_range(46..54, &format!("{z:>8}"));
                }
                l + "\n"
            })
            .collect()
    }

    fn text_err(pdb: &str) -> String {
        mmcif_text(pdb, &MmcifInput::default(), &[])
            .unwrap_err()
            .to_string()
    }

    #[test]
    fn an_overflowed_coordinate_writes_no_mmcif() {
        // mdrepo-rs#89: read as 0.0 and published at the origin before
        let e = text_err(&dimer_with_z(&[2], "********"));
        assert!(
            e.starts_with("line 3: columns 47-54: an overflowed coordinate"),
            "{e}"
        );
    }

    #[test]
    fn read_atoms_itself_rejects_a_bad_coordinate() {
        // mmcif_text also stops at sequence::residue_layout, so this pins
        // the mmCIF reader's own rule: never a 0.0 in place of a coordinate
        for z in ["********", "12.3ab", ""] {
            let e = read_atoms(&dimer_with_z(&[2], z)).unwrap_err().to_string();
            assert!(e.starts_with("line 3: columns 47-54: "), "{z:?}: {e}");
        }
        assert_eq!(read_atoms(&dimer()).unwrap().len(), 24);
    }

    #[test]
    fn a_malformed_coordinate_writes_no_mmcif() {
        for junk in ["12.3ab", "", "1.2.3"] {
            let e = text_err(&dimer_with_z(&[2], junk));
            assert!(e.starts_with("line 3: columns 47-54: "), "{junk:?}: {e}");
        }
    }

    #[test]
    fn the_line_from_issue_89_writes_no_mmcif() {
        let pdb = "ATOM     66  B     B    66       9.827 740.753********  1.00  \
                   0.00           B  \nEND\n";
        assert!(text_err(pdb).contains("an overflowed coordinate"));
    }

    #[test]
    fn coordinates_at_the_edge_of_the_field_still_write() {
        for z in ["9999.999", "-999.999"] {
            let (text, _) =
                mmcif_text(&dimer_with_z(&[2], z), &MmcifInput::default(), &[])
                    .unwrap();
            assert!(text.contains(z), "{z}");
        }
    }

    /// write_mmcifs on the given full and minimal pdb texts in a temp dir;
    /// the result and whether each mmCIF is on disk afterwards
    fn write_pair(full: &str, min: &str) -> (Result<()>, bool, bool) {
        let dir = tempfile::tempdir().unwrap();
        let (fp, mp) = (dir.path().join("full.pdb"), dir.path().join("minimal.pdb"));
        fs::write(&fp, full).unwrap();
        fs::write(&mp, min).unwrap();
        let (fc, mc) = (
            dir.path().join("full.mmcif"),
            dir.path().join("minimal.mmcif"),
        );
        let r =
            write_mmcifs(&fp, &mp, None, &fc, &mc, &MmcifInput::default()).map(|_| ());
        (r, fc.exists(), mc.exists())
    }

    #[test]
    fn a_bad_coordinate_in_full_leaves_neither_file() {
        let (r, f, m) = write_pair(&dimer_with_z(&[2], "********"), &dimer());
        let e = r.unwrap_err().to_string();
        assert!(e.starts_with("full.pdb: 1 of"), "{e}");
        assert!(e.contains("line 3: columns 47-54 hold \"********\""), "{e}");
        assert!(!f && !m);
    }

    #[test]
    fn a_bad_coordinate_in_minimal_removes_the_full_one_too() {
        let (r, f, m) = write_pair(&dimer(), &dimer_with_z(&[2], "********"));
        let e = r.unwrap_err().to_string();
        assert!(e.starts_with("minimal.pdb: 1 of"), "{e}");
        assert!(e.contains("does not fit the PDB format"), "{e}");
        assert!(!f && !m, "full.mmcif must go when minimal.mmcif fails");
    }

    #[test]
    fn a_clean_pair_still_writes_both() {
        let (r, f, m) = write_pair(&dimer(), &dimer());
        r.unwrap();
        assert!(f && m);
    }

    #[test]
    fn the_pair_is_written_and_read_back() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let full = dir.path().join("full.pdb");
        let min = dir.path().join("minimal.pdb");
        fs::write(&full, dimer())?;
        // minimal: no water
        fs::write(
            &min,
            dimer()
                .lines()
                .filter(|l| !l.contains("HOH"))
                .collect::<Vec<_>>()
                .join("\n"),
        )?;
        let (f, m) = write_mmcifs(
            &full,
            &min,
            None,
            &dir.path().join("full.mmcif"),
            &dir.path().join("minimal.mmcif"),
            &MmcifInput::default(),
        )?;
        assert_eq!((f.num_atoms, m.num_atoms), (24, 22));
        assert!(dir.path().join("minimal.mmcif").is_file());
        Ok(())
    }

    #[test]
    fn a_pdb_and_its_atom_list_give_the_same_text() {
        let pdb = dimer();
        let input = MmcifInput {
            entry_id: "MDR00000001".into(),
            ..Default::default()
        };
        let structure = atoms::read_pdb(&pdb).unwrap();
        let (a, ca) = mmcif_text(&pdb, &input, &[(0, 3)]).unwrap();
        let (b, cb) = mmcif_text_of(&structure, &input, &[(0, 3)]).unwrap();
        assert_eq!(a, b);
        assert_eq!(ca, cb);
    }

    #[test]
    fn an_atom_list_holds_what_a_pdb_cannot() {
        // #141: a five-letter ligand code (the CCD's A1CIU), a long atom
        // name, a residue number past 9,999 and a coordinate past 9,999 A
        // reach the mmCIF from an atom list
        let mut structure = atoms::read_pdb(&dimer()).unwrap();
        for a in structure.atoms.iter_mut().filter(|a| a.resname == "LIG") {
            a.resname = "A1CIU".into();
            a.resseq = "12345".into();
            a.resnum = 12345;
        }
        structure.atoms[20].name = "C1234".into();
        structure.atoms[20].xyz[0] = -12345.678;
        let (text, counts) =
            mmcif_text_of(&structure, &MmcifInput::default(), &[]).unwrap();
        assert_eq!(counts.residues_by_comp.get("A1CIU"), Some(&1));
        let back = read_back(&text).unwrap();
        assert_eq!(back.len(), 24);
        assert_eq!(back[20].0, "C1234");
        assert_eq!(back[20].1, "A1CIU");
        assert!((back[20].2[0] + 12345.678).abs() < 1e-9);
        assert!(text.contains(" 12345 "), "auth_seq_id");

        // and the written file is checked against the list, not a pdb
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("full.mmcif");
        let c = write_checked(&path, &structure, &MmcifInput::default(), &[]).unwrap();
        assert_eq!(c, counts);
    }

    // ---- the atom source (mdrepo-rs#141 part 2)

    use crate::atoms::testing::{table_text, write_xtc};

    /// dimer() without its waters: what minimal.pdb holds
    pub(crate) fn dimer_min() -> String {
        dimer()
            .lines()
            .filter(|l| !l.contains("HOH"))
            .map(|l| format!("{l}\n"))
            .collect()
    }

    /// A processed trajectory's folder: full.pdb and minimal.pdb, and with
    /// `tables` the atom tables and one-frame .xtc files made from the same
    /// atoms (the pdbs' chain IDs left out, as the topology has none)
    pub(crate) fn processed(full: &str, min: &str, tables: bool) -> tempfile::TempDir {
        let dir = tempfile::tempdir().unwrap();
        fs::write(dir.path().join("full.pdb"), full).unwrap();
        fs::write(dir.path().join("minimal.pdb"), min).unwrap();
        if tables {
            let f = atoms::read_pdb(&dimer()).unwrap();
            let m = atoms::read_pdb(&dimer_min()).unwrap();
            let names = |s: &atoms::Structure| -> Vec<(String, String)> {
                s.atoms
                    .iter()
                    .map(|a| (a.name.clone(), a.resname.clone()))
                    .collect()
            };
            let in_full =
                psf_writer::find_names_in_full(&names(&m), &names(&f)).unwrap();
            for (prefix, s, idx) in [
                ("full", &f, (0..f.atoms.len()).collect::<Vec<_>>()),
                ("minimal", &m, in_full),
            ] {
                let rows: Vec<_> = s
                    .atoms
                    .iter()
                    .zip(&idx)
                    .map(|(a, &i)| {
                        (
                            a.name.as_str(),
                            a.resname.as_str(),
                            a.resnum,
                            "",
                            a.element.as_str(),
                            0,
                            i + 1,
                        )
                    })
                    .collect();
                fs::write(
                    dir.path().join(format!("{prefix}.atoms.tsv")),
                    table_text(&rows),
                )
                .unwrap();
                let xyz: Vec<[f64; 3]> = s.atoms.iter().map(|a| a.xyz).collect();
                write_xtc(
                    &dir.path().join(format!("{prefix}.xtc")),
                    &xyz,
                    [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]],
                );
            }
        }
        dir
    }

    fn for_dir(dir: &Path) -> Result<(MmcifAtoms, Option<String>)> {
        MmcifAtoms::for_dir(dir, &dir.join("full.pdb"), &dir.join("minimal.pdb"))
    }

    /// The pdb text with its chains lettered, as process::label_chains
    /// leaves full.pdb before the mmCIF is written
    fn lettered(pdb: &str) -> String {
        match sequence::assign_chain_ids(pdb).unwrap() {
            sequence::Labeled::Done { text, .. } => text,
            _ => pdb.to_string(),
        }
    }

    #[test]
    fn without_tables_the_pdbs() {
        let dir = processed(&dimer(), &dimer_min(), false);
        let (atoms, why) = for_dir(dir.path()).unwrap();
        assert_eq!((atoms.source, why), (AtomSource::Pdb, None));
        assert_eq!((atoms.full.atoms.len(), atoms.min.atoms.len()), (24, 22));
    }

    #[test]
    fn tables_that_agree_with_the_pdbs_are_used_and_write_the_same_mmcif() {
        let (full, min) = (lettered(&dimer()), lettered(&dimer_min()));
        let dir = processed(&full, &min, true);
        let (atoms, why) = for_dir(dir.path()).unwrap();
        assert_eq!((atoms.source, why), (AtomSource::Table, None));
        // the table's chains were blank: lettered by the chain rule
        assert_eq!(atoms.full.atoms[0].chain, "A");
        assert_eq!(atoms.full.atoms[10].chain, "B");
        assert_eq!(atoms.min_in_full().unwrap(), (0..22).collect::<Vec<_>>());

        // the disulfide between the two Cys SG atoms (7 and 17, 1-based)
        let bonds = dir.path().join("bonds.tsv");
        fs::write(&bonds, "7\t17\n1\t2\n").unwrap();
        let input = MmcifInput {
            entry_id: "MDR00000001".into(),
            ..Default::default()
        };
        let out = |name: &str| dir.path().join(name);
        let from_table = write_mmcif_pair(
            &atoms,
            Some(&bonds),
            &out("t.full"),
            &out("t.min"),
            &input,
        )
        .unwrap();
        let from_pdb = write_mmcifs(
            &out("full.pdb"),
            &out("minimal.pdb"),
            Some(&bonds),
            &out("p.full"),
            &out("p.min"),
            &input,
        )
        .unwrap();
        assert_eq!(from_table, from_pdb);
        assert_eq!(from_table.0.num_links, 1);
        for (t, p) in [("t.full", "p.full"), ("t.min", "p.min")] {
            assert_eq!(
                fs::read_to_string(out(t)).unwrap(),
                fs::read_to_string(out(p)).unwrap(),
                "{t}"
            );
        }
    }

    #[test]
    fn tables_that_disagree_are_not_used() {
        let dir = processed(&dimer(), &dimer_min(), true);
        let tsv = dir.path().join("full.atoms.tsv");
        let text = fs::read_to_string(&tsv)
            .unwrap()
            .replacen("\tSG\t", "\tSX\t", 1);
        fs::write(&tsv, text).unwrap();
        let (atoms, why) = for_dir(dir.path()).unwrap();
        assert_eq!(atoms.source, AtomSource::Pdb);
        let why = why.unwrap();
        assert!(
            why.contains("disagree") && why.contains("full: atom 7: CYS SX"),
            "{why}"
        );
    }

    #[test]
    fn tables_with_too_few_atoms_are_not_used() {
        let dir = processed(&dimer(), &dimer_min(), true);
        let short: String = dimer()
            .lines()
            .filter(|l| !l.contains(" O1 "))
            .map(|l| format!("{l}\n"))
            .collect();
        fs::write(dir.path().join("full.pdb"), short).unwrap();
        let (atoms, why) = for_dir(dir.path()).unwrap();
        assert_eq!(atoms.source, AtomSource::Pdb);
        assert!(
            why.unwrap()
                .contains("24 atoms in the table, 23 in the pdb")
        );
    }

    #[test]
    fn unreadable_tables_fall_back_to_the_pdbs() {
        let dir = processed(&dimer(), &dimer_min(), true);
        fs::write(dir.path().join("minimal.atoms.tsv"), "junk\n").unwrap();
        let (atoms, why) = for_dir(dir.path()).unwrap();
        assert_eq!(atoms.source, AtomSource::Pdb);
        assert!(why.unwrap().contains("could not be read"));

        let dir = processed(&dimer(), &dimer_min(), true);
        fs::remove_file(dir.path().join("minimal.xtc")).unwrap();
        let (atoms, why) = for_dir(dir.path()).unwrap();
        assert_eq!(atoms.source, AtomSource::Pdb);
        assert!(why.unwrap().contains("minimal.xtc"));
    }

    #[test]
    fn one_table_only_is_no_tables() {
        let dir = processed(&dimer(), &dimer_min(), true);
        fs::remove_file(dir.path().join("minimal.atoms.tsv")).unwrap();
        let (atoms, why) = for_dir(dir.path()).unwrap();
        assert_eq!((atoms.source, why), (AtomSource::Pdb, None));
    }

    #[test]
    fn an_overflowed_pdb_leaves_the_tables() {
        // #141's reason: full.pdb cannot hold a coordinate; the tables can
        let dir = processed(&dimer_with_z(&[2], "********"), &dimer_min(), true);
        let (atoms, why) = for_dir(dir.path()).unwrap();
        assert_eq!((atoms.source, why), (AtomSource::Table, None));
        assert_eq!(atoms.full.atoms.len(), 24);
        // with no readable pdb, the coordinates are frame 1's
        let want = atoms::read_pdb(&dimer()).unwrap().atoms[1].xyz;
        for (got, want) in atoms.full.atoms[1].xyz.iter().zip(want) {
            assert!((got - want).abs() < 0.006, "{got} vs {want}");
        }
    }

    /// `pdb` with line 3's coordinates as gmx writes ones too wide for
    /// the columns: run together, no asterisks
    pub(crate) fn run_together(pdb: &str) -> String {
        pdb.lines()
            .enumerate()
            .map(|(i, l)| {
                let mut l = l.to_string();
                if i == 2 {
                    l.replace_range(30..54, "10508.68010503.81110496.881");
                }
                l + "\n"
            })
            .collect()
    }

    #[test]
    fn a_run_together_pdb_leaves_the_tables() {
        // gmx writes no asterisks: the wider numbers run together, and each
        // 8-column read is a number. Before, from_pdbs read them, the tables
        // disagreed, and for_dir took the PDB's wrong coordinates.
        let full = run_together(&dimer());
        assert!(atoms::read_pdb(&full).is_ok(), "the plain reader takes it");
        let dir = processed(&full, &dimer_min(), true);
        let (atoms, why) = for_dir(dir.path()).unwrap();
        assert_eq!((atoms.source, why), (AtomSource::Table, None));
        let want = atoms::read_pdb(&dimer()).unwrap().atoms[1].xyz;
        for (got, want) in atoms.full.atoms[1].xyz.iter().zip(want) {
            assert!((got - want).abs() < 0.006, "{got} vs {want}");
        }
        // and the pair is written from them
        let input = MmcifInput::default();
        let (fc, mc) = (dir.path().join("f.mmcif"), dir.path().join("m.mmcif"));
        write_mmcif_pair(&atoms, None, &fc, &mc, &input).unwrap();
        assert!(!fs::read_to_string(&fc).unwrap().contains("10508.68"));
    }

    #[test]
    fn tables_that_agree_take_the_pdbs_finer_coordinates() {
        // An .xtc keeps 0.01 A steps; the pdb's 0.003 is kept, so the
        // mmCIF pair is the one the pdbs give (Ken, 2026-12-16)
        let (full, min) = (
            lettered(&dimer_with_z(&[1, 2], "0.003")),
            lettered(&dimer_min()),
        );
        let dir = processed(&full, &min, true);
        // frame 1 says 0.000 for both
        let frame = MmcifAtoms::from_tables(dir.path()).unwrap();
        assert_eq!(
            (frame.full.atoms[0].xyz[2], frame.full.atoms[1].xyz[2]),
            (0.0, 0.0)
        );

        let (atoms, why) = for_dir(dir.path()).unwrap();
        assert_eq!((atoms.source, why), (AtomSource::Table, None));
        assert_eq!(
            (atoms.full.atoms[0].xyz[2], atoms.full.atoms[1].xyz[2]),
            (0.003, 0.003)
        );

        let input = MmcifInput {
            entry_id: "MDR00000001".into(),
            ..Default::default()
        };
        let out = |name: &str| dir.path().join(name);
        write_mmcif_pair(&atoms, None, &out("t.full"), &out("t.min"), &input).unwrap();
        write_mmcifs(
            &out("full.pdb"),
            &out("minimal.pdb"),
            None,
            &out("p.full"),
            &out("p.min"),
            &input,
        )
        .unwrap();
        for (t, p) in [("t.full", "p.full"), ("t.min", "p.min")] {
            assert_eq!(
                fs::read_to_string(out(t)).unwrap(),
                fs::read_to_string(out(p)).unwrap()
            );
        }
        assert!(
            fs::read_to_string(out("t.full"))
                .unwrap()
                .contains(" 0.003 ")
        );
    }

    #[test]
    fn no_pdbs_and_no_tables_is_an_error() {
        let dir = processed(&dimer_with_z(&[2], "********"), &dimer_min(), true);
        fs::write(dir.path().join("full.atoms.tsv"), "junk\n").unwrap();
        let e = for_dir(dir.path()).unwrap_err().to_string();
        assert!(
            e.contains("columns 47-54") && e.contains("could not be read"),
            "{e}"
        );
    }

    #[test]
    fn a_minimal_atom_outside_full_is_refused() {
        let dir = processed(&dimer(), &dimer_min(), true);
        let tsv = dir.path().join("minimal.atoms.tsv");
        let text = fs::read_to_string(&tsv).unwrap();
        let last = text.lines().last().unwrap().to_string();
        let mut f: Vec<&str> = last.split('\t').collect();
        f[1] = "99";
        fs::write(&tsv, text.replace(&last, &f.join("\t"))).unwrap();
        let e = MmcifAtoms::from_tables(dir.path()).unwrap_err().to_string();
        assert_eq!(e, "minimal.atoms.tsv names full atom 99 of 24");
    }

    fn one_atom(name: &str, resname: &str, x: f64) -> atoms::Structure {
        atoms::Structure {
            atoms: vec![atoms::Atom {
                hetatm: false,
                name: name.into(),
                resname: resname.into(),
                chain: String::new(),
                resseq: "1".into(),
                resnum: 1,
                icode: String::new(),
                xyz: [x, 0.0, 0.0],
                occupancy: 1.0,
                bfactor: 0.0,
                element: String::new(),
                charge: None,
            }],
            cell: None,
        }
    }

    #[test]
    fn names_cut_to_the_pdb_s_columns_agree() {
        let ok = |t: (&str, &str), p: (&str, &str)| {
            agree(&one_atom(t.0, t.1, 0.0), &one_atom(p.0, p.1, 0.0)).is_ok()
        };
        assert!(ok(("CA", "ALA"), ("CA", "ALA")));
        assert!(ok(("C1234", "LIG"), ("C123", "LIG")));
        assert!(ok(("C1", "A1CIUX"), ("C1", "A1CIU")));
        assert!(!ok(("CA", "ALA"), ("CB", "ALA")));
        assert!(
            !ok(("C12", "LIG"), ("C1", "LIG")),
            "a short name is not a cut one"
        );
        assert!(
            !ok(("C1", "LIG"), ("C1", "")),
            "an empty name is not a cut one"
        );
    }

    #[test]
    fn residue_numbers_agree_past_the_pdb_s_wrap() {
        let with = |t: i32, p: i32, ti: &str, pi: &str| {
            let (mut a, mut b) =
                (one_atom("CA", "ALA", 0.0), one_atom("CA", "ALA", 0.0));
            a.atoms[0].resnum = t;
            a.atoms[0].icode = ti.into();
            b.atoms[0].resnum = p;
            b.atoms[0].icode = pi.into();
            agree(&a, &b)
        };
        assert!(with(5, 5, "", "").is_ok());
        assert!(with(10_000, 0, "", "").is_ok());
        assert!(with(12_345, 2_345, "", "").is_ok());
        assert!(with(5, 5, "A", "A").is_ok());
        let e = with(1, 598, "", "").unwrap_err();
        assert_eq!(e, "atom 1: residue 1 in the table, 598 in the pdb");
        assert!(with(5, 5, "A", "").is_err());
    }

    #[test]
    fn the_pdbs_chains_are_kept_when_the_tables_agree() {
        // pdb2gmx's chain G in the table; full.pdb blank, lettered A
        let (full, min) = (lettered(&dimer()), lettered(&dimer_min()));
        let dir = processed(&full, &min, true);
        for prefix in ["full", "minimal"] {
            let tsv = dir.path().join(format!("{prefix}.atoms.tsv"));
            let text: String = fs::read_to_string(&tsv)
                .unwrap()
                .lines()
                .map(|l| {
                    let mut f: Vec<&str> = l.split('\t').collect();
                    if f.len() == 14 && f[0] != "index" {
                        f[7] = "G";
                    }
                    f.join("\t") + "\n"
                })
                .collect();
            fs::write(&tsv, text).unwrap();
        }
        let (atoms, _) = for_dir(dir.path()).unwrap();
        assert_eq!(atoms.source, AtomSource::Table);
        assert_eq!(atoms.full.atoms[0].chain, "A");
        assert_eq!(atoms.full.atoms[10].chain, "B");
        assert_eq!(atoms.min.atoms[10].chain, "B");

        // without a readable pdb, the table's own chains and the rule:
        // two chains both G are lettered A and B
        fs::write(dir.path().join("full.pdb"), dimer_with_z(&[2], "********")).unwrap();
        let (atoms, _) = for_dir(dir.path()).unwrap();
        assert_eq!(atoms.source, AtomSource::Table);
        assert_eq!(
            (
                atoms.full.atoms[0].chain.as_str(),
                atoms.full.atoms[10].chain.as_str()
            ),
            ("A", "B")
        );
    }

    #[test]
    fn coordinates_agree_within_half_an_xtc_step() {
        let at = |x| agree(&one_atom("CA", "ALA", x), &one_atom("CA", "ALA", 0.0));
        assert!(at(0.0055).is_ok());
        assert!(at(-0.006).is_ok());
        let e = at(0.0065).unwrap_err();
        assert!(e.starts_with("atom 1: at [0.0065"), "{e}");
    }
}
