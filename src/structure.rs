use std::collections::HashMap;

use nalgebra::Vector3;
use pdbtbx::{Element, ReadOptions, StrictnessLevel, PDB};

use crate::error::DockQError;
use crate::types::ResidueKey;

#[derive(Clone, Debug)]
pub(crate) struct ResidueRecord {
    pub(crate) key: ResidueKey,
    pub(crate) sequence_code: char,
    pub(crate) all_atoms: Vec<Vector3<f64>>,
    pub(crate) atoms_by_name: HashMap<String, Vector3<f64>>,
    pub(crate) sphere_center: Vector3<f64>,
    pub(crate) sphere_radius: f64,
}

#[derive(Clone, Debug)]
pub(crate) struct StructureView {
    pub(crate) chains: HashMap<String, Vec<ResidueRecord>>,
}

impl StructureView {
    pub(crate) fn from_pdb(pdb: &PDB) -> Self {
        let mut chains = HashMap::new();

        for chain in pdb.chains() {
            let mut residues = Vec::new();

            for residue in chain.residues() {
                let residue_name = residue.name().unwrap_or("UNK").trim().to_string();
                let mut atoms_by_name = HashMap::new();
                let mut all_atoms = Vec::new();

                for atom in residue.atoms() {
                    if atom.element() == Some(&Element::H) {
                        continue;
                    }

                    let atom_name = atom.name().trim().to_string();
                    if atoms_by_name.contains_key(&atom_name) {
                        continue;
                    }

                    let (x, y, z) = atom.pos();
                    let position = Vector3::new(x, y, z);
                    atoms_by_name.insert(atom_name, position);
                    all_atoms.push(position);
                }

                if all_atoms.is_empty() {
                    continue;
                }

                let sphere_center = all_atoms
                    .iter()
                    .fold(Vector3::zeros(), |acc, atom| acc + atom)
                    / all_atoms.len() as f64;
                let sphere_radius = all_atoms
                    .iter()
                    .map(|atom| {
                        let diff = atom - sphere_center;
                        diff.dot(&diff).sqrt()
                    })
                    .fold(0.0_f64, f64::max);

                let key = ResidueKey {
                    chain_id: chain.id().to_string(),
                    residue_number: residue.serial_number(),
                    insertion_code: residue.insertion_code().map(|code| code.to_string()),
                    residue_name: residue_name.clone(),
                };

                residues.push(ResidueRecord {
                    sequence_code: residue_to_code(&residue_name),
                    key,
                    all_atoms,
                    atoms_by_name,
                    sphere_center,
                    sphere_radius,
                });
            }

            chains.insert(chain.id().to_string(), residues);
        }

        Self { chains }
    }
}

pub(crate) fn read_structure(path: &str) -> Result<PDB, DockQError> {
    let mut pdb = ReadOptions::default()
        .set_level(StrictnessLevel::Loose)
        .read(path)
        .map_err(|errors| DockQError::StructureRead {
            path: path.to_string(),
            message: errors
                .iter()
                .map(|error| error.to_string())
                .collect::<Vec<String>>()
                .join("; "),
        })?
        .0;
    pdb.remove_atoms_by(|atom| atom.element() == Some(&Element::H));
    pdb.full_sort();
    Ok(pdb)
}

fn residue_to_code(residue_name: &str) -> char {
    match residue_name {
        "ALA" => 'A',
        "ARG" => 'R',
        "ASN" => 'N',
        "ASP" => 'D',
        "CYS" => 'C',
        "GLN" => 'Q',
        "GLU" => 'E',
        "GLY" => 'G',
        "HIS" => 'H',
        "ILE" => 'I',
        "LEU" => 'L',
        "LYS" => 'K',
        "MET" | "MSE" => 'M',
        "PHE" => 'F',
        "PRO" => 'P',
        "SER" => 'S',
        "THR" => 'T',
        "TRP" => 'W',
        "TYR" => 'Y',
        "VAL" => 'V',
        "A" | "DA" => 'A',
        "C" | "DC" => 'C',
        "G" | "DG" => 'G',
        "U" | "DT" | "DU" | "T" => 'T',
        _ => 'X',
    }
}
