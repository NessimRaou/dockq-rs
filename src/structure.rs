use std::{
    collections::HashMap,
    fs,
    io::{BufReader, Cursor},
    path::Path,
};

use nalgebra::Vector3;
use pdbtbx::{Element, Format, ReadOptions, StrictnessLevel, PDB};

use crate::error::DockQError;
use crate::types::{DockQMode, ResidueKey};

#[derive(Clone, Debug)]
pub(crate) struct AtomRecord {
    pub(crate) name: String,
    pub(crate) element: Option<Element>,
    pub(crate) position: Vector3<f64>,
}

#[derive(Clone, Debug)]
pub(crate) struct ResidueRecord {
    pub(crate) key: ResidueKey,
    pub(crate) sequence_code: char,
    pub(crate) all_atoms: Vec<Vector3<f64>>,
    pub(crate) atom_records: Vec<AtomRecord>,
    pub(crate) atoms_by_name: HashMap<String, Vector3<f64>>,
    pub(crate) representative_atom: Option<Vector3<f64>>,
    pub(crate) sphere_center: Vector3<f64>,
    pub(crate) sphere_radius: f64,
    pub(crate) is_het: bool,
}

#[derive(Clone, Debug)]
pub(crate) struct StructureView {
    pub(crate) chains: HashMap<String, Vec<ResidueRecord>>,
}

impl StructureView {
    pub(crate) fn from_pdb(pdb: &PDB) -> Self {
        Self::from_records(pdb, true)
    }

    /// The structure as DockQ scores it in `mode`: HETATM records (waters, ions, ligands, modified residues stored as HETATM) are
    /// read in the small-molecule mode only, as in the official DockQ (`load_PDB(..., parse_hetatms=small_molecule)`).
    pub(crate) fn for_dockq(pdb: &PDB, mode: DockQMode) -> Self {
        Self::from_records(pdb, matches!(mode, DockQMode::SmallMolecule))
    }

    fn from_records(pdb: &PDB, read_hetatm: bool) -> Self {
        let mut chains = HashMap::new();

        for chain in pdb.chains() {
            let mut residues = Vec::new();

            for residue in chain.residues() {
                let residue_name = residue.name().unwrap_or("UNK").trim().to_string();
                let mut atoms_by_name = HashMap::new();
                let mut all_atoms = Vec::new();
                let mut atom_records = Vec::new();
                let mut is_het = false;

                for atom in residue.atoms() {
                    if atom.element() == Some(&Element::H) || (atom.hetero() && !read_hetatm) {
                        continue;
                    }
                    if atom.hetero() {
                        is_het = true;
                    }

                    let atom_name = atom.name().trim().to_string();
                    if atoms_by_name.contains_key(&atom_name) {
                        continue;
                    }

                    let (x, y, z) = atom.pos();
                    let position = Vector3::new(x, y, z);
                    atoms_by_name.insert(atom_name, position);
                    all_atoms.push(position);
                    atom_records.push(AtomRecord {
                        name: atom.name().trim().to_string(),
                        element: atom.element().copied(),
                        position,
                    });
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
                let representative_atom = atoms_by_name
                    .get("CB")
                    .or_else(|| atoms_by_name.get("CA"))
                    .copied();

                residues.push(ResidueRecord {
                    sequence_code: residue_to_code(&residue_name),
                    key,
                    all_atoms,
                    atom_records,
                    atoms_by_name,
                    representative_atom,
                    sphere_center,
                    sphere_radius,
                    is_het,
                });
            }

            chains.insert(chain.id().to_string(), residues);
        }

        Self { chains }
    }
}

pub(crate) fn read_structure_with_mode(path: &str, mode: DockQMode) -> Result<PDB, DockQError> {
    let mut options = ReadOptions::default();
    options.set_level(StrictnessLevel::Loose);
    let mut pdb = if matches!(mode, DockQMode::SmallMolecule) && is_mmcif_path(path) {
        let contents = fs::read_to_string(path).map_err(|error| DockQError::StructureRead {
            path: path.to_string(),
            message: error.to_string(),
        })?;
        let normalized = normalize_mmcif_chain_ids(&contents);
        options.set_format(Format::Mmcif);
        options
            .read_raw(BufReader::new(Cursor::new(normalized.into_bytes())))
            .map_err(|errors| DockQError::StructureRead {
                path: path.to_string(),
                message: errors
                    .iter()
                    .map(|error| error.to_string())
                    .collect::<Vec<String>>()
                    .join("; "),
            })?
            .0
    } else {
        options
            .read(path)
            .map_err(|errors| DockQError::StructureRead {
                path: path.to_string(),
                message: errors
                    .iter()
                    .map(|error| error.to_string())
                    .collect::<Vec<String>>()
                    .join("; "),
            })?
            .0
    };
    pdb.remove_atoms_by(|atom| atom.element() == Some(&Element::H));
    pdb.full_sort();
    Ok(pdb)
}

fn is_mmcif_path(path: &str) -> bool {
    matches!(
        Path::new(path).extension().and_then(|ext| ext.to_str()),
        Some("cif") | Some("mmcif")
    )
}

fn normalize_mmcif_chain_ids(contents: &str) -> String {
    let mut normalized = Vec::new();
    let lines: Vec<&str> = contents.lines().collect();
    let mut index = 0;

    while index < lines.len() {
        let line = lines[index];
        if line.trim() != "loop_" {
            normalized.push(line.to_string());
            index += 1;
            continue;
        }

        normalized.push(line.to_string());
        index += 1;

        let mut headers = Vec::new();
        while index < lines.len() && lines[index].trim_start().starts_with("_") {
            headers.push(lines[index].trim().to_string());
            normalized.push(lines[index].to_string());
            index += 1;
        }

        let label_index = headers.iter().position(|header| header == "_atom_site.label_asym_id");
        let auth_index = headers.iter().position(|header| header == "_atom_site.auth_asym_id");
        if label_index.is_none() || auth_index.is_none() {
            continue;
        }
        let label_index = label_index.unwrap_or_default();
        let auth_index = auth_index.unwrap_or_default();

        while index < lines.len() {
            let trimmed = lines[index].trim();
            if trimmed.is_empty() || trimmed == "#" || trimmed == "loop_" || trimmed.starts_with('_') {
                break;
            }

            let mut fields: Vec<String> = trimmed
                .split_ascii_whitespace()
                .map(ToString::to_string)
                .collect();
            if fields.len() > label_index && fields.len() > auth_index {
                fields[auth_index] = fields[label_index].clone();
                normalized.push(fields.join(" "));
            } else {
                normalized.push(lines[index].to_string());
            }
            index += 1;
        }
    }

    let mut result = normalized.join("\n");
    if contents.ends_with('\n') {
        result.push('\n');
    }
    result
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
