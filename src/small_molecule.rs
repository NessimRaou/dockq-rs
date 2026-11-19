use std::collections::HashMap;

use nalgebra::Vector3;
use pdbtbx::Element;

use crate::{
    alignment::AlignedPartner,
    contacts::{interface_mask_against_partner, InterfaceDefinition},
    error::DockQError,
    rmsd::{collect_backbone_atom_pairs, fit_and_rmsd, rmsd_without_superposition, transform_atoms},
    scores::dockq_formula,
    structure::{AtomRecord, ResidueRecord},
    types::DockQResult,
};

const BOND_TOLERANCE: f64 = 0.4;

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
struct NodeSignature {
    element: String,
    degree: usize,
    neighbors: Vec<(String, usize)>,
}

#[derive(Clone, Debug)]
struct SmallMoleculeAtom {
    chain_id: String,
    name: String,
    element: String,
    radius: f64,
    position: Vector3<f64>,
}

#[derive(Clone, Debug)]
struct LigandGraph {
    atoms: Vec<SmallMoleculeAtom>,
    adjacency: Vec<Vec<bool>>,
    signatures: Vec<NodeSignature>,
}

pub(crate) fn validate_small_molecule_partners(
    native_receptor: &[ResidueRecord],
    model_receptor: &[ResidueRecord],
    native_ligand: &[ResidueRecord],
    model_ligand: &[ResidueRecord],
) -> Result<(), DockQError> {
    let receptor_has_het = native_receptor.iter().any(|residue| residue.is_het)
        || model_receptor.iter().any(|residue| residue.is_het);
    if receptor_has_het {
        return Err(DockQError::InvalidMode(
            "small-molecule mode expects the polymer chains in `partners.receptor`; provide the explicit small-molecule chain ID in `partners.ligand`".to_string(),
        ));
    }

    let ligand_is_small_molecule = !native_ligand.is_empty()
        && !model_ligand.is_empty()
        && native_ligand.iter().all(|residue| residue.is_het)
        && model_ligand.iter().all(|residue| residue.is_het);
    if !ligand_is_small_molecule {
        return Err(DockQError::InvalidMode(
            "small-molecule mode expects `partners.ligand` to resolve to hetero-only residues in both native and model; for mmCIF file inputs use the ligand label_asym_id via the file-based APIs".to_string(),
        ));
    }

    Ok(())
}

pub(crate) fn compute_small_molecule_result(
    aligned_receptor: &AlignedPartner,
    native_ligand: &[ResidueRecord],
    model_ligand: &[ResidueRecord],
    interface_threshold_sq: f64,
) -> Result<DockQResult, DockQError> {
    let receptor_interface = interface_mask_against_partner(
        &aligned_receptor.native,
        native_ligand,
        interface_threshold_sq,
        InterfaceDefinition::AllAtom,
    );
    if !receptor_interface.iter().any(|is_interface| *is_interface) {
        return Err(DockQError::NoNativeContacts);
    }

    let (receptor_model_atoms, receptor_native_atoms) = collect_backbone_atom_pairs(
        aligned_receptor,
        Some(&receptor_interface),
        "small-molecule receptor interface",
    )?;
    let (rotation, translation, _) = fit_and_rmsd(
        &receptor_native_atoms,
        &receptor_model_atoms,
        "small-molecule receptor interface",
    )?;

    let native_ligand_atoms = collect_small_molecule_atoms(native_ligand);
    let model_ligand_atoms = collect_small_molecule_atoms(model_ligand);
    if native_ligand_atoms.is_empty() || model_ligand_atoms.is_empty() {
        return Err(DockQError::EmptyAtomSelection {
            selection: "small-molecule ligand",
        });
    }
    if native_ligand_atoms.len() != model_ligand_atoms.len() {
        return Err(DockQError::AtomCountMismatch {
            selection: "small-molecule ligand",
            native_atoms: native_ligand_atoms.len(),
            model_atoms: model_ligand_atoms.len(),
        });
    }

    let transformed_model_atoms = transform_atoms(
        &model_ligand_atoms
            .iter()
            .map(|atom| atom.position)
            .collect::<Vec<_>>(),
        rotation,
        translation,
    );
    let lrmsd = symmetry_corrected_lrmsd(
        &transformed_model_atoms,
        &model_ligand_atoms,
        &native_ligand_atoms,
    )?;

    Ok(DockQResult {
        dockq: dockq_formula(0.0, 0.0, lrmsd),
        fnat: 0.0,
        irmsd: 0.0,
        lrmsd,
        native_contacts: 0,
        model_contacts: 0,
        shared_contacts: 0,
        nonnative_contacts: 0,
        clashes: 0,
        swapped: false,
    })
}

fn collect_small_molecule_atoms(residues: &[ResidueRecord]) -> Vec<SmallMoleculeAtom> {
    residues
        .iter()
        .flat_map(|residue| {
            residue.atom_records.iter().map(|atom| SmallMoleculeAtom {
                chain_id: residue.key.chain_id.clone(),
                name: atom.name.clone(),
                element: atom_element_symbol(atom),
                radius: covalent_radius(atom.element),
                position: atom.position,
            })
        })
        .collect()
}

fn atom_element_symbol(atom: &AtomRecord) -> String {
    if let Some(element) = atom.element {
        return element.symbol().to_string();
    }

    let uppercase_name = atom.name.to_ascii_uppercase();
    let alphabetical: String = uppercase_name
        .chars()
        .filter(|character| character.is_ascii_alphabetic())
        .collect();
    let two_char = alphabetical.chars().take(2).collect::<String>();
    if let Some(element) = Element::from_symbol(&two_char) {
        return element.symbol().to_string();
    }
    let one_char = alphabetical.chars().take(1).collect::<String>();
    if let Some(element) = Element::from_symbol(&one_char) {
        return element.symbol().to_string();
    }

    "X".to_string()
}

fn symmetry_corrected_lrmsd(
    transformed_model_positions: &[Vector3<f64>],
    model_atoms: &[SmallMoleculeAtom],
    native_atoms: &[SmallMoleculeAtom],
) -> Result<f64, DockQError> {
    let model_graph = build_graph(model_atoms);
    let native_graph = build_graph(native_atoms);
    let best_mapping = best_isomorphic_mapping(
        &model_graph,
        &native_graph,
        transformed_model_positions,
    )?;
    let mapped_native_positions: Vec<Vector3<f64>> = best_mapping
        .iter()
        .map(|native_index| native_graph.atoms[*native_index].position)
        .collect();

    rmsd_without_superposition(
        &mapped_native_positions,
        transformed_model_positions,
        "small-molecule ligand RMSD",
    )
}

fn build_graph(atoms: &[SmallMoleculeAtom]) -> LigandGraph {
    let mut adjacency = vec![vec![false; atoms.len()]; atoms.len()];
    for (left_index, left_atom) in atoms.iter().enumerate() {
        for (right_index, right_atom) in atoms.iter().enumerate().skip(left_index + 1) {
            let diff = left_atom.position - right_atom.position;
            let threshold = left_atom.radius + right_atom.radius + BOND_TOLERANCE;
            if diff.dot(&diff) < threshold * threshold {
                adjacency[left_index][right_index] = true;
                adjacency[right_index][left_index] = true;
            }
        }
    }

    let signatures = adjacency
        .iter()
        .enumerate()
        .map(|(atom_index, neighbors)| {
            let mut neighbor_signature: Vec<(String, usize)> = neighbors
                .iter()
                .enumerate()
                .filter_map(|(neighbor_index, is_neighbor)| {
                    if *is_neighbor {
                        Some((
                            atoms[neighbor_index].element.clone(),
                            neighbors_count(&adjacency[neighbor_index]),
                        ))
                    } else {
                        None
                    }
                })
                .collect();
            neighbor_signature.sort();
            NodeSignature {
                element: atoms[atom_index].element.clone(),
                degree: neighbors_count(neighbors),
                neighbors: neighbor_signature,
            }
        })
        .collect();

    LigandGraph {
        atoms: atoms.to_vec(),
        adjacency,
        signatures,
    }
}

fn neighbors_count(neighbors: &[bool]) -> usize {
    neighbors.iter().filter(|is_neighbor| **is_neighbor).count()
}

fn best_isomorphic_mapping(
    model_graph: &LigandGraph,
    native_graph: &LigandGraph,
    transformed_model_positions: &[Vector3<f64>],
) -> Result<Vec<usize>, DockQError> {
    let model_signature_counts = signature_counts(&model_graph.signatures);
    let native_signature_counts = signature_counts(&native_graph.signatures);
    if model_signature_counts != native_signature_counts {
        return Err(DockQError::NoIsomorphicAtomMapping {
            ligand_chain: native_graph.atoms[0].chain_id.clone(),
        });
    }

    let native_indices_by_signature = native_graph
        .signatures
        .iter()
        .enumerate()
        .fold(HashMap::<NodeSignature, Vec<usize>>::new(), |mut map, (index, signature)| {
            map.entry(signature.clone()).or_default().push(index);
            map
        });
    let candidates: Vec<Vec<usize>> = model_graph
        .signatures
        .iter()
        .map(|signature| {
            native_indices_by_signature
                .get(signature)
                .cloned()
                .unwrap_or_default()
        })
        .collect();
    if candidates.iter().any(Vec::is_empty) {
        return Err(DockQError::NoIsomorphicAtomMapping {
            ligand_chain: native_graph.atoms[0].chain_id.clone(),
        });
    }

    let mut order: Vec<usize> = (0..model_graph.atoms.len()).collect();
    order.sort_by(|left, right| {
        candidates[*left]
            .len()
            .cmp(&candidates[*right].len())
            .then_with(|| model_graph.signatures[*right].degree.cmp(&model_graph.signatures[*left].degree))
            .then_with(|| model_graph.atoms[*left].name.cmp(&model_graph.atoms[*right].name))
    });

    let mut state = SearchState {
        used_native: vec![false; native_graph.atoms.len()],
        assigned_native_for_model: vec![None; model_graph.atoms.len()],
        best_mapping: None,
        best_sum_sq: f64::INFINITY,
    };
    let problem = SearchProblem {
        order: &order,
        candidates: &candidates,
        model_graph,
        native_graph,
        transformed_model_positions,
    };
    search_isomorphisms(&problem, 0, 0.0, &mut state);

    state.best_mapping.ok_or_else(|| DockQError::NoIsomorphicAtomMapping {
        ligand_chain: native_graph.atoms[0].chain_id.clone(),
    })
}

fn signature_counts(signatures: &[NodeSignature]) -> HashMap<NodeSignature, usize> {
    signatures.iter().fold(HashMap::new(), |mut counts, signature| {
        *counts.entry(signature.clone()).or_default() += 1;
        counts
    })
}

struct SearchState {
    used_native: Vec<bool>,
    assigned_native_for_model: Vec<Option<usize>>,
    best_mapping: Option<Vec<usize>>,
    best_sum_sq: f64,
}

struct SearchProblem<'a> {
    order: &'a [usize],
    candidates: &'a [Vec<usize>],
    model_graph: &'a LigandGraph,
    native_graph: &'a LigandGraph,
    transformed_model_positions: &'a [Vector3<f64>],
}

fn search_isomorphisms(
    problem: &SearchProblem<'_>,
    depth: usize,
    current_sum_sq: f64,
    state: &mut SearchState,
) {
    if depth == problem.order.len() {
        state.best_sum_sq = current_sum_sq;
        state.best_mapping = state
            .assigned_native_for_model
            .iter()
            .copied()
            .collect::<Option<Vec<_>>>();
        return;
    }

    let model_index = problem.order[depth];
    for &native_index in &problem.candidates[model_index] {
        if state.used_native[native_index]
            || !is_adjacency_compatible(
                model_index,
                native_index,
                &state.assigned_native_for_model,
                &problem.model_graph.adjacency,
                &problem.native_graph.adjacency,
            )
        {
            continue;
        }

        let diff = problem.transformed_model_positions[model_index]
            - problem.native_graph.atoms[native_index].position;
        let next_sum_sq = current_sum_sq + diff.dot(&diff);
        if next_sum_sq >= state.best_sum_sq {
            continue;
        }

        state.used_native[native_index] = true;
        state.assigned_native_for_model[model_index] = Some(native_index);
        search_isomorphisms(problem, depth + 1, next_sum_sq, state);
        state.assigned_native_for_model[model_index] = None;
        state.used_native[native_index] = false;
    }
}

fn is_adjacency_compatible(
    model_index: usize,
    native_index: usize,
    assigned_native_for_model: &[Option<usize>],
    model_adjacency: &[Vec<bool>],
    native_adjacency: &[Vec<bool>],
) -> bool {
    assigned_native_for_model
        .iter()
        .enumerate()
        .all(|(other_model_index, other_native_index)| match other_native_index {
            Some(other_native_index) => {
                model_adjacency[model_index][other_model_index]
                    == native_adjacency[native_index][*other_native_index]
            }
            None => true,
        })
}

fn covalent_radius(element: Option<Element>) -> f64 {
    match element
        .as_ref()
        .map(Element::atomic_number)
        .unwrap_or_default()
    {
        1 => 0.31,
        2 => 0.28,
        3 => 1.28,
        4 => 0.96,
        5 => 0.84,
        6 => 0.76,
        7 => 0.71,
        8 => 0.66,
        9 => 0.57,
        10 => 0.58,
        11 => 1.66,
        12 => 1.41,
        13 => 1.21,
        14 => 1.11,
        15 => 1.07,
        16 => 1.05,
        17 => 1.02,
        18 => 1.06,
        19 => 2.03,
        20 => 1.76,
        21 => 1.70,
        22 => 1.60,
        23 => 1.53,
        24 => 1.39,
        25 => 1.50,
        26 => 1.42,
        27 => 1.38,
        28 => 1.24,
        29 => 1.32,
        30 => 1.22,
        31 => 1.22,
        32 => 1.20,
        33 => 1.19,
        34 => 1.20,
        35 => 1.20,
        36 => 1.16,
        37 => 2.20,
        38 => 1.95,
        39 => 1.90,
        40 => 1.75,
        41 => 1.64,
        42 => 1.54,
        43 => 1.47,
        44 => 1.46,
        45 => 1.42,
        46 => 1.39,
        47 => 1.45,
        48 => 1.44,
        49 => 1.42,
        50 => 1.39,
        51 => 1.39,
        52 => 1.38,
        53 => 1.39,
        54 => 1.40,
        55 => 2.44,
        56 => 2.15,
        57 => 2.07,
        58 => 2.04,
        59 => 2.03,
        60 => 2.01,
        61 => 1.99,
        62 => 1.98,
        63 => 1.98,
        64 => 1.96,
        65 => 1.94,
        66 => 1.92,
        67 => 1.92,
        68 => 1.89,
        69 => 1.90,
        70 => 1.87,
        71 => 1.87,
        72 => 1.75,
        73 => 1.70,
        74 => 1.62,
        75 => 1.51,
        76 => 1.44,
        77 => 1.41,
        78 => 1.36,
        79 => 1.36,
        80 => 1.32,
        81 => 1.45,
        82 => 1.46,
        83 => 1.48,
        84 => 1.40,
        85 => 1.50,
        86 => 1.50,
        87 => 2.60,
        88 => 2.21,
        89 => 2.15,
        90 => 2.06,
        91 => 2.00,
        92 => 1.96,
        93 => 1.90,
        94 => 1.87,
        95 => 1.80,
        96 => 1.69,
        _ => 2.0,
    }
}
