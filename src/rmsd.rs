use nalgebra::{Matrix3, Vector3};

use crate::alignment::AlignedPartner;
use crate::error::DockQError;

const BACKBONE_ATOMS: [&str; 16] = [
    "CA", "C", "N", "O", "P", "OP1", "OP2", "O2'", "O3'", "O4'", "O5'", "C1'", "C2'", "C3'", "C4'",
    "C5'",
];

pub(crate) fn collect_backbone_atom_pairs(
    partner: &AlignedPartner,
    residue_subset: Option<&[bool]>,
    selection: &'static str,
) -> Result<(Vec<Vector3<f64>>, Vec<Vector3<f64>>), DockQError> {
    let mut model_atoms = Vec::new();
    let mut native_atoms = Vec::new();

    for (index, (model_residue, native_residue)) in
        partner.model.iter().zip(partner.native.iter()).enumerate()
    {
        if residue_subset.is_some_and(|subset| !subset.get(index).copied().unwrap_or(false)) {
            continue;
        }

        for atom_name in BACKBONE_ATOMS {
            if let (Some(model_atom), Some(native_atom)) = (
                model_residue.atoms_by_name.get(atom_name),
                native_residue.atoms_by_name.get(atom_name),
            ) {
                model_atoms.push(*model_atom);
                native_atoms.push(*native_atom);
            }
        }
    }

    if model_atoms.is_empty() || native_atoms.is_empty() {
        return Err(DockQError::EmptyAtomSelection { selection });
    }
    if model_atoms.len() != native_atoms.len() {
        return Err(DockQError::AtomCountMismatch {
            selection,
            native_atoms: native_atoms.len(),
            model_atoms: model_atoms.len(),
        });
    }

    Ok((model_atoms, native_atoms))
}

pub(crate) fn fit_and_rmsd(
    native_atoms: &[Vector3<f64>],
    model_atoms: &[Vector3<f64>],
    selection: &'static str,
) -> Result<(Matrix3<f64>, Vector3<f64>, f64), DockQError> {
    if native_atoms.is_empty() || model_atoms.is_empty() {
        return Err(DockQError::EmptyAtomSelection { selection });
    }
    if native_atoms.len() != model_atoms.len() {
        return Err(DockQError::AtomCountMismatch {
            selection,
            native_atoms: native_atoms.len(),
            model_atoms: model_atoms.len(),
        });
    }

    let native_centroid = centroid(native_atoms);
    let model_centroid = centroid(model_atoms);
    let native_centered: Vec<Vector3<f64>> = native_atoms
        .iter()
        .map(|atom| atom - native_centroid)
        .collect();
    let model_centered: Vec<Vector3<f64>> = model_atoms
        .iter()
        .map(|atom| atom - model_centroid)
        .collect();

    let rotation = kabsch(&native_centered, &model_centered);
    let translation = native_centroid - rotation * model_centroid;
    let transformed_model = transform_atoms(model_atoms, rotation, translation);
    let rmsd = rmsd_without_superposition(native_atoms, &transformed_model, selection)?;

    Ok((rotation, translation, rmsd))
}

pub(crate) fn transform_atoms(
    atoms: &[Vector3<f64>],
    rotation: Matrix3<f64>,
    translation: Vector3<f64>,
) -> Vec<Vector3<f64>> {
    atoms
        .iter()
        .map(|atom| rotation * atom + translation)
        .collect()
}

pub(crate) fn rmsd_without_superposition(
    native_atoms: &[Vector3<f64>],
    model_atoms: &[Vector3<f64>],
    selection: &'static str,
) -> Result<f64, DockQError> {
    if native_atoms.is_empty() || model_atoms.is_empty() {
        return Err(DockQError::EmptyAtomSelection { selection });
    }
    if native_atoms.len() != model_atoms.len() {
        return Err(DockQError::AtomCountMismatch {
            selection,
            native_atoms: native_atoms.len(),
            model_atoms: model_atoms.len(),
        });
    }

    let squared_sum: f64 = native_atoms
        .iter()
        .zip(model_atoms.iter())
        .map(|(native_atom, model_atom)| {
            let diff = native_atom - model_atom;
            diff.dot(&diff)
        })
        .sum();

    Ok((squared_sum / native_atoms.len() as f64).sqrt())
}

fn centroid(atoms: &[Vector3<f64>]) -> Vector3<f64> {
    let sum = atoms.iter().fold(Vector3::zeros(), |acc, atom| acc + atom);
    sum / atoms.len() as f64
}

fn kabsch(reference: &[Vector3<f64>], sample: &[Vector3<f64>]) -> Matrix3<f64> {
    let mut covariance = Matrix3::zeros();
    for (reference_atom, sample_atom) in reference.iter().zip(sample.iter()) {
        covariance += sample_atom * reference_atom.transpose();
    }

    let svd = covariance.svd(true, true);
    let u = svd.u.unwrap();
    let v_t = svd.v_t.unwrap();
    let reflection = if (u * v_t).determinant() < 0.0 {
        // nalgebra does not guarantee singular values are ordered, so the
        // reflection fix must target the axis associated with the smallest sigma.
        let mut correction = Matrix3::identity();
        let smallest_sigma_index = svd
            .singular_values
            .iter()
            .enumerate()
            .min_by(|left, right| left.1.total_cmp(right.1))
            .map(|(index, _)| index)
            .unwrap_or(2);
        correction[(smallest_sigma_index, smallest_sigma_index)] = -1.0;
        correction
    } else {
        Matrix3::identity()
    };

    v_t.transpose() * reflection * u.transpose()
}
