use crate::alignment::AlignedPartner;
use crate::error::DockQError;
use crate::rmsd::{
    collect_backbone_atom_pairs, fit_and_rmsd, rmsd_without_superposition, transform_atoms,
};

const IRMSD_SCALE: f64 = 1.5;
const LRMSD_SCALE: f64 = 8.5;

pub(crate) fn compute_irmsd(
    receptor: &AlignedPartner,
    ligand: &AlignedPartner,
    receptor_interface: &[bool],
    ligand_interface: &[bool],
) -> Result<f64, DockQError> {
    let (mut model_atoms, mut native_atoms) =
        collect_backbone_atom_pairs(receptor, Some(receptor_interface), "interface residues")?;
    let (ligand_model_atoms, ligand_native_atoms) =
        collect_backbone_atom_pairs(ligand, Some(ligand_interface), "interface residues")?;
    model_atoms.extend(ligand_model_atoms);
    native_atoms.extend(ligand_native_atoms);

    let (_, _, irmsd) = fit_and_rmsd(&native_atoms, &model_atoms, "interface superposition")?;
    Ok(irmsd)
}

pub(crate) fn compute_lrmsd(
    receptor: &AlignedPartner,
    ligand: &AlignedPartner,
) -> Result<f64, DockQError> {
    let (receptor_model_atoms, receptor_native_atoms) =
        collect_backbone_atom_pairs(receptor, None, "receptor superposition")?;
    let (ligand_model_atoms, ligand_native_atoms) =
        collect_backbone_atom_pairs(ligand, None, "ligand RMSD")?;

    let (rotation, translation, _) = fit_and_rmsd(
        &receptor_native_atoms,
        &receptor_model_atoms,
        "receptor superposition",
    )?;
    let transformed_ligand = transform_atoms(&ligand_model_atoms, rotation, translation);
    rmsd_without_superposition(&ligand_native_atoms, &transformed_ligand, "ligand RMSD")
}

pub(crate) fn dockq_formula(fnat: f64, irmsd: f64, lrmsd: f64) -> f64 {
    (fnat
        + 1.0 / (1.0 + (irmsd / IRMSD_SCALE).powi(2))
        + 1.0 / (1.0 + (lrmsd / LRMSD_SCALE).powi(2)))
        / 3.0
}
