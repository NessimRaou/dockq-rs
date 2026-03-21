use pdbtbx::PDB;
use rayon::prelude::*;

use crate::alignment::{align_partner_group, AlignedPartner};
use crate::contacts::{
    compute_stage_stats, compute_stage_stats_with_collector, count_native_contacts,
    count_native_contacts_with_collector, PairIndexCollector, ResiduePairIndices,
};
use crate::error::DockQError;
use crate::interface::{select_partner, validate_partners};
use crate::scores::{compute_irmsd, compute_lrmsd, dockq_formula};
use crate::structure::{read_structure, ResidueRecord, StructureView};
use crate::types::{
    DockQAlignedContact, DockQBatchResult, DockQConfig, DockQContacts, DockQNativeContact,
    DockQPartners, DockQResult,
};

const CLASH_CUTOFF: f64 = 2.0;

pub fn compute_dockq(
    reference: &PDB,
    model: &PDB,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<DockQResult, DockQError> {
    validate_partners(partners)?;

    let native_view = StructureView::from_pdb(reference);
    let model_view = StructureView::from_pdb(model);

    let native_receptor =
        select_partner(&native_view, &partners.receptor, "reference", "receptor")?;
    let model_receptor = select_partner(&model_view, &partners.receptor, "model", "receptor")?;
    let native_ligand = select_partner(&native_view, &partners.ligand, "reference", "ligand")?;
    let model_ligand = select_partner(&model_view, &partners.ligand, "model", "ligand")?;

    let contact_threshold_sq = config.contact_cutoff * config.contact_cutoff;
    let interface_threshold_sq = config.interface_cutoff * config.interface_cutoff;
    let full_native_receptor: Vec<ResidueRecord> = native_receptor
        .iter()
        .flat_map(|chain| chain.iter().cloned())
        .collect();
    let full_native_ligand: Vec<ResidueRecord> = native_ligand
        .iter()
        .flat_map(|chain| chain.iter().cloned())
        .collect();
    let native_contact_count = count_native_contacts(
        &full_native_receptor,
        &full_native_ligand,
        contact_threshold_sq,
    );
    if native_contact_count == 0 {
        return Err(DockQError::NoNativeContacts);
    }

    let aligned_receptor = align_partner_group(&model_receptor, &native_receptor)?;
    let aligned_ligand = align_partner_group(&model_ligand, &native_ligand)?;
    let stage_stats = compute_stage_stats(
        &aligned_receptor,
        &aligned_ligand,
        contact_threshold_sq,
        interface_threshold_sq,
        CLASH_CUTOFF * CLASH_CUTOFF,
    );

    let irmsd = compute_irmsd(
        &aligned_receptor,
        &aligned_ligand,
        &stage_stats.receptor_interface,
        &stage_stats.ligand_interface,
    )?;
    let lrmsd = compute_lrmsd(&aligned_receptor, &aligned_ligand)?;
    let fnat = stage_stats.contact_stats.shared_contacts as f64 / native_contact_count as f64;

    Ok(DockQResult {
        dockq: dockq_formula(fnat, irmsd, lrmsd),
        fnat,
        irmsd,
        lrmsd,
        native_contacts: native_contact_count,
        model_contacts: stage_stats.contact_stats.model_contacts,
        shared_contacts: stage_stats.contact_stats.shared_contacts,
        nonnative_contacts: stage_stats.contact_stats.nonnative_contacts,
        clashes: stage_stats.clashes,
    })
}

fn map_native_contact(
    receptor: &[ResidueRecord],
    ligand: &[ResidueRecord],
    pair: ResiduePairIndices,
) -> DockQNativeContact {
    DockQNativeContact {
        receptor: receptor[pair.receptor].key.clone(),
        ligand: ligand[pair.ligand].key.clone(),
    }
}

fn map_aligned_contact(
    receptor: &AlignedPartner,
    ligand: &AlignedPartner,
    pair: ResiduePairIndices,
) -> DockQAlignedContact {
    DockQAlignedContact {
        receptor_model: receptor.model[pair.receptor].key.clone(),
        receptor_native: receptor.native[pair.receptor].key.clone(),
        ligand_model: ligand.model[pair.ligand].key.clone(),
        ligand_native: ligand.native[pair.ligand].key.clone(),
    }
}

pub fn extract_contacts(
    reference: &PDB,
    model: &PDB,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<DockQContacts, DockQError> {
    validate_partners(partners)?;

    let native_view = StructureView::from_pdb(reference);
    let model_view = StructureView::from_pdb(model);

    let native_receptor =
        select_partner(&native_view, &partners.receptor, "reference", "receptor")?;
    let model_receptor = select_partner(&model_view, &partners.receptor, "model", "receptor")?;
    let native_ligand = select_partner(&native_view, &partners.ligand, "reference", "ligand")?;
    let model_ligand = select_partner(&model_view, &partners.ligand, "model", "ligand")?;

    let contact_threshold_sq = config.contact_cutoff * config.contact_cutoff;
    let interface_threshold_sq = config.interface_cutoff * config.interface_cutoff;
    let full_native_receptor: Vec<ResidueRecord> = native_receptor
        .iter()
        .flat_map(|chain| chain.iter().cloned())
        .collect();
    let full_native_ligand: Vec<ResidueRecord> = native_ligand
        .iter()
        .flat_map(|chain| chain.iter().cloned())
        .collect();

    let mut collector = PairIndexCollector::default();
    let native_contact_count = count_native_contacts_with_collector(
        &full_native_receptor,
        &full_native_ligand,
        contact_threshold_sq,
        &mut collector,
    );
    if native_contact_count == 0 {
        return Err(DockQError::NoNativeContacts);
    }

    let aligned_receptor = align_partner_group(&model_receptor, &native_receptor)?;
    let aligned_ligand = align_partner_group(&model_ligand, &native_ligand)?;
    let _ = compute_stage_stats_with_collector(
        &aligned_receptor,
        &aligned_ligand,
        contact_threshold_sq,
        interface_threshold_sq,
        CLASH_CUTOFF * CLASH_CUTOFF,
        &mut collector,
    );

    Ok(DockQContacts {
        native_contacts: collector
            .native_contacts
            .into_iter()
            .map(|pair| map_native_contact(&full_native_receptor, &full_native_ligand, pair))
            .collect(),
        model_contacts: collector
            .model_contacts
            .into_iter()
            .map(|pair| map_aligned_contact(&aligned_receptor, &aligned_ligand, pair))
            .collect(),
        shared_contacts: collector
            .shared_contacts
            .into_iter()
            .map(|pair| map_aligned_contact(&aligned_receptor, &aligned_ligand, pair))
            .collect(),
        nonnative_contacts: collector
            .nonnative_contacts
            .into_iter()
            .map(|pair| map_aligned_contact(&aligned_receptor, &aligned_ligand, pair))
            .collect(),
        clashes: collector
            .clashes
            .into_iter()
            .map(|pair| map_aligned_contact(&aligned_receptor, &aligned_ligand, pair))
            .collect(),
    })
}

pub fn compute_dockq_from_files(
    reference_path: &str,
    model_path: &str,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<DockQResult, DockQError> {
    let reference = read_structure(reference_path)?;
    let model = read_structure(model_path)?;
    compute_dockq(&reference, &model, partners, config)
}

pub fn extract_contacts_from_files(
    reference_path: &str,
    model_path: &str,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<DockQContacts, DockQError> {
    let reference = read_structure(reference_path)?;
    let model = read_structure(model_path)?;
    extract_contacts(&reference, &model, partners, config)
}

pub fn all_dockq(
    reference_path: &str,
    pdb_file_names: &[String],
    input_dir: &str,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<Vec<DockQBatchResult>, DockQError> {
    let reference = read_structure(reference_path)?;

    Ok(pdb_file_names
        .par_iter()
        .map(|model_name| {
            let model_path = format!("{input_dir}/{model_name}");
            let result = match read_structure(&model_path) {
                Ok(model) => compute_dockq(&reference, &model, partners, config),
                Err(err) => Err(err),
            };
            DockQBatchResult {
                model: model_name.clone(),
                result,
            }
        })
        .collect())
}
