use std::collections::HashMap;

use nalgebra::Vector3;
use pdbtbx::PDB;
use rayon::prelude::*;

use crate::alignment::{align_partner_group, AlignedPartner};
use crate::contacts::{
    compute_stage_stats, compute_stage_stats_with_collector, count_native_contacts,
    count_native_contacts_with_collector, InterfaceDefinition, PairIndexCollector,
    ResiduePairIndices, ResiduePairing, StageContactConfig,
};
use crate::error::DockQError;
use crate::interface::{
    select_partner, validate_contact_partners, validate_partners, PartnerRelationship,
};
use crate::scores::{compute_irmsd, compute_lrmsd, dockq_formula};
use crate::small_molecule::{compute_small_molecule_result, validate_small_molecule_partners};
use crate::structure::{read_structure_with_mode, ResidueRecord, StructureView};
use crate::types::{
    DockQAlignedContact, DockQBatchResult, DockQConfig, DockQContact, DockQContacts,
    DockQInterfaceContactsResult, DockQMode, DockQOrientation, DockQPartners, DockQResult,
};

const CLASH_CUTOFF: f64 = 2.0;

/// Computes DockQ metrics from in-memory, already-parsed structures.
///
/// The function derives `fnat`, `irmsd`, `lrmsd`, and the final DockQ score
/// with no automatic chain remapping performed. The same partner definitions are
/// applied to both the native and model structures.
///
/// # Errors
///
/// Returns [`DockQError`] if:
/// - a required chain is missing,
/// - a chain cannot be aligned through identical residues,
/// - the native structure contains no native receptor/ligand contacts,
/// - an RMSD cannot be computed.
pub fn compute_dockq(
    native: &PDB,
    model: &PDB,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<DockQResult, DockQError> {
    validate_partners(partners)?;

    let native_view = StructureView::for_dockq(native, config.mode);
    let model_view = StructureView::for_dockq(model, config.mode);

    let native_receptor = select_partner(&native_view, &partners.receptor, "native", "receptor")?;
    let model_receptor = select_partner(&model_view, &partners.receptor, "model", "receptor")?;
    let native_ligand = select_partner(&native_view, &partners.ligand, "native", "ligand")?;
    let model_ligand = select_partner(&model_view, &partners.ligand, "model", "ligand")?;

    let contact_threshold_sq = config.contact_cutoff * config.contact_cutoff;
    let interface_threshold_sq = config.interface_cutoff * config.interface_cutoff;
    let full_native_receptor = flatten_partner(&native_receptor);
    let full_model_receptor = flatten_partner(&model_receptor);
    let full_native_ligand = flatten_partner(&native_ligand);
    let full_model_ligand = flatten_partner(&model_ligand);

    match config.mode {
        DockQMode::Standard | DockQMode::CapriPeptide => {
            let native_contact_count = count_native_contacts(
                &full_native_receptor,
                &full_native_ligand,
                contact_threshold_sq,
                ResiduePairing::BetweenPartners,
            );
            if native_contact_count == 0 {
                return Err(DockQError::NoNativeContacts);
            }

            let aligned_receptor = align_partner_group(&model_receptor, &native_receptor)?;
            let aligned_ligand = align_partner_group(&model_ligand, &native_ligand)?;
            let stage_stats = compute_stage_stats(
                &aligned_receptor,
                &aligned_ligand,
                StageContactConfig {
                    contact_threshold_sq,
                    interface_threshold_sq,
                    clash_threshold_sq: CLASH_CUTOFF * CLASH_CUTOFF,
                    interface_definition: interface_definition_for_mode(config.mode),
                    residue_pairing: ResiduePairing::BetweenPartners,
                },
            );

            let irmsd = compute_irmsd(
                &aligned_receptor,
                &aligned_ligand,
                &stage_stats.receptor_interface,
                &stage_stats.ligand_interface,
            )?;
            let swapped = matches!(config.orientation, DockQOrientation::Automatic)
                && full_native_receptor.len() <= full_native_ligand.len();
            let lrmsd = if swapped {
                compute_lrmsd(&aligned_ligand, &aligned_receptor)?
            } else {
                compute_lrmsd(&aligned_receptor, &aligned_ligand)?
            };
            let fnat =
                stage_stats.contact_stats.shared_contacts as f64 / native_contact_count as f64;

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
                swapped,
            })
        }
        DockQMode::SmallMolecule => {
            validate_small_molecule_partners(
                &full_native_receptor,
                &full_model_receptor,
                &full_native_ligand,
                &full_model_ligand,
            )?;
            let aligned_receptor = align_partner_group(&model_receptor, &native_receptor)?;
            compute_small_molecule_result(
                &aligned_receptor,
                &full_native_ligand,
                &full_model_ligand,
                interface_threshold_sq,
            )
        }
    }
}

fn flatten_partner(partner: &[Vec<ResidueRecord>]) -> Vec<ResidueRecord> {
    partner
        .iter()
        .flat_map(|chain| chain.iter().cloned())
        .collect()
}

fn interface_definition_for_mode(mode: DockQMode) -> InterfaceDefinition {
    match mode {
        DockQMode::CapriPeptide => InterfaceDefinition::RepresentativeAtom,
        DockQMode::Standard | DockQMode::SmallMolecule => InterfaceDefinition::AllAtom,
    }
}

fn residue_pairing_for_relationship(relationship: PartnerRelationship) -> ResiduePairing {
    match relationship {
        PartnerRelationship::Disjoint => ResiduePairing::BetweenPartners,
        PartnerRelationship::Identical => ResiduePairing::WithinSamePartner,
    }
}

fn map_contact(
    receptor: &[ResidueRecord],
    ligand: &[ResidueRecord],
    pair: ResiduePairIndices,
    distance: f64,
) -> DockQContact {
    DockQContact {
        receptor: receptor[pair.receptor].key.clone(),
        ligand: ligand[pair.ligand].key.clone(),
        distance,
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


fn extract_partner_contacts(
    receptor: &[ResidueRecord],
    ligand: &[ResidueRecord],
    contact_threshold_sq: f64,
    residue_pairing: ResiduePairing,
) -> Vec<DockQContact> {
    let mut collector = PairIndexCollector::default();
    let _ = count_native_contacts_with_collector(
        receptor,
        ligand,
        contact_threshold_sq,
        residue_pairing,
        &mut collector,
    );
    collector
        .native_contacts
        .into_iter()
        //.map(|pair| map_contact(receptor, ligand, pair))
        .map(|(pair, distance)| map_contact(receptor, ligand, pair, distance))
        .collect()
}

fn extract_structure_contacts(
    structure: &PDB,
    partners: &DockQPartners,
    config: &DockQConfig,
    structure_role: &'static str,
) -> Result<Vec<DockQContact>, DockQError> {
    extract_view_contacts(
        &StructureView::from_pdb(structure),
        partners,
        config,
        structure_role,
    )
}

fn extract_view_contacts(
    view: &StructureView,
    partners: &DockQPartners,
    config: &DockQConfig,
    structure_role: &'static str,
) -> Result<Vec<DockQContact>, DockQError> {
    let partner_relationship = validate_contact_partners(partners)?;
    let receptor = select_partner(view, &partners.receptor, structure_role, "receptor")?;
    let ligand = select_partner(view, &partners.ligand, structure_role, "ligand")?;
    let full_receptor = flatten_partner(&receptor);
    let full_ligand = flatten_partner(&ligand);
    let contact_threshold_sq = config.contact_cutoff * config.contact_cutoff;

    Ok(extract_partner_contacts(
        &full_receptor,
        &full_ligand,
        contact_threshold_sq,
        residue_pairing_for_relationship(partner_relationship),
    ))
}

/// Extracts residue-level contacts from one structure and one explicit interface.
///
/// The returned residue pairs are computed directly from the provided structure
/// and partner groups, with no native/model comparison or alignment step.
///
/// # Errors
///
/// Returns [`DockQError`] if partner groups are invalid or a required chain is missing.
pub fn extract_contacts(
    structure: &PDB,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<Vec<DockQContact>, DockQError> {
    extract_structure_contacts(structure, partners, config, "structure")
}

/// Extracts the residue-level contact sets behind a DockQ calculation.
///
/// It computes the same contact comparison as [`compute_dockq`], but returns the
/// residue pairs for the native contacts, model contacts, shared contacts,
/// non-native contacts, and clashes.
/// The returned vectors have same sizes as [`DockQResult`].
///
/// # Errors
///
/// Same error conditions as [`compute_dockq`].
pub fn compare_contacts(
    native: &PDB,
    model: &PDB,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<DockQContacts, DockQError> {
    let partner_relationship = validate_contact_partners(partners)?;
    if matches!(config.mode, DockQMode::SmallMolecule) {
        return Ok(DockQContacts::default());
    }

    let native_view = StructureView::for_dockq(native, config.mode);
    let model_view = StructureView::for_dockq(model, config.mode);

    let native_receptor = select_partner(&native_view, &partners.receptor, "native", "receptor")?;
    let model_receptor = select_partner(&model_view, &partners.receptor, "model", "receptor")?;
    let native_ligand = select_partner(&native_view, &partners.ligand, "native", "ligand")?;
    let model_ligand = select_partner(&model_view, &partners.ligand, "model", "ligand")?;

    let contact_threshold_sq = config.contact_cutoff * config.contact_cutoff;
    let interface_threshold_sq = config.interface_cutoff * config.interface_cutoff;
    let residue_pairing = residue_pairing_for_relationship(partner_relationship);
    let full_native_receptor = flatten_partner(&native_receptor);
    let full_native_ligand = flatten_partner(&native_ligand);
    let native_contacts = extract_partner_contacts(
        &full_native_receptor,
        &full_native_ligand,
        contact_threshold_sq,
        residue_pairing,
    );
    if native_contacts.is_empty() {
        return Err(DockQError::NoNativeContacts);
    }

    let aligned_receptor = align_partner_group(&model_receptor, &native_receptor)?;
    let aligned_ligand = align_partner_group(&model_ligand, &native_ligand)?;
    let mut collector = PairIndexCollector::default();
    let _ = compute_stage_stats_with_collector(
        &aligned_receptor,
        &aligned_ligand,
        StageContactConfig {
            contact_threshold_sq,
            interface_threshold_sq,
            clash_threshold_sq: CLASH_CUTOFF * CLASH_CUTOFF,
            interface_definition: interface_definition_for_mode(config.mode),
            residue_pairing,
        },
        &mut collector,
    );

    Ok(DockQContacts {
        native_contacts,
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

/// Reads two structures from disk and computes DockQ for one explicit interface.
///
/// It loads the native and model structures from path then delegates
/// to [`compute_dockq`].
/// Supported file formats are PDB and mmCIF.
///
/// # Examples
///
/// ```rust,no_run
/// use dockq_rs::{compute_dockq_from_files, DockQConfig, DockQPartners};
///
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let result = compute_dockq_from_files(
///     "testdata/regression/native.pdb",
///     "testdata/regression/model.pdb",
///     &DockQPartners {
///         receptor: "A".into(),
///         ligand: "B".into(),
///     },
///     &DockQConfig::default(),
/// )?;
///
/// println!(
///     "DockQ={:.3} fnat={:.3} iRMSD={:.3} LRMSD={:.3}",
///     result.dockq, result.fnat, result.irmsd, result.lrmsd
/// );
/// # Ok(())
/// # }
/// ```
///
/// # Errors
///
/// Returns [`DockQError`] if:
/// - either file cannot be read,
/// - partner groups are invalid,
/// - required chains are missing,
/// - alignment fails,
/// - the native interface contains no native contacts.
pub fn compute_dockq_from_files(
    native_path: &str,
    model_path: &str,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<DockQResult, DockQError> {
    let native = read_structure_with_mode(native_path, config.mode)?;
    let model = read_structure_with_mode(model_path, config.mode)?;
    compute_dockq(&native, &model, partners, config)
}

/// Get residue-level contact pairs from one structure path.
///
/// Same as [`extract_contacts`] for files.
///
/// # Errors
///
/// Returns [`DockQError`] if the structure cannot be read or partner groups are invalid.
pub fn extract_contacts_from_files(
    structure_path: &str,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<Vec<DockQContact>, DockQError> {
    let structure = read_structure_with_mode(structure_path, config.mode)?;
    extract_contacts(&structure, partners, config)
}

/// Get residue-level contact comparison sets from two structure paths.
///
/// Same as [`compare_contacts`] for files.
///
/// # Errors
///
/// Same error conditions as [`compute_dockq_from_files`].
pub fn compare_contacts_from_files(
    native_path: &str,
    model_path: &str,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<DockQContacts, DockQError> {
    let native = read_structure_with_mode(native_path, config.mode)?;
    let model = read_structure_with_mode(model_path, config.mode)?;
    compare_contacts(&native, &model, partners, config)
}

fn chain_ids(view: &StructureView) -> Vec<String> {
    let mut chain_ids: Vec<String> = view.chains.keys().cloned().collect();
    chain_ids.sort();
    chain_ids
}

fn all_chain_couples(chain_ids: &[String]) -> Vec<DockQPartners> {
    let mut couples = Vec::new();
    for (index, receptor) in chain_ids.iter().enumerate() {
        for ligand in chain_ids.iter().skip(index + 1) {
            couples.push(DockQPartners {
                receptor: receptor.clone(),
                ligand: ligand.clone(),
            });
        }
    }
    couples
}

/// Extracts contacts for every chain-couple interface in one structure.
///
/// Chain IDs are discovered from the provided structure, then all unique
/// two-chain couples are generated and passed to [`extract_contacts`].
/// The returned vector contains one result per discovered interface couple.
#[must_use]
pub fn all_interfaces_contacts(
    structure: &PDB,
    config: &DockQConfig,
) -> Vec<DockQInterfaceContactsResult> {
    let view = StructureView::from_pdb(structure);
    let partners = all_chain_couples(&chain_ids(&view));
    let spheres: HashMap<&str, (Vector3<f64>, f64)> = view
        .chains
        .iter()
        .filter(|(_, residues)| !residues.is_empty())
        .map(|(chain_id, residues)| (chain_id.as_str(), chain_sphere(residues)))
        .collect();

    partners
        .into_iter()
        .map(|partners| DockQInterfaceContactsResult {
            result: match single_chain_contacts(&view, &spheres, &partners, config) {
                Some(contacts) => Ok(contacts),
                None => extract_view_contacts(&view, &partners, config, "structure"),
            },
            partners,
        })
        .collect()
}

/// The residues of a partner made of one chain, when `extract_view_contacts` would select exactly them (a one-character chain id that
/// parses to itself, a non-empty chain); `None` otherwise.
fn single_chain<'a>(view: &'a StructureView, chain_group: &str) -> Option<&'a [ResidueRecord]> {
    let mut characters = chain_group.chars();
    let first = characters.next()?;
    if characters.next().is_some() || first == ',' || first.is_whitespace() {
        return None;
    }
    view.chains
        .get(chain_group)
        .filter(|residues| !residues.is_empty())
        .map(Vec::as_slice)
}

/// A sphere holding every heavy atom of a chain: the mean of its residue sphere centers and the farthest residue sphere around it.
fn chain_sphere(residues: &[ResidueRecord]) -> (Vector3<f64>, f64) {
    let center = residues
        .iter()
        .fold(Vector3::zeros(), |acc, residue| acc + residue.sphere_center)
        / residues.len() as f64;
    let radius = residues
        .iter()
        .map(|residue| (residue.sphere_center - center).norm() + residue.sphere_radius)
        .fold(0.0_f64, f64::max);
    (center, radius)
}

/// The contacts of a couple of single chains, as `extract_view_contacts` computes them but without copying the residues; a couple whose
/// chain spheres are farther apart than the contact cutoff has none (the margin covers rounding). `None` sends the couple to the general path.
fn single_chain_contacts(
    view: &StructureView,
    spheres: &HashMap<&str, (Vector3<f64>, f64)>,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Option<Vec<DockQContact>> {
    if partners.receptor == partners.ligand {
        return None;
    }
    let receptor = single_chain(view, &partners.receptor)?;
    let ligand = single_chain(view, &partners.ligand)?;
    let (receptor_center, receptor_radius) = spheres.get(partners.receptor.as_str())?;
    let (ligand_center, ligand_radius) = spheres.get(partners.ligand.as_str())?;
    let gap = (receptor_center - ligand_center).norm() - receptor_radius - ligand_radius;
    if gap > config.contact_cutoff + 1e-6 {
        return Some(Vec::new());
    }
    Some(extract_partner_contacts(
        receptor,
        ligand,
        config.contact_cutoff * config.contact_cutoff,
        ResiduePairing::BetweenPartners,
    ))
}

/// Same as [`all_interfaces_contacts`] for files.
///
/// # Errors
///
/// Returns [`DockQError`] if the structure path cannot be read.
pub fn all_interfaces_contacts_from_files(
    structure_path: &str,
    config: &DockQConfig,
) -> Result<Vec<DockQInterfaceContactsResult>, DockQError> {
    let structure = read_structure_with_mode(structure_path, config.mode)?;
    Ok(all_interfaces_contacts(&structure, config))
}

/// Scores all model files against one native structure in parallel.
///
/// Returned vector has a same order as `pdb_file_names` parameter.
///
/// # Examples
///
/// ```rust,no_run
/// use dockq_rs::{all_dockq, DockQConfig, DockQPartners};
///
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let results = all_dockq(
///     "native.cif",
///     &["model_1.pdb".into(), "model_2.pdb".into()],
///     "models",
///     &DockQPartners {
///         receptor: "A".into(),
///         ligand: "B".into(),
///     },
///     &DockQConfig::default(),
/// )?;
///
/// for batch_result in results {
///     match batch_result.result {
///         Ok(score) => println!("{} => {:.3}", batch_result.model, score.dockq),
///         Err(err) => println!("{} => error: {}", batch_result.model, err),
///     }
/// }
/// # Ok(())
/// # }
/// ```
///
/// # Errors
///
/// Returns [`DockQError`] when the native structure cannot be read.
/// Any failure while reading or scoring an individual model is
/// captured inside the corresponding [`DockQBatchResult`].
pub fn all_dockq(
    native_path: &str,
    pdb_file_names: &[String],
    input_dir: &str,
    partners: &DockQPartners,
    config: &DockQConfig,
) -> Result<Vec<DockQBatchResult>, DockQError> {
    let native = read_structure_with_mode(native_path, config.mode)?;

    Ok(pdb_file_names
        .par_iter()
        .map(|model_name| {
            let model_path = format!("{input_dir}/{model_name}");
            let result = match read_structure_with_mode(&model_path, config.mode) {
                Ok(model) => compute_dockq(&native, &model, partners, config),
                Err(err) => Err(err),
            };
            DockQBatchResult {
                model: model_name.clone(),
                result,
            }
        })
        .collect())
}
