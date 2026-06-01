use std::collections::HashSet;

use crate::error::DockQError;
use crate::structure::{ResidueRecord, StructureView};
use crate::types::DockQPartners;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum PartnerRelationship {
    Disjoint,
    Identical,
}

pub(crate) fn validate_partners(partners: &DockQPartners) -> Result<(), DockQError> {
    let (receptor_set, ligand_set) = partner_chain_sets(partners)?;
    if receptor_set.intersection(&ligand_set).next().is_some() {
        return Err(DockQError::InvalidPartners(
            "receptor and ligand chain groups must be disjoint".to_string(),
        ));
    }

    Ok(())
}

pub(crate) fn validate_contact_partners(
    partners: &DockQPartners,
) -> Result<PartnerRelationship, DockQError> {
    let (receptor_set, ligand_set) = partner_chain_sets(partners)?;
    if receptor_set == ligand_set {
        return Ok(PartnerRelationship::Identical);
    }
    if receptor_set.intersection(&ligand_set).next().is_some() {
        return Err(DockQError::InvalidPartners(
            "receptor and ligand chain groups must be disjoint or identical".to_string(),
        ));
    }

    Ok(PartnerRelationship::Disjoint)
}

pub(crate) fn select_partner(
    view: &StructureView,
    chain_group: &str,
    structure_role: &'static str,
    partner_role: &'static str,
) -> Result<Vec<Vec<ResidueRecord>>, DockQError> {
    let mut selected = Vec::new();
    let chain_ids = parse_chain_group(chain_group);

    for chain_id in chain_ids {
        let residues = view
            .chains
            .get(&chain_id)
            .ok_or_else(|| DockQError::MissingChain {
                structure_role,
                chain_id: chain_id.clone(),
            })?;
        if !residues.is_empty() {
            selected.push(residues.clone());
        }
    }

    if selected.is_empty() {
        return Err(DockQError::EmptyPartner {
            structure_role,
            partner_role,
            chain_group: chain_group.to_string(),
        });
    }

    Ok(selected)
}

fn partner_chain_sets(
    partners: &DockQPartners,
) -> Result<(HashSet<String>, HashSet<String>), DockQError> {
    let receptor_chains = parse_chain_group(&partners.receptor);
    let ligand_chains = parse_chain_group(&partners.ligand);

    if receptor_chains.is_empty() || ligand_chains.is_empty() {
        return Err(DockQError::InvalidPartners(
            "receptor and ligand chain groups must each contain at least one chain".to_string(),
        ));
    }

    Ok((
        receptor_chains.into_iter().collect(),
        ligand_chains.into_iter().collect(),
    ))
}

fn parse_chain_group(chain_group: &str) -> Vec<String> {
    if chain_group.chars().any(|c| c == ',' || c.is_whitespace()) {
        chain_group
            .split(|c: char| c == ',' || c.is_whitespace())
            .filter(|id| !id.is_empty())
            .map(|id| id.to_string())
            .collect()
    } else {
        chain_group.chars().map(|c| c.to_string()).collect()
    }
}
