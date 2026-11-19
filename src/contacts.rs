use crate::alignment::AlignedPartner;
use crate::structure::ResidueRecord;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum InterfaceDefinition {
    AllAtom,
    RepresentativeAtom,
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct ContactStats {
    pub(crate) native_contacts: usize,
    pub(crate) model_contacts: usize,
    pub(crate) shared_contacts: usize,
    pub(crate) nonnative_contacts: usize,
}

#[derive(Clone, Debug)]
pub(crate) struct StageStats {
    pub(crate) contact_stats: ContactStats,
    pub(crate) clashes: usize,
    pub(crate) receptor_interface: Vec<bool>,
    pub(crate) ligand_interface: Vec<bool>,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct ResiduePairIndices {
    pub(crate) receptor: usize,
    pub(crate) ligand: usize,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum ResiduePairing {
    BetweenPartners,
    WithinSamePartner,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct StageContactConfig {
    pub(crate) contact_threshold_sq: f64,
    pub(crate) interface_threshold_sq: f64,
    pub(crate) clash_threshold_sq: f64,
    pub(crate) interface_definition: InterfaceDefinition,
    pub(crate) residue_pairing: ResiduePairing,
}

impl ResiduePairing {
    fn includes(self, receptor_residue: &ResidueRecord, ligand_residue: &ResidueRecord) -> bool {
        match self {
            Self::BetweenPartners => true,
            Self::WithinSamePartner => receptor_residue.key < ligand_residue.key,
        }
    }
}

pub(crate) trait ContactCollector {
    fn native_contact(&mut self, _pair: ResiduePairIndices, _distance: f64) {}
    fn model_contact(&mut self, _pair: ResiduePairIndices) {}
    fn shared_contact(&mut self, _pair: ResiduePairIndices) {}
    fn nonnative_contact(&mut self, _pair: ResiduePairIndices) {}
    fn clash(&mut self, _pair: ResiduePairIndices) {}
}

#[derive(Default)]
struct NoopContactCollector;

impl ContactCollector for NoopContactCollector {}

#[derive(Default)]
pub(crate) struct PairIndexCollector {
    pub(crate) native_contacts: Vec<(ResiduePairIndices, f64)>,
    pub(crate) model_contacts: Vec<ResiduePairIndices>,
    pub(crate) shared_contacts: Vec<ResiduePairIndices>,
    pub(crate) nonnative_contacts: Vec<ResiduePairIndices>,
    pub(crate) clashes: Vec<ResiduePairIndices>,
}

impl ContactCollector for PairIndexCollector {
    fn native_contact(&mut self, pair: ResiduePairIndices, distance: f64) {
        self.native_contacts.push((pair, distance));
    }

    fn model_contact(&mut self, pair: ResiduePairIndices) {
        self.model_contacts.push(pair);
    }

    fn shared_contact(&mut self, pair: ResiduePairIndices) {
        self.shared_contacts.push(pair);
    }

    fn nonnative_contact(&mut self, pair: ResiduePairIndices) {
        self.nonnative_contacts.push(pair);
    }

    fn clash(&mut self, pair: ResiduePairIndices) {
        self.clashes.push(pair);
    }
}

fn sphere_lower_bound_sq(first: &ResidueRecord, second: &ResidueRecord) -> f64 {
    let diff = first.sphere_center - second.sphere_center;
    let center_distance = diff.dot(&diff).sqrt();
    let gap = (center_distance - first.sphere_radius - second.sphere_radius).max(0.0);
    gap * gap
}

fn native_pair_flags(
    receptor_residue: &ResidueRecord,
    ligand_residue: &ResidueRecord,
    contact_threshold_sq: f64,
    interface_threshold_sq: f64,
    interface_definition: InterfaceDefinition,
) -> (bool, bool) {
    if sphere_lower_bound_sq(receptor_residue, ligand_residue) > interface_threshold_sq {
        return (
            false,
            representative_interface_flag(
                receptor_residue,
                ligand_residue,
                interface_threshold_sq,
                interface_definition,
            ),
        );
    }

    let mut native_contact = false;
    let mut native_interface = matches!(
        interface_definition,
        InterfaceDefinition::RepresentativeAtom
    ) && representative_interface_flag(
        receptor_residue,
        ligand_residue,
        interface_threshold_sq,
        interface_definition,
    );
    for atom_a in &receptor_residue.all_atoms {
        for atom_b in &ligand_residue.all_atoms {
            let diff = atom_a - atom_b;
            let distance = diff.dot(&diff);
            if matches!(interface_definition, InterfaceDefinition::AllAtom)
                && distance < interface_threshold_sq
            {
                native_interface = true;
            }
            if distance < contact_threshold_sq {
                native_contact = true;
            }
            if native_contact && native_interface {
                return (true, true);
            }
        }
    }

    (native_contact, native_interface)
}

fn representative_interface_flag(
    receptor_residue: &ResidueRecord,
    ligand_residue: &ResidueRecord,
    interface_threshold_sq: f64,
    interface_definition: InterfaceDefinition,
) -> bool {
    if !matches!(
        interface_definition,
        InterfaceDefinition::RepresentativeAtom
    ) {
        return false;
    }

    match (
        receptor_residue.representative_atom,
        ligand_residue.representative_atom,
    ) {
        (Some(receptor_atom), Some(ligand_atom)) => {
            let diff = receptor_atom - ligand_atom;
            diff.dot(&diff) < interface_threshold_sq
        }
        _ => false,
    }
}

fn model_pair_flags(
    receptor_residue: &ResidueRecord,
    ligand_residue: &ResidueRecord,
    contact_threshold_sq: f64,
    clash_threshold_sq: f64,
) -> (bool, bool) {
    if sphere_lower_bound_sq(receptor_residue, ligand_residue) > contact_threshold_sq {
        return (false, false);
    }

    let mut model_contact = false;
    let mut model_clash = false;
    for atom_a in &receptor_residue.all_atoms {
        for atom_b in &ligand_residue.all_atoms {
            let diff = atom_a - atom_b;
            let distance = diff.dot(&diff);
            if distance < contact_threshold_sq {
                model_contact = true;
            }
            if distance < clash_threshold_sq {
                model_clash = true;
            }
            if model_contact && model_clash {
                return (true, true);
            }
        }
    }

    (model_contact, model_clash)
}

pub(crate) fn count_native_contacts_with_collector<C: ContactCollector>(
    receptor: &[ResidueRecord],
    ligand: &[ResidueRecord],
    contact_threshold_sq: f64,
    residue_pairing: ResiduePairing,
    collector: &mut C,
) -> usize {
    let mut contacts = 0;
    // A cheaper test first, with no square root, that only skips pairs the sphere bound below skips too (the margin covers rounding).
    let reach = contact_threshold_sq.sqrt() + 1e-6;
    for (receptor_index, receptor_residue) in receptor.iter().enumerate() {
        for (ligand_index, ligand_residue) in ligand.iter().enumerate() {
            let diff = receptor_residue.sphere_center - ligand_residue.sphere_center;
            let bound = reach + receptor_residue.sphere_radius + ligand_residue.sphere_radius;
            if diff.dot(&diff) > bound * bound {
                continue;
            }
            if !residue_pairing.includes(receptor_residue, ligand_residue) {
                continue;
            }
           if sphere_lower_bound_sq(receptor_residue, ligand_residue)
                > contact_threshold_sq
            {
                continue;
            }

            let mut minimum_distance_sq = f64::INFINITY;
            for receptor_atom in &receptor_residue.all_atoms {
                for ligand_atom in &ligand_residue.all_atoms {
                    let diff = receptor_atom - ligand_atom;
                    minimum_distance_sq =
                        minimum_distance_sq.min(diff.dot(&diff));
                }
            }

            if minimum_distance_sq < contact_threshold_sq {

                contacts += 1;
                collector.native_contact(
                    ResiduePairIndices {
                        receptor: receptor_index,
                        ligand: ligand_index,
                    },
                    minimum_distance_sq.sqrt(),
                );

            }
        }
    }
    contacts
}

pub(crate) fn count_native_contacts(
    receptor: &[ResidueRecord],
    ligand: &[ResidueRecord],
    contact_threshold_sq: f64,
    residue_pairing: ResiduePairing,
) -> usize {
    let mut collector = NoopContactCollector;
    count_native_contacts_with_collector(
        receptor,
        ligand,
        contact_threshold_sq,
        residue_pairing,
        &mut collector,
    )
}

pub(crate) fn compute_stage_stats_with_collector<C: ContactCollector>(
    receptor: &AlignedPartner,
    ligand: &AlignedPartner,
    config: StageContactConfig,
    collector: &mut C,
) -> StageStats {
    let mut contact_stats = ContactStats::default();
    let mut receptor_interface = vec![false; receptor.native.len()];
    let mut ligand_interface = vec![false; ligand.native.len()];
    let mut clashes = 0;

    for (row, (native_receptor, model_receptor)) in receptor
        .native
        .iter()
        .zip(receptor.model.iter())
        .enumerate()
    {
        for (col, (native_ligand, model_ligand)) in
            ligand.native.iter().zip(ligand.model.iter()).enumerate()
        {
            if !config
                .residue_pairing
                .includes(native_receptor, native_ligand)
            {
                continue;
            }
            let (native_contact, native_interface) = native_pair_flags(
                native_receptor,
                native_ligand,
                config.contact_threshold_sq,
                config.interface_threshold_sq,
                config.interface_definition,
            );
            let (model_contact, model_clash) = model_pair_flags(
                model_receptor,
                model_ligand,
                config.contact_threshold_sq,
                config.clash_threshold_sq,
            );

            if native_contact {
                contact_stats.native_contacts += 1;
            }
            if model_contact {
                contact_stats.model_contacts += 1;
                collector.model_contact(ResiduePairIndices {
                    receptor: row,
                    ligand: col,
                });
            }
            if model_contact && native_contact {
                contact_stats.shared_contacts += 1;
                collector.shared_contact(ResiduePairIndices {
                    receptor: row,
                    ligand: col,
                });
            }
            if model_contact && !native_contact {
                contact_stats.nonnative_contacts += 1;
                collector.nonnative_contact(ResiduePairIndices {
                    receptor: row,
                    ligand: col,
                });
            }
            if native_interface {
                receptor_interface[row] = true;
                ligand_interface[col] = true;
            }
            if model_clash {
                clashes += 1;
                collector.clash(ResiduePairIndices {
                    receptor: row,
                    ligand: col,
                });
            }
        }
    }

    StageStats {
        contact_stats,
        clashes,
        receptor_interface,
        ligand_interface,
    }
}

pub(crate) fn compute_stage_stats(
    receptor: &AlignedPartner,
    ligand: &AlignedPartner,
    config: StageContactConfig,
) -> StageStats {
    let mut collector = NoopContactCollector;
    compute_stage_stats_with_collector(receptor, ligand, config, &mut collector)
}

pub(crate) fn interface_mask_against_partner(
    receptor: &[ResidueRecord],
    ligand: &[ResidueRecord],
    interface_threshold_sq: f64,
    interface_definition: InterfaceDefinition,
) -> Vec<bool> {
    let mut mask = vec![false; receptor.len()];
    for (receptor_index, receptor_residue) in receptor.iter().enumerate() {
        mask[receptor_index] = ligand.iter().any(|ligand_residue| {
            native_pair_flags(
                receptor_residue,
                ligand_residue,
                interface_threshold_sq,
                interface_threshold_sq,
                interface_definition,
            )
            .1
        });
    }
    mask
}
