use crate::error::DockQError;

#[derive(Clone, Debug)]
pub struct DockQConfig {
    pub contact_cutoff: f64,
    pub interface_cutoff: f64,
}

impl Default for DockQConfig {
    fn default() -> Self {
        Self {
            contact_cutoff: 5.0,
            interface_cutoff: 10.0,
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DockQPartners {
    pub receptor: String,
    pub ligand: String,
}

#[derive(Clone, Debug)]
pub struct DockQResult {
    pub dockq: f64,
    pub fnat: f64,
    pub irmsd: f64,
    pub lrmsd: f64,
    pub native_contacts: usize,
    pub model_contacts: usize,
    pub shared_contacts: usize,
    pub nonnative_contacts: usize,
    pub clashes: usize,
}

#[derive(Clone, Debug)]
pub struct DockQBatchResult {
    pub model: String,
    pub result: Result<DockQResult, DockQError>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DockQNativeContact {
    pub receptor: ResidueKey,
    pub ligand: ResidueKey,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DockQAlignedContact {
    pub receptor_model: ResidueKey,
    pub receptor_native: ResidueKey,
    pub ligand_model: ResidueKey,
    pub ligand_native: ResidueKey,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct DockQContacts {
    pub native_contacts: Vec<DockQNativeContact>,
    pub model_contacts: Vec<DockQAlignedContact>,
    pub shared_contacts: Vec<DockQAlignedContact>,
    pub nonnative_contacts: Vec<DockQAlignedContact>,
    pub clashes: Vec<DockQAlignedContact>,
}

#[derive(Clone, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct ResidueKey {
    pub chain_id: String,
    pub residue_number: isize,
    pub insertion_code: Option<String>,
    pub residue_name: String,
}
