use std::error::Error;
use std::fmt;

#[derive(Clone, Debug)]
pub enum DockQError {
    InvalidPartners(String),
    MissingChain {
        structure_role: &'static str,
        chain_id: String,
    },
    StructureRead {
        path: String,
        message: String,
    },
    EmptyPartner {
        structure_role: &'static str,
        partner_role: &'static str,
        chain_group: String,
    },
    NoAlignedResidues {
        chain_id: String,
    },
    NoNativeContacts,
    EmptyAtomSelection {
        selection: &'static str,
    },
    AtomCountMismatch {
        selection: &'static str,
        native_atoms: usize,
        model_atoms: usize,
    },
}

impl fmt::Display for DockQError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            DockQError::InvalidPartners(message) => write!(f, "{message}"),
            DockQError::MissingChain {
                structure_role,
                chain_id,
            } => write!(f, "{structure_role} is missing required chain '{chain_id}'"),
            DockQError::StructureRead { path, message } => {
                write!(f, "failed to read structure '{path}': {message}")
            }
            DockQError::EmptyPartner {
                structure_role,
                partner_role,
                chain_group,
            } => write!(
                f,
                "{structure_role} {partner_role} group '{chain_group}' did not yield any residues"
            ),
            DockQError::NoAlignedResidues { chain_id } => write!(
                f,
                "no identical aligned residues were found for chain '{chain_id}' between model and reference"
            ),
            DockQError::NoNativeContacts => {
                write!(
                    f,
                    "reference complex does not contain any native receptor-ligand contacts"
                )
            }
            DockQError::EmptyAtomSelection { selection } => {
                write!(f, "no atoms were available for DockQ {selection}")
            }
            DockQError::AtomCountMismatch {
                selection,
                native_atoms,
                model_atoms,
            } => write!(
                f,
                "DockQ {selection} atom selection mismatch (reference: {native_atoms}, model: {model_atoms})"
            ),
        }
    }
}

impl Error for DockQError {}
