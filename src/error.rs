use std::error::Error;
use std::fmt;

#[derive(Clone, Debug)]
/// Errors returned while reading structures or computing DockQ metrics.
pub enum DockQError {
    /// Receptor/ligand partner groups are malformed.
    InvalidPartners(String),
    /// Scoring mode requirements were not met.
    InvalidMode(String),
    /// Required chain not present in native or model structure.
    MissingChain {
        structure_role: &'static str,
        chain_id: String,
    },
    /// Structure file could not be parsed.
    StructureRead { path: String, message: String },
    /// Requested partner group is empty.
    EmptyPartner {
        structure_role: &'static str,
        partner_role: &'static str,
        chain_group: String,
    },
    /// Chain has residues that do not align.
    NoAlignedResidues { chain_id: String },
    /// No receptor/ligand contacts.
    NoNativeContacts,
    /// Required atom subset for RMSD calculation empty.
    EmptyAtomSelection { selection: &'static str },
    /// Native/model RMSD selections produced a different number of atoms.
    AtomCountMismatch {
        selection: &'static str,
        native_atoms: usize,
        model_atoms: usize,
    },
    /// No symmetry-corrected atom mapping could be found for a small molecule.
    NoIsomorphicAtomMapping { ligand_chain: String },
}

impl fmt::Display for DockQError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            DockQError::InvalidPartners(message) => write!(f, "{message}"),
            DockQError::InvalidMode(message) => write!(f, "{message}"),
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
                "no identical aligned residues were found for chain '{chain_id}' between model and native"
            ),
            DockQError::NoNativeContacts => {
                write!(
                    f,
                    "native complex does not contain any native receptor-ligand contacts"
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
                "DockQ {selection} atom selection mismatch (native: {native_atoms}, model: {model_atoms})"
            ),
            DockQError::NoIsomorphicAtomMapping { ligand_chain } => write!(
                f,
                "no symmetry-corrected atom mapping could be found for small-molecule chain '{ligand_chain}'"
            ),
        }
    }
}

impl Error for DockQError {}
