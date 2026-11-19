use crate::error::DockQError;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
/// Scoring semantics used by the DockQ pipeline.
pub enum DockQMode {
    /// Standard DockQ for protein and nucleic-acid style interfaces.
    Standard,
    /// CAPRI peptide variant with tighter contact and interface thresholds.
    CapriPeptide,
    /// Small-molecule scoring based on symmetry-corrected ligand LRMSD.
    SmallMolecule,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
/// Which partner group the LRMSD is computed on (the ligand), the other one being superimposed (the receptor).
///
/// Only the LRMSD depends on it: `fnat`, `iRMSD` and clashes are the same either way.
pub enum DockQOrientation {
    /// As the official DockQ in the standard and CAPRI peptide modes: the native group with more residues is the receptor, the
    /// second group (`partners.ligand`) on ties. The small-molecule mode keeps the given ligand.
    #[default]
    Automatic,
    /// `partners.receptor` and `partners.ligand` as given.
    AsGiven,
}

#[derive(Clone, Debug)]
/// Distance thresholds (angstroms) used for DockQ contact and interface detection.
pub struct DockQConfig {
    /// Max atom-atom distance between residues in contact.
    pub contact_cutoff: f64,
    /// Max atom-atom distance between interface residues for iRMSD.
    pub interface_cutoff: f64,
    /// DockQ scoring mode.
    pub mode: DockQMode,
    /// Receptor/ligand designation used for the LRMSD.
    pub orientation: DockQOrientation,
}

impl Default for DockQConfig {
    fn default() -> Self {
        Self {
            contact_cutoff: 5.0,
            interface_cutoff: 10.0,
            mode: DockQMode::Standard,
            orientation: DockQOrientation::Automatic,
        }
    }
}

impl DockQConfig {
    /// CAPRI peptide defaults: 4 A contact cutoff and 8 A CB/CA interface cutoff.
    #[must_use]
    pub fn capri_peptide() -> Self {
        Self {
            contact_cutoff: 4.0,
            interface_cutoff: 8.0,
            mode: DockQMode::CapriPeptide,
            ..Self::default()
        }
    }

    /// Small-molecule defaults: 10 A receptor-interface cutoff and LRMSD scoring.
    #[must_use]
    pub fn small_molecule() -> Self {
        Self {
            mode: DockQMode::SmallMolecule,
            ..Self::default()
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
/// User specified receptor/ligand chain groups.
///
/// Groups must be non-empty. DockQ scoring requires disjoint groups; contact
/// extraction also accepts identical groups for same-chain contact extraction.
///
/// Chain-group parsing follows these rules:
///
/// - If the string contains commas or whitespace, it is split on those
///   separators, which supports multi-character chain identifiers such as
///   `"AA,BB"`.
/// - Otherwise, each character is treated as a separate chain identifier, so
///   `"AB"` means chains `A` and `B`.
pub struct DockQPartners {
    /// Receptor chain group.
    pub receptor: String,
    /// Ligand chain group.
    pub ligand: String,
}

#[derive(Clone, Debug)]
/// DockQ metrics for one scored receptor/ligand interface.
pub struct DockQResult {
    pub dockq: f64,
    pub fnat: f64,
    pub irmsd: f64,
    pub lrmsd: f64,
    /// Native receptor/ligand contacts count before sequence alignment filtering.
    pub native_contacts: usize,
    /// Model receptor/ligand contacts count before sequence alignment filtering.
    pub model_contacts: usize,
    /// Number of model contacts that are also native contacts.
    pub shared_contacts: usize,
    /// Number of model contacts that are not native contacts.
    pub nonnative_contacts: usize,
    /// Model residue pair count with a distance below 2.0 A clash cutoff.
    pub clashes: usize,
    /// The automatic orientation made `partners.receptor` the ligand: the LRMSD is computed on it.
    pub swapped: bool,
}

#[derive(Clone, Debug)]
/// Result of scoring one model inside [`crate::all_dockq`].
pub struct DockQBatchResult {
    /// Single model file name.
    pub model: String,
    /// Score or failure for this model.
    pub result: Result<DockQResult, DockQError>,
}

#[derive(Clone, Debug)]
/// Result of extracting contacts for one interface inside [`crate::all_interfaces_contacts`].
pub struct DockQInterfaceContactsResult {
    /// Scored receptor/ligand interface.
    pub partners: DockQPartners,
    /// Contact extraction result for this interface.
    pub result: Result<Vec<DockQContact>, DockQError>,
}

#[derive(Clone, Debug, PartialEq)]
/// Receptor/ligand residue pair found in one structure.
pub struct DockQContact {
    pub receptor: ResidueKey,
    pub ligand: ResidueKey,
    /// Minimum heavy-atom distance between the residues, in angstroms.
    pub distance: f64,
}

/// Backward-compatible alias for a single-structure contact pair.
pub type DockQNativeContact = DockQContact;

#[derive(Clone, Debug, Eq, PartialEq)]
/// Residue pair tracked across model/native aligned coordinates.
pub struct DockQAlignedContact {
    /// Model's receptor residue.
    pub receptor_model: ResidueKey,
    /// Native's receptor residue matching the model's.
    pub receptor_native: ResidueKey,
    /// Model's ligand residue.
    pub ligand_model: ResidueKey,
    /// Native's ligand residue matching the model's.
    pub ligand_native: ResidueKey,
}

#[derive(Clone, Debug, Default, PartialEq)]
/// Residue-residue contacts considered during DockQ.
///
/// Same size vectors as [`DockQResult`] counts.
pub struct DockQContacts {
    /// All native receptor/ligand contacts found.
    pub native_contacts: Vec<DockQContact>,
    /// All model contacts found between aligned residues.
    pub model_contacts: Vec<DockQAlignedContact>,
    /// Contact shared between model and native.
    pub shared_contacts: Vec<DockQAlignedContact>,
    /// Contact only found in model.
    pub nonnative_contacts: Vec<DockQAlignedContact>,
    /// Model residues clashing with at least one heavy-atom.
    pub clashes: Vec<DockQAlignedContact>,
}

#[derive(Clone, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
/// Residue identifier.
pub struct ResidueKey {
    /// Chain identifier.
    pub chain_id: String,
    /// Author residue number.
    pub residue_number: isize,
    /// Optional insertion code.
    pub insertion_code: Option<String>,
    /// Residue name (e.g.`ALA` or `DG`).
    pub residue_name: String,
}
