# dockq-rs

`dockq-rs` is a standalone Rust library for computing DockQ on explicit receptor/ligand chain groups.

## Goals
### Current scope:

- protein and nucleic-acid style backbone RMSD handling
- explicit receptor/ligand chain groups
- standard DockQ plus peptide-specific CAPRI thresholds
- symmetry-corrected small-molecule LRMSD scoring
- `Fnat`, `iRMSD`, `LRMSD`, final `DockQ`
- batch scoring over a directory of model files

### Mid-term goals:
- CLI or Python bindings

### Current non-goals:
- automatic chain remapping

## Example

```rust,no_run
use dockq_rs::{compute_dockq_from_files, DockQConfig, DockQPartners};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
let result = compute_dockq_from_files(
    "native.pdb",
    "model.pdb",
    &DockQPartners {
        receptor: "B".into(),
        ligand: "A".into(),
    },
    &DockQConfig::default(),
)?;
# Ok(())
# }
```

### CAPRI peptide example

```rust,no_run
use dockq_rs::{compute_dockq_from_files, DockQConfig, DockQPartners};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
let result = compute_dockq_from_files(
    "native_peptide_complex.pdb",
    "model_peptide_complex.pdb",
    &DockQPartners {
        receptor: "A".into(),
        ligand: "P".into(),
    },
    &DockQConfig::capri_peptide(),
)?;
# Ok(())
# }
```

### Small-molecule example

```rust,no_run
use dockq_rs::{compute_dockq_from_files, DockQConfig, DockQPartners};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
let result = compute_dockq_from_files(
    "native_ligand_complex.cif",
    "model_ligand_complex.cif",
    &DockQPartners {
        receptor: "A".into(),
        ligand: "LIG".into(),
    },
    &DockQConfig::small_molecule(),
)?;
# Ok(())
# }
```

