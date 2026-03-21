# dockq-rs

`dockq-rs` is a standalone Rust library for computing DockQ on explicit receptor/ligand chain groups.

Current scope:

- protein and nucleic-acid style backbone RMSD handling
- explicit receptor/ligand chain groups
- `Fnat`, `iRMSD`, `LRMSD`, final `DockQ`
- batch scoring over a directory of model files
- fixture-based tests derived from the legacy Python DockQ repository

Current non-goals:

- automatic chain remapping
- peptide-specific CAPRI mode
- small-molecule graph-isomorphism scoring
- CLI or Python bindings

## Example

```rust
use dockq_rs::{compute_dockq_from_files, DockQConfig, DockQPartners};

let result = compute_dockq_from_files(
    "native.pdb",
    "model.pdb",
    &DockQPartners {
        receptor: "B".into(),
        ligand: "A".into(),
    },
    &DockQConfig::default(),
)?;
```

## Test Data

The `testdata/examples` directory vendors a minimal subset of legacy DockQ fixtures so this crate can be split out into its own repository without depending on the parent `massif` tree.
