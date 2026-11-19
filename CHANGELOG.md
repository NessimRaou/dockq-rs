# Changelog

## [v0.7.0] - 2026-11-19
### Rust library
- Added `DockQContact::distance` (minimum heavy-atom distance, in angstroms); `DockQContact` and `DockQContacts` no longer derive `Eq`.
- Added `DockQOrientation` through `DockQConfig::orientation` for LRMSD receptor/ligand designation:
  - `Automatic` (default): larger native group as receptor, as in the official DockQ
  - `AsGiven`: partners as given
- Added `DockQResult::swapped` flag.
- HETATM records skipped outside small-molecule mode.
- Bounding-sphere pruning of residue pairs and chain couples in contact extraction.

### Tests suite
In `tests/dockq.rs`:
- Automatic orientation invariance to partners order
- HETATM waters ignored outside small-molecule mode

### Examples and documentation
- Added `examples/contacts_profile.rs` and `examples/parse_options.rs` for parsing/contacts timing

## [v0.4.0] - 2026-03-23
### Rust library
Separate single structure contacts extractions API endpoints:
  - `extract_contacts`
  - `extract_contacts_from_files`
  - `all_interfaces_contacts`
  - `all_interfaces_contacts_from_files`

From native-model comparison API endpoints:
  - `compare_contacts`
  - `compare_contacts_from_files`

With type refactors:
- Added `DockQContact` as the generic single-structure contact pair type.
- Kept `DockQNativeContact` as a backward-compatible alias for single-structure contact pairs.

### Tests suite
In `tests/dockq.rs`:
- Added synthetic coverage for single-structure contact extraction through `extract_contacts_from_files`.
- Moved native-vs-model contact comparison assertions to `compare_contacts_from_files`.
- Updated all-interfaces extraction coverage to validate single-structure interface discovery and per-interface empty contact sets.

## [v0.3.0] - 2026-03-22
### Rust library
- Added all-interfaces contact extraction APIs:
  - `all_interfaces_contacts`
  - `all_interfaces_contacts_from_files`
- Added `DockQInterfaceContactsResult` to return each interface `partners` pair alongside its contact extraction `result`.

### Tests suite
In `tests/dockq.rs`:
- Added synthetic three-chain interface fixtures validating discovered pair ordering (`A/B`, `A/C`, `B/C`) and per-interface contact extraction behavior.
- Added parity coverage ensuring `all_interfaces_contacts_from_files` matches in-memory `all_interfaces_contacts`.

## [v0.2.0] - 2026-03-22
### Rust library
- CAPRI peptide scoring specificities:
  - different interface thresholds
  - CB/CA-based interface residue selection for iRMSD
- Small-molecule scoring specificities:
  - symmetry-corrected ligand LRMSD after receptor-interface superposition
  - mmCIF `label_asym_id` normalization for file-based ligand chain selection
- Added `DockQMode` support through `DockQConfig` for:
  - standard DockQ
  - `capri_peptide()` scoring
  - `small_molecule()` scoring

### Tests suite
In `tests/dockq.rs`:
- CAPRI peptide scoring
- Synthetic small-molecule mmCIF scoring
- Synthetic CAPRI and small-molecule fixtures

### Examples and documentation
- Added README examples for `DockQConfig::capri_peptide()` and `DockQConfig::small_molecule()`

## [v0.1.0] - 2026-03-21
### Rust library
API endpoints exposed in src/lib.rs:
- `all_dockq`
- `compute_dockq`
- `compute_dockq_from_files`
- `extract_contacts`
- `extract_contacts_from_files`

### Tests suite
- Library's tests defined in `tests/dockq.rs`
- Test data to test on located at `testdata/`
