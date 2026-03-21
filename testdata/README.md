# Test Data

This directory contains the standalone fixture set used to validate `dockq-rs`.

The fixtures are intentionally small, explicit, and independently curated. They are meant to validate the behavior of the Rust implementation without tying the project identity to another implementation's repository layout or bundled examples.

## Layout

The fixture set is organized into four groups:

- `match/`
- `regression/`
- `parity/`
- `batch/`

Each group is designed around one testing goal and keeps the required files close to the assertions that depend on them.

## `match/`

This fixture contains a minimal two-partner complex where the model and reference represent the same interface geometry.

Files provided:

- `match/native.pdb`
- `match/model.pdb`

Expected properties:

- both files contain the same explicit receptor and ligand chains
- residue numbering and atom naming are consistent between model and reference
- the interface geometry is identical, or identical to within floating-point noise
- the fixture intentionally contains one clash

This fixture is used to confirm the matched-interface path:

- `DockQ = 1.0`
- `Fnat = 1.0`
- `iRMSD = 0.0`
- `LRMSD = 0.0`
- `nonnative_contacts = 0`
- `clashes = 1`

## `regression/`

This fixture contains a realistic but non-perfect receptor-ligand example used as the main numeric regression case.

Files provided:

- `regression/native.pdb`
- `regression/model.pdb`
- `regression/expected.json`

Expected properties:

- the receptor and ligand chain groups are explicit and stable
- the model is close enough to the native structure to define a meaningful interface
- the pose is imperfect, so all submetrics exercise real scoring logic

`expected.json` stores the frozen expected values used by the tests:

- `DockQ`
- `Fnat`
- `iRMSD`
- `LRMSD`
- `native_contacts`
- `model_contacts`
- `shared_contacts`
- `nonnative_contacts`
- `clashes`

The values in this file are treated as the canonical regression target for the current scoring contract.

## `parity/`

This fixture validates format parity between PDB and mmCIF reference inputs.

Files provided:

- `parity/native.pdb`
- `parity/native.cif`
- `parity/model.pdb`

Expected properties:

- `native.pdb` and `native.cif` describe the same reference structure
- chain identifiers and residue identifiers are preserved across formats
- scoring the same model against either reference yields the same result within tolerance

This fixture is used to ensure that parser choice does not change:

- `DockQ`
- `Fnat`
- `iRMSD`
- `LRMSD`
- contact counts
- clash counts

## `batch/`

This fixture validates the batch scoring API.

Files provided:

- `batch/reference.cif`
- `batch/models/`
- `batch/expected.json`
- `batch/dockq_results/`

The batch expected data was produced from the standalone generator script:

- `generate_batch_expected.sh`

The generation flow is:

1. iterate over model indices `1..75`
2. resolve the unique corresponding file in `batch/models/` matching `model_<n>.*`
3. run the external `DockQ` CLI once per model against `batch/reference.cif`
4. write each raw JSON output to `batch/dockq_results/res_<n>.json`
5. combine the 75 per-model JSON files into the single aggregated `batch/expected.json`

The aggregation step applies the following rules:

- fields that are identical across all 75 individual JSON outputs are collapsed to a single scalar or object value
- fields that vary across models are stored as arrays ordered by model index
- if a record contains a `model` field, it is normalized to the basename before aggregation

As a result, `batch/expected.json` is not a hand-authored summary. It is a frozen aggregate of raw external DockQ outputs.

`batch/models/` contains a small set of model files that exercise directory-style scoring. At minimum it includes:

- one perfect or near-perfect model
- one non-perfect but valid model

Optionally it may also include:

- one malformed or incomplete model for future failure-path tests

`batch/expected.json` records the expected model-level outcomes for the models currently included in the directory, as derived from the individual files in `batch/dockq_results/`.

This fixture is used to verify:

- deterministic model ordering assumptions in the tests
- preservation of model filenames in results
- successful scoring across multiple inputs
- stable expected values for selected batch entries
- compatibility with a frozen external-reference batch snapshot

For test validation purposes, `batch/expected.json` should be treated as follows:

- as a regression artifact, not as the authoritative definition of DockQ semantics
- as a frozen snapshot of the external `DockQ` CLI outputs for the exact current contents of `batch/reference.cif` and `batch/models/`
- as order-sensitive wherever arrays are used, with array position `n - 1` corresponding to `model_<n>.*`
- as the source of expected values for batch-level regression tests when checking fields that were intentionally preserved from the external outputs

Tests should therefore:

- compare against `batch/expected.json` only after resolving models in the same index order used by the generator
- use the aggregated values exactly as stored, rather than recomputing or reformatting them during the assertion step
- prefer validating stable reported fields that matter to the Rust batch contract
- treat mismatches as either:
  - a real regression in `dockq-rs`, or
  - a sign that the batch fixtures or generator-derived expectations were changed and must be regenerated together

When the batch reference, batch model set, or generation logic changes, the expected batch snapshot must be regenerated by rerunning `generate_batch_expected.sh`.

## Provenance

Each fixture set is documented as self-provided test data for `dockq-rs`.

The intent is:

- to keep the crate independently testable
- to make the origin of the structures explicit
- to allow the crate to be split into its own repository without depending on another project's bundled examples

For every fixture group, the accompanying metadata should make it clear whether the structure is:

- synthetic and hand-curated
- derived from a public structure and trimmed for testing
- converted between formats for parser parity testing
- frozen from external DockQ CLI outputs for regression comparison

## Metadata Conventions

Each fixture group is expected to carry enough metadata to reproduce or understand the test.

The recommended metadata fields are:

- `name`
- `description`
- `reference_structure`
- `model_structure` or `models`
- `receptor_chains`
- `ligand_chains`
- `source`
- `notes`

For regression-bearing fixtures, also include:

- `DockQ`
- `Fnat`
- `iRMSD`
- `LRMSD`
- `native_contacts`
- `model_contacts`
- `shared_contacts`
- `nonnative_contacts`
- `clashes`

## Current Test Expectations

The test suite assumes that this directory already provides enough data to cover:

- one exact-score matched case with a single clash
- one realistic numeric regression case
- one PDB/mmCIF parity case
- one batch API case

Additional optional fixtures may also be present for:

- missing-chain errors
- no-native-interface errors
- residue-alignment edge cases

## Maintenance Notes

When updating fixture files:

- keep receptor and ligand chain groups explicit
- avoid unnecessarily large structures
- prefer stable residue numbering and atom naming
- update the corresponding expected values when the fixture meaning changes
- document any provenance or conversion step that would not be obvious from the files alone
- if `batch/reference.cif`, `batch/models/`, or `generate_batch_expected.sh` changes, regenerate `batch/expected.json` from `batch/dockq_results/` rather than editing it manually

This directory is intended to be readable as part of a standalone crate, so every fixture should remain understandable without referring back to the parent `massif` repository.
