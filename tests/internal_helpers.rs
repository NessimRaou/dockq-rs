use std::path::PathBuf;

use dockq_rs::{compute_dockq_from_files, DockQConfig, DockQError, DockQPartners};

fn fixture(path: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join(path)
        .to_string_lossy()
        .into_owned()
}

#[test]
fn perfect_match_fixture_still_scores_one() {
    let score = compute_dockq_from_files(
        &fixture("testdata/match/native.pdb"),
        &fixture("testdata/match/model.pdb"),
        &DockQPartners {
            receptor: "B".to_string(),
            ligand: "A".to_string(),
        },
        &DockQConfig::default(),
    )
    .expect("match fixture should score successfully");

    assert!((score.dockq - 1.0).abs() < 1e-12);
}

#[test]
fn overlapping_partner_groups_are_rejected() {
    let err = compute_dockq_from_files(
        &fixture("testdata/match/native.pdb"),
        &fixture("testdata/match/model.pdb"),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "A".to_string(),
        },
        &DockQConfig::default(),
    )
    .expect_err("same chain in receptor and ligand should fail");

    assert!(matches!(err, DockQError::InvalidPartners(_)));
}
