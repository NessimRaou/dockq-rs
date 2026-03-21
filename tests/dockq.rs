use std::fs;
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

use dockq_rs::{
    all_dockq, compute_dockq_from_files, extract_contacts_from_files, DockQConfig, DockQPartners,
    ResidueKey,
};
use serde::Deserialize;

#[derive(Debug, Deserialize)]
struct RegressionExpected {
    best_dockq: f64,
    #[serde(rename = "best_result")]
    best_result: std::collections::HashMap<String, RegressionInterfaceExpected>,
}

#[derive(Debug, Deserialize)]
struct RegressionInterfaceExpected {
    #[serde(rename = "DockQ")]
    dockq: f64,
    #[serde(rename = "iRMSD")]
    irmsd: f64,
    #[serde(rename = "LRMSD")]
    lrmsd: f64,
    fnat: f64,
    nat_correct: usize,
    nat_total: usize,
    nonnat_count: usize,
    model_total: usize,
    clashes: usize,
}

#[derive(Debug, Deserialize)]
struct BatchExpected {
    model: Vec<String>,
    native: String,
    best_dockq: Vec<f64>,
    #[serde(rename = "best_result")]
    best_result: std::collections::HashMap<String, BatchInterfaceExpected>,
}

#[derive(Debug, Deserialize)]
struct BatchInterfaceExpected {
    #[serde(rename = "DockQ")]
    dockq: Vec<f64>,
    #[serde(rename = "iRMSD")]
    irmsd: Vec<f64>,
    #[serde(rename = "LRMSD")]
    lrmsd: Vec<f64>,
    fnat: Vec<f64>,
}

fn fixture(path: &str) -> String {
    let full_path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(path);
    assert!(
        full_path.exists(),
        "missing test fixture: {}",
        full_path.display()
    );
    full_path.to_string_lossy().into_owned()
}

fn default_config() -> DockQConfig {
    DockQConfig::default()
}

fn read_json<T: for<'de> Deserialize<'de>>(path: &str) -> T {
    let full_path = fixture(path);
    let content = std::fs::read_to_string(&full_path)
        .unwrap_or_else(|err| panic!("failed to read {}: {}", full_path, err));
    serde_json::from_str(&content)
        .unwrap_or_else(|err| panic!("failed to parse {}: {}", full_path, err))
}

fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    let delta = (actual - expected).abs();
    assert!(
        delta <= tolerance,
        "expected {expected:.12}, got {actual:.12}, delta {delta:.12} > tolerance {tolerance:.12}"
    );
}

fn atom_line(
    serial: usize,
    atom_name: &str,
    residue_name: &str,
    chain_id: &str,
    residue_number: usize,
    x: f64,
    y: f64,
    z: f64,
    element: &str,
) -> String {
    format!(
        "ATOM  {serial:>5} {atom_name:<4} {residue_name:>3} {chain_id:>1}{residue_number:>4}    {x:>8.3}{y:>8.3}{z:>8.3}  1.00 20.00           {element:>2}"
    )
}

fn residue_atoms(center_z: f64) -> [(&'static str, &'static str, f64); 4] {
    [
        ("N", "N", center_z - 0.6),
        ("CA", "C", center_z),
        ("C", "C", center_z + 0.6),
        ("O", "O", center_z + 1.0),
    ]
}

fn write_synthetic_contact_fixture(
    path: &std::path::Path,
    receptor_centers: &[(&str, usize, f64)],
    ligand_center: f64,
) {
    let mut serial = 1;
    let mut lines = Vec::new();

    for (residue_name, residue_number, center_z) in receptor_centers {
        for (atom_name, element, z) in residue_atoms(*center_z) {
            lines.push(atom_line(
                serial,
                atom_name,
                residue_name,
                "A",
                *residue_number,
                0.0,
                0.0,
                z,
                element,
            ));
            serial += 1;
        }
    }
    lines.push("TER".to_string());
    for (atom_name, element, z) in residue_atoms(ligand_center) {
        lines.push(atom_line(
            serial, atom_name, "GLY", "B", 1, 0.0, 0.0, z, element,
        ));
        serial += 1;
    }
    lines.push("TER".to_string());
    lines.push("END".to_string());

    fs::write(path, lines.join("\n") + "\n").expect("write synthetic PDB");
}

#[test]
fn match_fixture_reports_perfect_interface_metrics_with_one_clash() {
    let result = compute_dockq_from_files(
        &fixture("testdata/match/native.pdb"),
        &fixture("testdata/match/model.pdb"),
        &DockQPartners {
            receptor: "B".to_string(),
            ligand: "A".to_string(),
        },
        &default_config(),
    )
    .expect("match fixture DockQ computation should succeed");

    assert_close(result.dockq, 1.0, 1e-12);
    assert_close(result.fnat, 1.0, 1e-12);
    assert_close(result.irmsd, 0.0, 1e-12);
    assert_close(result.lrmsd, 0.0, 1e-12);
    assert_eq!(result.nonnative_contacts, 0);
    assert_eq!(result.clashes, 1);
}

#[test]
fn regression_fixture_matches_frozen_expected_values() {
    let expected: RegressionExpected = read_json("testdata/regression/expected.json");
    let expected_interface = expected
        .best_result
        .get("AB")
        .expect("regression expected data should contain AB interface");

    let result = compute_dockq_from_files(
        &fixture("testdata/regression/native.pdb"),
        &fixture("testdata/regression/model.pdb"),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("regression DockQ computation should succeed");

    assert_close(result.dockq, expected.best_dockq, 1e-6);
    assert_close(result.dockq, expected_interface.dockq, 1e-6);
    assert_close(result.fnat, expected_interface.fnat, 1e-6);
    assert_close(result.irmsd, expected_interface.irmsd, 1e-6);
    assert_close(result.lrmsd, expected_interface.lrmsd, 1e-6);
    assert_eq!(result.native_contacts, expected_interface.nat_total);
    assert_eq!(result.model_contacts, expected_interface.model_total);
    assert_eq!(result.shared_contacts, expected_interface.nat_correct);
    assert_eq!(result.nonnative_contacts, expected_interface.nonnat_count);
    assert_eq!(result.clashes, expected_interface.clashes);
}

#[test]
fn parity_fixture_produces_same_scores_for_pdb_and_mmcif_reference_inputs() {
    let partners = DockQPartners {
        receptor: "A".to_string(),
        ligand: "B".to_string(),
    };

    let pdb_result = compute_dockq_from_files(
        &fixture("testdata/parity/native.pdb"),
        &fixture("testdata/parity/model.pdb"),
        &partners,
        &default_config(),
    )
    .expect("PDB reference DockQ computation should succeed");

    let cif_result = compute_dockq_from_files(
        &fixture("testdata/parity/native.cif"),
        &fixture("testdata/parity/model.pdb"),
        &partners,
        &default_config(),
    )
    .expect("mmCIF reference DockQ computation should succeed");

    assert_close(pdb_result.dockq, cif_result.dockq, 1e-6);
    assert_close(pdb_result.fnat, cif_result.fnat, 1e-6);
    assert_close(pdb_result.irmsd, cif_result.irmsd, 1e-6);
    assert_close(pdb_result.lrmsd, cif_result.lrmsd, 1e-6);
    assert_eq!(pdb_result.native_contacts, cif_result.native_contacts);
    assert_eq!(pdb_result.model_contacts, cif_result.model_contacts);
    assert_eq!(pdb_result.shared_contacts, cif_result.shared_contacts);
    assert_eq!(pdb_result.nonnative_contacts, cif_result.nonnative_contacts);
    assert_eq!(pdb_result.clashes, cif_result.clashes);
}

#[test]
fn batch_fixture_preserves_order_and_matches_batch_dockq_values() {
    let expected: BatchExpected = read_json("testdata/batch/expected.json");
    let expected_interface = expected
        .best_result
        .get("AB")
        .expect("batch expected data should contain AB interface");

    let results = all_dockq(
        &fixture(&format!("testdata/{}", expected.native)),
        &expected.model,
        &fixture("testdata/batch/models"),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("batch DockQ computation should succeed");

    assert_eq!(results.len(), expected.model.len());

    for (index, batch_result) in results.iter().enumerate() {
        assert_eq!(batch_result.model, expected.model[index]);
        let result = batch_result.result.as_ref().unwrap_or_else(|err| {
            panic!("batch result {} failed unexpectedly: {}", index + 1, err)
        });

        assert_close(result.dockq, expected.best_dockq[index], 1e-5);
        assert_close(result.dockq, expected_interface.dockq[index], 1e-5);
        assert_close(result.fnat, expected_interface.fnat[index], 1e-12);
        assert_close(result.irmsd, expected_interface.irmsd[index], 1e-5);
        assert_close(result.lrmsd, expected_interface.lrmsd[index], 5e-5);
    }
}

#[test]
fn batch_outlier_model_73_matches_python_reference_irmsd() {
    let expected: RegressionExpected = read_json("testdata/batch/dockq_results/res_73.json");
    let expected_interface = expected
        .best_result
        .get("AB")
        .expect("batch outlier expected data should contain AB interface");

    let result = compute_dockq_from_files(
        &fixture("testdata/batch/reference.cif"),
        &fixture("testdata/batch/models/model_73.pdb"),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("batch outlier DockQ computation should succeed");

    assert_close(result.dockq, expected.best_dockq, 1e-6);
    assert_close(result.irmsd, expected_interface.irmsd, 1e-6);
    assert_close(result.lrmsd, expected_interface.lrmsd, 1e-4);
    assert_close(result.fnat, expected_interface.fnat, 1e-12);
}

#[test]
fn batch_reflection_axis_outlier_model_29_matches_python_reference_irmsd() {
    let expected: RegressionExpected = read_json("testdata/batch/dockq_results/res_29.json");
    let expected_interface = expected
        .best_result
        .get("AB")
        .expect("batch reflection-axis expected data should contain AB interface");

    let result = compute_dockq_from_files(
        &fixture("testdata/batch/reference.cif"),
        &fixture("testdata/batch/models/model_29.cif"),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("batch reflection-axis DockQ computation should succeed");

    assert_close(result.dockq, expected.best_dockq, 1e-6);
    assert_close(result.irmsd, expected_interface.irmsd, 2e-6);
    assert_close(result.lrmsd, expected_interface.lrmsd, 1e-4);
    assert_close(result.fnat, expected_interface.fnat, 1e-12);
}

#[test]
fn fnat_uses_full_native_contact_denominator_before_alignment() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path = std::env::temp_dir().join(format!("dockq_fnat_native_{unique}.pdb"));
    let model_path = std::env::temp_dir().join(format!("dockq_fnat_model_{unique}.pdb"));

    // The native has two true contacts, but the model only preserves one aligned contact.
    write_synthetic_contact_fixture(&native_path, &[("GLY", 1, 4.0), ("ALA", 2, 0.0)], 2.0);
    write_synthetic_contact_fixture(&model_path, &[("ALA", 2, 0.0)], 2.0);

    let result = compute_dockq_from_files(
        &native_path.to_string_lossy(),
        &model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("synthetic DockQ computation should succeed");

    let _ = fs::remove_file(&native_path);
    let _ = fs::remove_file(&model_path);

    println!(
        "dockq={:.6} fnat={:.6} native_contacts={} shared_contacts={} model_contacts={}",
        result.dockq,
        result.fnat,
        result.native_contacts,
        result.shared_contacts,
        result.model_contacts
    );

    assert_eq!(result.native_contacts, 2);
    assert_eq!(result.shared_contacts, 1);
    assert_eq!(result.model_contacts, 1);
    assert_close(result.fnat, 0.5, 1e-12);
    assert_close(result.irmsd, 0.0, 1e-12);
    assert_close(result.lrmsd, 0.0, 1e-12);
    assert_close(result.dockq, 5.0 / 6.0, 1e-7);
}

#[test]
fn extracted_contacts_return_actual_residue_pairs_for_synthetic_case() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path = std::env::temp_dir().join(format!("dockq_contacts_native_{unique}.pdb"));
    let model_path = std::env::temp_dir().join(format!("dockq_contacts_model_{unique}.pdb"));

    write_synthetic_contact_fixture(&native_path, &[("GLY", 1, 4.0), ("ALA", 2, 0.0)], 2.0);
    write_synthetic_contact_fixture(&model_path, &[("ALA", 2, 0.0)], 2.0);

    let contacts = extract_contacts_from_files(
        &native_path.to_string_lossy(),
        &model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("synthetic contact extraction should succeed");

    let _ = fs::remove_file(&native_path);
    let _ = fs::remove_file(&model_path);

    assert_eq!(contacts.native_contacts.len(), 2);
    assert_eq!(contacts.model_contacts.len(), 1);
    assert_eq!(contacts.shared_contacts.len(), 1);
    assert_eq!(contacts.nonnative_contacts.len(), 0);
    assert_eq!(contacts.clashes.len(), 1);

    assert_eq!(
        contacts.native_contacts[0].receptor,
        ResidueKey {
            chain_id: "A".to_string(),
            residue_number: 1,
            insertion_code: None,
            residue_name: "GLY".to_string(),
        }
    );
    assert_eq!(
        contacts.native_contacts[1].receptor,
        ResidueKey {
            chain_id: "A".to_string(),
            residue_number: 2,
            insertion_code: None,
            residue_name: "ALA".to_string(),
        }
    );
    assert_eq!(
        contacts.shared_contacts[0].receptor_model,
        ResidueKey {
            chain_id: "A".to_string(),
            residue_number: 2,
            insertion_code: None,
            residue_name: "ALA".to_string(),
        }
    );
    assert_eq!(
        contacts.shared_contacts[0].receptor_native,
        ResidueKey {
            chain_id: "A".to_string(),
            residue_number: 2,
            insertion_code: None,
            residue_name: "ALA".to_string(),
        }
    );
    assert_eq!(
        contacts.shared_contacts[0].ligand_model,
        ResidueKey {
            chain_id: "B".to_string(),
            residue_number: 1,
            insertion_code: None,
            residue_name: "GLY".to_string(),
        }
    );
}

#[test]
fn extracted_contact_set_sizes_match_reported_counts() {
    let result = compute_dockq_from_files(
        &fixture("testdata/regression/native.pdb"),
        &fixture("testdata/regression/model.pdb"),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("regression DockQ computation should succeed");
    let contacts = extract_contacts_from_files(
        &fixture("testdata/regression/native.pdb"),
        &fixture("testdata/regression/model.pdb"),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("regression contact extraction should succeed");

    assert_eq!(contacts.native_contacts.len(), result.native_contacts);
    assert_eq!(contacts.model_contacts.len(), result.model_contacts);
    assert_eq!(contacts.shared_contacts.len(), result.shared_contacts);
    assert_eq!(contacts.nonnative_contacts.len(), result.nonnative_contacts);
    assert_eq!(contacts.clashes.len(), result.clashes);
}
