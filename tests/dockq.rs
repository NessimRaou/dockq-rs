use std::fs;
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

use dockq_rs::{
    all_dockq, all_interfaces_contacts, all_interfaces_contacts_from_files,
    compare_contacts_from_files, compute_dockq_from_files, extract_contacts_from_files,
    DockQConfig, DockQOrientation, DockQPartners, ResidueKey,
};
use pdbtbx::{ReadOptions, StrictnessLevel};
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

#[allow(clippy::too_many_arguments)]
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
    structure_line(
        "ATOM",
        serial,
        atom_name,
        residue_name,
        chain_id,
        residue_number,
        x,
        y,
        z,
        element,
    )
}

#[allow(clippy::too_many_arguments)]
fn structure_line(
    record_name: &str,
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
        "{record_name:<6}{serial:>5} {atom_name:<4} {residue_name:>3} {chain_id:>1}{residue_number:>4}    {x:>8.3}{y:>8.3}{z:>8.3}  1.00 20.00           {element:>2}"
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

fn write_single_chain_contact_fixture(path: &std::path::Path) {
    let mut chain_a = Vec::new();
    let mut serial = 1;
    append_residue(
        &mut chain_a,
        &mut serial,
        "ATOM",
        "GLY",
        "A",
        1,
        &[("CA", "C", 0.0, 0.0, 0.0)],
    );
    append_residue(
        &mut chain_a,
        &mut serial,
        "ATOM",
        "ALA",
        "A",
        2,
        &[("CA", "C", 0.0, 0.0, 4.0)],
    );
    append_residue(
        &mut chain_a,
        &mut serial,
        "ATOM",
        "SER",
        "A",
        3,
        &[("CA", "C", 0.0, 0.0, 20.0)],
    );

    write_structure_fixture(path, &[chain_a]);
}

fn append_residue(
    lines: &mut Vec<String>,
    serial: &mut usize,
    record_name: &str,
    residue_name: &str,
    chain_id: &str,
    residue_number: usize,
    atoms: &[(&str, &str, f64, f64, f64)],
) {
    for (atom_name, element, x, y, z) in atoms {
        lines.push(structure_line(
            record_name,
            *serial,
            atom_name,
            residue_name,
            chain_id,
            residue_number,
            *x,
            *y,
            *z,
            element,
        ));
        *serial += 1;
    }
}

fn write_structure_fixture(path: &std::path::Path, residue_blocks: &[Vec<String>]) {
    let mut lines = Vec::new();
    for block in residue_blocks {
        lines.extend(block.iter().cloned());
        lines.push("TER".to_string());
    }
    lines.push("END".to_string());
    fs::write(path, lines.join("\n") + "\n").expect("write synthetic structure");
}

fn read_pdb_fixture(path: &str) -> pdbtbx::PDB {
    let mut options = ReadOptions::default();
    options.set_level(StrictnessLevel::Loose);
    options
        .read(path)
        .unwrap_or_else(|errors| panic!("failed to read {}: {:?}", path, errors))
        .0
}

fn write_three_chain_interface_fixture(path: &std::path::Path) {
    let mut chain_a = Vec::new();
    let mut chain_b = Vec::new();
    let mut chain_c = Vec::new();
    let mut serial = 1;

    append_residue(
        &mut chain_a,
        &mut serial,
        "ATOM",
        "GLY",
        "A",
        1,
        &[("CA", "C", 0.0, 0.0, 0.0)],
    );
    append_residue(
        &mut chain_b,
        &mut serial,
        "ATOM",
        "GLY",
        "B",
        1,
        &[("CA", "C", 0.0, 0.0, 4.0)],
    );
    append_residue(
        &mut chain_c,
        &mut serial,
        "ATOM",
        "GLY",
        "C",
        1,
        &[("CA", "C", 0.0, 0.0, 30.0)],
    );

    write_structure_fixture(path, &[chain_a, chain_b, chain_c]);
}

#[allow(clippy::too_many_arguments)]
fn atom_site_line(
    group: &str,
    atom_id: usize,
    element: &str,
    atom_name: &str,
    residue_name: &str,
    label_asym_id: &str,
    x: f64,
    y: f64,
    z: f64,
    auth_asym_id: &str,
) -> String {
    format!(
        "{group} {atom_id} {element} {atom_name} . {residue_name} {label_asym_id} 1 ? {x:.3} {y:.3} {z:.3} 1.00 20.00 ? 1 {auth_asym_id}"
    )
}

fn write_small_molecule_mmcif_fixture(path: &std::path::Path, ligand_x_shift: f64) {
    let lines = vec![
        "data_small_molecule".to_string(),
        "#".to_string(),
        "loop_".to_string(),
        "_atom_site.group_PDB".to_string(),
        "_atom_site.id".to_string(),
        "_atom_site.type_symbol".to_string(),
        "_atom_site.label_atom_id".to_string(),
        "_atom_site.label_alt_id".to_string(),
        "_atom_site.label_comp_id".to_string(),
        "_atom_site.label_asym_id".to_string(),
        "_atom_site.label_seq_id".to_string(),
        "_atom_site.pdbx_PDB_ins_code".to_string(),
        "_atom_site.Cartn_x".to_string(),
        "_atom_site.Cartn_y".to_string(),
        "_atom_site.Cartn_z".to_string(),
        "_atom_site.occupancy".to_string(),
        "_atom_site.B_iso_or_equiv".to_string(),
        "_atom_site.pdbx_formal_charge".to_string(),
        "_atom_site.auth_seq_id".to_string(),
        "_atom_site.auth_asym_id".to_string(),
        atom_site_line("ATOM", 1, "C", "CA", "ALA", "A", 0.0, 0.0, 0.0, "A"),
        atom_site_line(
            "HETATM",
            2,
            "O",
            "O1",
            "LIG",
            "L",
            ligand_x_shift,
            0.0,
            2.0,
            "A",
        ),
        atom_site_line(
            "HETATM",
            3,
            "C",
            "C1",
            "LIG",
            "L",
            -1.2 + ligand_x_shift,
            0.0,
            2.0,
            "A",
        ),
        atom_site_line(
            "HETATM",
            4,
            "C",
            "C2",
            "LIG",
            "L",
            1.2 + ligand_x_shift,
            0.0,
            2.0,
            "A",
        ),
        "#".to_string(),
    ];
    fs::write(path, lines.join("\n") + "\n").expect("write synthetic mmCIF");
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
fn automatic_orientation_computes_lrmsd_on_the_same_group_whatever_the_order() {
    let score = |receptor: &str, ligand: &str, orientation: DockQOrientation| {
        compute_dockq_from_files(
            &fixture("testdata/regression/native.pdb"),
            &fixture("testdata/regression/model.pdb"),
            &DockQPartners {
                receptor: receptor.to_string(),
                ligand: ligand.to_string(),
            },
            &DockQConfig {
                orientation,
                ..DockQConfig::default()
            },
        )
        .expect("regression DockQ computation should succeed")
    };
    let automatic_ab = score("A", "B", DockQOrientation::Automatic);
    let automatic_ba = score("B", "A", DockQOrientation::Automatic);
    let given_ab = score("A", "B", DockQOrientation::AsGiven);
    let given_ba = score("B", "A", DockQOrientation::AsGiven);

    assert_ne!(automatic_ab.swapped, automatic_ba.swapped);
    assert!(!given_ab.swapped && !given_ba.swapped);
    // Swapped partners sum the same interface atoms in another order: equal up to rounding.
    assert_eq!(automatic_ab.lrmsd, automatic_ba.lrmsd);
    assert_close(automatic_ab.dockq, automatic_ba.dockq, 1e-9);
    let (kept, other) = if automatic_ab.swapped {
        (&given_ba, &given_ab)
    } else {
        (&given_ab, &given_ba)
    };
    assert_eq!(automatic_ab.lrmsd, kept.lrmsd);
    assert_ne!(kept.lrmsd, other.lrmsd);
    for result in [&automatic_ba, &given_ab, &given_ba] {
        assert_eq!(result.fnat, automatic_ab.fnat);
        assert_close(result.irmsd, automatic_ab.irmsd, 1e-9);
        assert_eq!(result.clashes, automatic_ab.clashes);
    }
}

#[test]
fn hetatm_waters_in_native_are_ignored_outside_small_molecule_mode() {
    let expected: RegressionExpected = read_json("testdata/regression/expected.json");
    let expected_interface = expected
        .best_result
        .get("AB")
        .expect("regression expected data should contain AB interface");
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path = std::env::temp_dir().join(format!("dockq_hetatm_native_{unique}.pdb"));

    // One water per ligand residue, in the receptor chain and 1 A from its CA: in contact with the ligand if HETATM records were read.
    let native = fs::read_to_string(fixture("testdata/regression/native.pdb"))
        .expect("regression native should be readable");
    let waters: Vec<String> = native
        .lines()
        .filter(|line| {
            line.starts_with("ATOM") && &line[21..22] == "B" && line[12..16].trim() == "CA"
        })
        .enumerate()
        .map(|(index, line)| {
            let coordinate = |range: std::ops::Range<usize>| -> f64 {
                line[range]
                    .trim()
                    .parse()
                    .expect("CA coordinate should parse")
            };
            structure_line(
                "HETATM",
                90_000 + index,
                "O",
                "HOH",
                "A",
                9_000 + index,
                coordinate(30..38) + 1.0,
                coordinate(38..46),
                coordinate(46..54),
                "O",
            )
        })
        .collect();
    assert!(!waters.is_empty());
    let mut with_waters: Vec<&str> = native
        .lines()
        .filter(|line| !line.starts_with("END"))
        .collect();
    with_waters.extend(waters.iter().map(String::as_str));
    with_waters.push("END");
    fs::write(&native_path, with_waters.join("\n") + "\n")
        .expect("native with waters should be written");

    let partners = DockQPartners {
        receptor: "A".to_string(),
        ligand: "B".to_string(),
    };
    let result = compute_dockq_from_files(
        native_path.to_str().expect("temp path should be UTF-8"),
        &fixture("testdata/regression/model.pdb"),
        &partners,
        &default_config(),
    );
    let contacts = compare_contacts_from_files(
        native_path.to_str().expect("temp path should be UTF-8"),
        &fixture("testdata/regression/model.pdb"),
        &partners,
        &default_config(),
    );
    let _ = fs::remove_file(&native_path);
    let result = result.expect("DockQ with native waters should succeed");
    let contacts = contacts.expect("contact comparison with native waters should succeed");

    assert_close(result.dockq, expected_interface.dockq, 1e-6);
    assert_close(result.fnat, expected_interface.fnat, 1e-6);
    assert_close(result.irmsd, expected_interface.irmsd, 1e-6);
    assert_close(result.lrmsd, expected_interface.lrmsd, 1e-6);
    assert_eq!(result.native_contacts, expected_interface.nat_total);
    assert_eq!(result.model_contacts, expected_interface.model_total);
    assert_eq!(result.shared_contacts, expected_interface.nat_correct);
    assert_eq!(result.nonnative_contacts, expected_interface.nonnat_count);
    assert_eq!(result.clashes, expected_interface.clashes);
    assert_eq!(contacts.native_contacts.len(), expected_interface.nat_total);
    assert!(contacts
        .native_contacts
        .iter()
        .all(|contact| contact.receptor.residue_name != "HOH"));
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
fn batch_fixture_max_dockq_delta_stays_below_one_e_minus_six() {
    let expected: BatchExpected = read_json("testdata/batch/expected.json");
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

    let max_delta = results
        .iter()
        .enumerate()
        .map(|(index, batch_result)| {
            let actual = batch_result
                .result
                .as_ref()
                .unwrap_or_else(|err| {
                    panic!("batch result {} failed unexpectedly: {}", index + 1, err)
                })
                .dockq;
            (actual - expected.best_dockq[index]).abs()
        })
        .fold(0.0_f64, f64::max);

    assert!(
        max_delta <= 1e-6,
        "maximum batch DockQ delta {max_delta:.12} exceeded 1e-6"
    );
}

#[test]
fn batch_outlier_model_73_matches_reference_irmsd() {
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
fn batch_reflection_axis_outlier_model_29_matches_reference_irmsd() {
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
fn extract_contacts_from_files_returns_single_structure_contact_pairs() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let structure_path =
        std::env::temp_dir().join(format!("dockq_structure_contacts_{unique}.pdb"));

    write_synthetic_contact_fixture(&structure_path, &[("GLY", 1, 4.0), ("ALA", 2, 0.0)], 2.0);

    let contacts = extract_contacts_from_files(
        &structure_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("single-structure contact extraction should succeed");

    let _ = fs::remove_file(&structure_path);

    assert_eq!(contacts.len(), 2);
    assert_eq!(
        contacts[0].receptor,
        ResidueKey {
            chain_id: "A".to_string(),
            residue_number: 1,
            insertion_code: None,
            residue_name: "GLY".to_string(),
        }
    );
    assert_eq!(
        contacts[1].receptor,
        ResidueKey {
            chain_id: "A".to_string(),
            residue_number: 2,
            insertion_code: None,
            residue_name: "ALA".to_string(),
        }
    );
    assert_eq!(
        contacts[0].ligand,
        ResidueKey {
            chain_id: "B".to_string(),
            residue_number: 1,
            insertion_code: None,
            residue_name: "GLY".to_string(),
        }
    );
}

#[test]
fn extract_contacts_from_files_supports_same_chain_contacts() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let structure_path =
        std::env::temp_dir().join(format!("dockq_same_chain_contacts_{unique}.pdb"));

    write_single_chain_contact_fixture(&structure_path);

    let contacts = extract_contacts_from_files(
        &structure_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "A".to_string(),
        },
        &default_config(),
    )
    .expect("same-chain contact extraction should succeed");

    let _ = fs::remove_file(&structure_path);

    assert_eq!(contacts.len(), 1);
    assert_eq!(
        contacts[0].receptor,
        ResidueKey {
            chain_id: "A".to_string(),
            residue_number: 1,
            insertion_code: None,
            residue_name: "GLY".to_string(),
        }
    );
    assert_eq!(
        contacts[0].ligand,
        ResidueKey {
            chain_id: "A".to_string(),
            residue_number: 2,
            insertion_code: None,
            residue_name: "ALA".to_string(),
        }
    );
}

#[test]
fn compare_contacts_from_files_supports_same_chain_contacts() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path = std::env::temp_dir().join(format!("dockq_same_chain_native_{unique}.pdb"));
    let model_path = std::env::temp_dir().join(format!("dockq_same_chain_model_{unique}.pdb"));

    write_single_chain_contact_fixture(&native_path);
    write_single_chain_contact_fixture(&model_path);

    let contacts = compare_contacts_from_files(
        &native_path.to_string_lossy(),
        &model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "A".to_string(),
        },
        &default_config(),
    )
    .expect("same-chain contact comparison should succeed");

    let _ = fs::remove_file(&native_path);
    let _ = fs::remove_file(&model_path);

    assert_eq!(contacts.native_contacts.len(), 1);
    assert_eq!(contacts.model_contacts.len(), 1);
    assert_eq!(contacts.shared_contacts.len(), 1);
    assert_eq!(contacts.nonnative_contacts.len(), 0);
    assert_eq!(contacts.clashes.len(), 0);
}

#[test]
fn compare_contacts_return_actual_residue_pairs_for_synthetic_case() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path = std::env::temp_dir().join(format!("dockq_contacts_native_{unique}.pdb"));
    let model_path = std::env::temp_dir().join(format!("dockq_contacts_model_{unique}.pdb"));

    write_synthetic_contact_fixture(&native_path, &[("GLY", 1, 4.0), ("ALA", 2, 0.0)], 2.0);
    write_synthetic_contact_fixture(&model_path, &[("ALA", 2, 0.0)], 2.0);

    let contacts = compare_contacts_from_files(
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
fn all_interfaces_contacts_runs_extraction_on_each_discovered_chain_couple() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path =
        std::env::temp_dir().join(format!("dockq_all_interfaces_native_{unique}.pdb"));
    write_three_chain_interface_fixture(&native_path);

    let native = read_pdb_fixture(&native_path.to_string_lossy());
    let results = all_interfaces_contacts(&native, &default_config());

    let _ = fs::remove_file(&native_path);

    assert_eq!(results.len(), 3);
    assert_eq!(results[0].partners.receptor, "A");
    assert_eq!(results[0].partners.ligand, "B");
    assert_eq!(results[1].partners.receptor, "A");
    assert_eq!(results[1].partners.ligand, "C");
    assert_eq!(results[2].partners.receptor, "B");
    assert_eq!(results[2].partners.ligand, "C");

    let ab = results[0]
        .result
        .as_ref()
        .expect("A/B interface should produce contacts");
    assert_eq!(ab.len(), 1);
    assert_eq!(ab[0].receptor.chain_id, "A");
    assert_eq!(ab[0].ligand.chain_id, "B");

    for pair_result in results.iter().skip(1) {
        let contacts = pair_result
            .result
            .as_ref()
            .expect("single-structure interface extraction should not fail");
        assert!(contacts.is_empty());
    }
}

#[test]
fn all_interfaces_contacts_from_files_matches_in_memory_variant() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path =
        std::env::temp_dir().join(format!("dockq_all_interfaces_files_native_{unique}.pdb"));
    write_three_chain_interface_fixture(&native_path);

    let native = read_pdb_fixture(&native_path.to_string_lossy());
    let direct = all_interfaces_contacts(&native, &default_config());
    let from_files =
        all_interfaces_contacts_from_files(&native_path.to_string_lossy(), &default_config())
            .expect("all_interfaces_contacts_from_files should succeed for readable files");

    let _ = fs::remove_file(&native_path);

    assert_eq!(from_files.len(), direct.len());
    for (from_files_result, direct_result) in from_files.iter().zip(direct.iter()) {
        assert_eq!(from_files_result.partners, direct_result.partners);
        match (&from_files_result.result, &direct_result.result) {
            (Ok(from_files_contacts), Ok(direct_contacts)) => {
                assert_eq!(from_files_contacts, direct_contacts)
            }
            (Err(from_files_err), Err(direct_err)) => {
                assert_eq!(from_files_err.to_string(), direct_err.to_string());
            }
            _ => panic!("in-memory and file variants should agree per interface"),
        }
    }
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
    let contacts = compare_contacts_from_files(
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

#[test]
fn capri_peptide_mode_uses_tighter_contact_cutoff() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path = std::env::temp_dir().join(format!("dockq_capri_native_{unique}.pdb"));
    let model_path = std::env::temp_dir().join(format!("dockq_capri_model_{unique}.pdb"));

    let mut native_receptor = Vec::new();
    let mut native_ligand = Vec::new();
    let mut model_receptor = Vec::new();
    let mut model_ligand = Vec::new();
    let mut serial = 1;
    append_residue(
        &mut native_receptor,
        &mut serial,
        "ATOM",
        "GLY",
        "A",
        1,
        &[("CA", "C", 0.0, 0.0, 0.0)],
    );
    append_residue(
        &mut native_receptor,
        &mut serial,
        "ATOM",
        "ALA",
        "A",
        2,
        &[("CA", "C", 4.5, 0.0, 0.0)],
    );
    append_residue(
        &mut native_ligand,
        &mut serial,
        "ATOM",
        "GLY",
        "B",
        1,
        &[("CA", "C", 0.0, 0.0, 0.0)],
    );
    serial = 1;
    append_residue(
        &mut model_receptor,
        &mut serial,
        "ATOM",
        "GLY",
        "A",
        1,
        &[("CA", "C", 0.0, 0.0, 0.0)],
    );
    append_residue(
        &mut model_ligand,
        &mut serial,
        "ATOM",
        "GLY",
        "B",
        1,
        &[("CA", "C", 0.0, 0.0, 0.0)],
    );

    write_structure_fixture(
        &native_path,
        &[native_receptor.clone(), native_ligand.clone()],
    );
    write_structure_fixture(&model_path, &[model_receptor, model_ligand]);

    let standard = compute_dockq_from_files(
        &native_path.to_string_lossy(),
        &model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("standard DockQ should succeed for CAPRI threshold fixture");
    let capri = compute_dockq_from_files(
        &native_path.to_string_lossy(),
        &model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &DockQConfig::capri_peptide(),
    )
    .expect("CAPRI DockQ should succeed for CAPRI threshold fixture");

    let _ = fs::remove_file(&native_path);
    let _ = fs::remove_file(&model_path);

    assert_eq!(standard.native_contacts, 2);
    assert_eq!(standard.shared_contacts, 1);
    assert_close(standard.fnat, 0.5, 1e-12);

    assert_eq!(capri.native_contacts, 1);
    assert_eq!(capri.shared_contacts, 1);
    assert_close(capri.fnat, 1.0, 1e-12);
}

#[test]
fn capri_peptide_mode_uses_cb_ca_interface_definition() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path =
        std::env::temp_dir().join(format!("dockq_capri_interface_native_{unique}.pdb"));
    let model_path = std::env::temp_dir().join(format!("dockq_capri_interface_model_{unique}.pdb"));

    let mut native_receptor = Vec::new();
    let mut native_ligand = Vec::new();
    let mut model_receptor = Vec::new();
    let mut model_ligand = Vec::new();
    let mut serial = 1;
    append_residue(
        &mut native_receptor,
        &mut serial,
        "ATOM",
        "ALA",
        "A",
        1,
        &[("CA", "C", 0.0, 0.0, 0.0), ("CB", "C", 1.0, 0.0, 0.0)],
    );
    append_residue(
        &mut native_receptor,
        &mut serial,
        "ATOM",
        "ALA",
        "A",
        2,
        &[
            ("CA", "C", 20.0, 2.0, 0.0),
            ("CB", "C", 21.0, 2.0, 0.0),
            ("CG", "C", 24.0, 2.0, 0.0),
        ],
    );
    append_residue(
        &mut native_receptor,
        &mut serial,
        "ATOM",
        "ALA",
        "A",
        3,
        &[("CA", "C", 40.0, 0.0, 1.0), ("CB", "C", 41.0, 0.0, 1.0)],
    );
    append_residue(
        &mut native_ligand,
        &mut serial,
        "ATOM",
        "ALA",
        "B",
        1,
        &[("CA", "C", 0.0, 0.0, 6.0), ("CB", "C", 1.0, 0.0, 6.0)],
    );
    append_residue(
        &mut native_ligand,
        &mut serial,
        "ATOM",
        "ALA",
        "B",
        2,
        &[
            ("CA", "C", 20.0, 2.0, 10.0),
            ("CB", "C", 21.0, 2.0, 10.0),
            ("CG", "C", 24.0, 2.0, 3.0),
        ],
    );

    serial = 1;
    append_residue(
        &mut model_receptor,
        &mut serial,
        "ATOM",
        "ALA",
        "A",
        1,
        &[("CA", "C", 0.0, 0.0, 0.0), ("CB", "C", 1.0, 0.0, 0.0)],
    );
    append_residue(
        &mut model_receptor,
        &mut serial,
        "ATOM",
        "ALA",
        "A",
        2,
        &[
            ("CA", "C", 20.0, 2.0, 0.0),
            ("CB", "C", 21.0, 2.0, 0.0),
            ("CG", "C", 24.0, 2.0, 0.0),
        ],
    );
    append_residue(
        &mut model_receptor,
        &mut serial,
        "ATOM",
        "ALA",
        "A",
        3,
        &[("CA", "C", 40.0, 0.0, 1.0), ("CB", "C", 41.0, 0.0, 1.0)],
    );
    append_residue(
        &mut model_ligand,
        &mut serial,
        "ATOM",
        "ALA",
        "B",
        1,
        &[("CA", "C", 0.0, 0.0, 6.0), ("CB", "C", 1.0, 0.0, 6.0)],
    );
    append_residue(
        &mut model_ligand,
        &mut serial,
        "ATOM",
        "ALA",
        "B",
        2,
        &[
            ("CA", "C", 20.0, 7.0, 10.0),
            ("CB", "C", 21.0, 7.0, 10.0),
            ("CG", "C", 24.0, 7.0, 3.0),
        ],
    );

    write_structure_fixture(
        &native_path,
        &[native_receptor.clone(), native_ligand.clone()],
    );
    write_structure_fixture(&model_path, &[model_receptor, model_ligand]);

    let standard = compute_dockq_from_files(
        &native_path.to_string_lossy(),
        &model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &default_config(),
    )
    .expect("standard DockQ should succeed for CAPRI interface fixture");
    let capri = compute_dockq_from_files(
        &native_path.to_string_lossy(),
        &model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &DockQConfig::capri_peptide(),
    )
    .expect("CAPRI DockQ should succeed for CAPRI interface fixture");

    let _ = fs::remove_file(&native_path);
    let _ = fs::remove_file(&model_path);

    assert!(standard.irmsd > 0.5);
    assert_close(capri.irmsd, 0.0, 1e-12);
    assert_close(capri.dockq, 0.617_502_458_210_416_7, 1e-6);
    assert_close(capri.lrmsd, 3.535_533_905_932_995, 1e-6);
}

#[test]
fn small_molecule_mode_symmetry_corrects_equivalent_atoms() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path =
        std::env::temp_dir().join(format!("dockq_small_molecule_native_{unique}.pdb"));
    let model_path = std::env::temp_dir().join(format!("dockq_small_molecule_model_{unique}.pdb"));

    let mut native_receptor = Vec::new();
    let mut native_ligand = Vec::new();
    let mut model_receptor = Vec::new();
    let mut model_ligand = Vec::new();
    let mut serial = 1;
    append_residue(
        &mut native_receptor,
        &mut serial,
        "ATOM",
        "ALA",
        "A",
        1,
        &[("CA", "C", 0.0, 0.0, 0.0)],
    );
    append_residue(
        &mut native_ligand,
        &mut serial,
        "HETATM",
        "LIG",
        "B",
        1,
        &[
            ("O1", "O", 0.0, 0.0, 2.0),
            ("C1", "C", -1.2, 0.0, 2.0),
            ("C2", "C", 1.2, 0.0, 2.0),
        ],
    );

    serial = 1;
    append_residue(
        &mut model_receptor,
        &mut serial,
        "ATOM",
        "ALA",
        "A",
        1,
        &[("CA", "C", 0.0, 0.0, 0.0)],
    );
    append_residue(
        &mut model_ligand,
        &mut serial,
        "HETATM",
        "LIG",
        "B",
        1,
        &[
            ("O1", "O", 0.0, 0.0, 2.0),
            ("C1", "C", 1.2, 0.0, 2.0),
            ("C2", "C", -1.2, 0.0, 2.0),
        ],
    );

    write_structure_fixture(
        &native_path,
        &[native_receptor.clone(), native_ligand.clone()],
    );
    write_structure_fixture(&model_path, &[model_receptor, model_ligand]);

    let result = compute_dockq_from_files(
        &native_path.to_string_lossy(),
        &model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &DockQConfig::small_molecule(),
    )
    .expect("small-molecule DockQ should symmetry-correct equivalent atoms");

    let _ = fs::remove_file(&native_path);
    let _ = fs::remove_file(&model_path);

    assert_close(result.lrmsd, 0.0, 1e-12);
    assert_close(result.dockq, 2.0 / 3.0, 1e-12);
    assert_close(result.fnat, 0.0, 1e-12);
    assert_close(result.irmsd, 0.0, 1e-12);
}

#[test]
fn small_molecule_mode_uses_mmcif_label_asym_ids_for_ligands() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path =
        std::env::temp_dir().join(format!("dockq_small_molecule_native_{unique}.cif"));
    let model_path = std::env::temp_dir().join(format!("dockq_small_molecule_model_{unique}.cif"));
    write_small_molecule_mmcif_fixture(&native_path, 0.0);
    write_small_molecule_mmcif_fixture(&model_path, 0.0);

    let result = compute_dockq_from_files(
        &native_path.to_string_lossy(),
        &model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "L".to_string(),
        },
        &DockQConfig::small_molecule(),
    )
    .expect("small-molecule mmCIF ligand should be accessible through label_asym_id");

    let _ = fs::remove_file(&native_path);
    let _ = fs::remove_file(&model_path);

    assert_close(result.lrmsd, 0.0, 1e-12);
    assert_close(result.dockq, 2.0 / 3.0, 1e-12);
}

#[test]
fn small_molecule_shifted_mmcif_matches_expected_under_one_e_minus_six() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path = std::env::temp_dir().join(format!("dockq_shifted_native_{unique}.cif"));
    let shifted_model_path = std::env::temp_dir().join(format!("dockq_shifted_model_{unique}.cif"));
    write_small_molecule_mmcif_fixture(&native_path, 0.0);
    write_small_molecule_mmcif_fixture(&shifted_model_path, 0.4);

    let result = compute_dockq_from_files(
        &native_path.to_string_lossy(),
        &shifted_model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "L".to_string(),
        },
        &DockQConfig::small_molecule(),
    )
    .expect("shifted synthetic mmCIF small-molecule DockQ should succeed");

    let _ = fs::remove_file(&native_path);
    let _ = fs::remove_file(&shifted_model_path);

    assert_close(result.dockq, 0.665_930_120_149_150_7, 1e-6);
    assert_close(result.lrmsd, 0.4, 1e-6);
}
