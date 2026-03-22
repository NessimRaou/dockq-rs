use std::{
    fs,
    path::Path,
    time::{Instant, SystemTime, UNIX_EPOCH},
};

use dockq_rs::{compute_dockq_from_files, DockQConfig, DockQPartners};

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

fn write_structure_fixture(path: &Path, residue_blocks: &[Vec<String>]) {
    let mut lines = Vec::new();
    for block in residue_blocks {
        lines.extend(block.iter().cloned());
        lines.push("TER".to_string());
    }
    lines.push("END".to_string());
    fs::write(path, lines.join("\n") + "\n").expect("write synthetic structure");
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

fn write_small_molecule_mmcif_fixture(path: &Path, ligand_x_shift: f64) {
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
        atom_site_line("HETATM", 2, "O", "O1", "LIG", "L", ligand_x_shift, 0.0, 2.0, "A"),
        atom_site_line("HETATM", 3, "C", "C1", "LIG", "L", -1.2 + ligand_x_shift, 0.0, 2.0, "A"),
        atom_site_line("HETATM", 4, "C", "C2", "LIG", "L", 1.2 + ligand_x_shift, 0.0, 2.0, "A"),
        "#".to_string(),
    ];
    fs::write(path, lines.join("\n") + "\n").expect("write synthetic mmCIF");
}

fn write_symmetric_small_molecule_fixture(native_path: &Path, model_path: &Path) {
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
        native_path,
        &[native_receptor.clone(), native_ligand.clone()],
    );
    write_structure_fixture(model_path, &[model_receptor, model_ligand]);
}

fn benchmark_case(
    label: &str,
    native_path: &str,
    model_path: &str,
    partners: &DockQPartners,
    iterations: usize,
) {
    let config = DockQConfig::small_molecule();
    let started = Instant::now();
    for _ in 0..iterations {
        let result = compute_dockq_from_files(native_path, model_path, partners, &config)
            .expect("benchmark compute");
        std::hint::black_box(result.lrmsd);
    }
    let elapsed = started.elapsed();
    println!(
        "{label}: total={:.3?} per_call={:.3?} iterations={iterations}",
        elapsed,
        elapsed / iterations as u32
    );
}

fn main() {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock should be after unix epoch")
        .as_nanos();
    let native_path = std::env::temp_dir().join(format!("dockq_small_molecule_bench_native_{unique}.pdb"));
    let model_path = std::env::temp_dir().join(format!("dockq_small_molecule_bench_model_{unique}.pdb"));
    let native_mmcif_path =
        std::env::temp_dir().join(format!("dockq_small_molecule_bench_native_{unique}.cif"));
    let model_mmcif_path =
        std::env::temp_dir().join(format!("dockq_small_molecule_bench_model_{unique}.cif"));
    write_symmetric_small_molecule_fixture(&native_path, &model_path);
    write_small_molecule_mmcif_fixture(&native_mmcif_path, 0.0);
    write_small_molecule_mmcif_fixture(&model_mmcif_path, 0.4);

    benchmark_case(
        "synthetic_symmetric_ligand",
        &native_path.to_string_lossy(),
        &model_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        2_000,
    );
    benchmark_case(
        "synthetic_label_chain_mmcif",
        &native_mmcif_path.to_string_lossy(),
        &model_mmcif_path.to_string_lossy(),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "L".to_string(),
        },
        200,
    );

    let _ = fs::remove_file(native_path);
    let _ = fs::remove_file(model_path);
    let _ = fs::remove_file(native_mmcif_path);
    let _ = fs::remove_file(model_mmcif_path);
}
