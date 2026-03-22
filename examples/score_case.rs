use std::{env, process::ExitCode};

use dockq_rs::{compute_dockq_from_files, DockQConfig, DockQPartners};
use serde::Serialize;

#[derive(Serialize)]
struct Output<'a> {
    native: &'a str,
    model: &'a str,
    receptor: &'a str,
    ligand: &'a str,
    mode: &'a str,
    dockq: f64,
    fnat: f64,
    irmsd: f64,
    lrmsd: f64,
    native_contacts: usize,
    model_contacts: usize,
    shared_contacts: usize,
    nonnative_contacts: usize,
    clashes: usize,
}

fn config_for_mode(mode: &str) -> Result<DockQConfig, String> {
    match mode {
        "standard" => Ok(DockQConfig::default()),
        "capri" => Ok(DockQConfig::capri_peptide()),
        "small_molecule" => Ok(DockQConfig::small_molecule()),
        _ => Err(format!(
            "unsupported mode '{mode}', expected one of: standard, capri, small_molecule"
        )),
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = env::args().collect();
    if args.len() != 6 {
        eprintln!(
            "usage: cargo run --example score_case -- <native> <model> <receptor> <ligand> <mode>"
        );
        return ExitCode::from(2);
    }

    let native = &args[1];
    let model = &args[2];
    let receptor = &args[3];
    let ligand = &args[4];
    let mode = &args[5];
    let config = match config_for_mode(mode) {
        Ok(config) => config,
        Err(message) => {
            eprintln!("{message}");
            return ExitCode::from(2);
        }
    };

    match compute_dockq_from_files(
        native,
        model,
        &DockQPartners {
            receptor: receptor.clone(),
            ligand: ligand.clone(),
        },
        &config,
    ) {
        Ok(result) => {
            let output = Output {
                native,
                model,
                receptor,
                ligand,
                mode,
                dockq: result.dockq,
                fnat: result.fnat,
                irmsd: result.irmsd,
                lrmsd: result.lrmsd,
                native_contacts: result.native_contacts,
                model_contacts: result.model_contacts,
                shared_contacts: result.shared_contacts,
                nonnative_contacts: result.nonnative_contacts,
                clashes: result.clashes,
            };
            println!(
                "{}",
                serde_json::to_string_pretty(&output).expect("serialize score_case output")
            );
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("{error}");
            ExitCode::from(1)
        }
    }
}
