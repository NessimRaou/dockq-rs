use std::path::PathBuf;

use dockq_rs::{all_dockq, DockQConfig, DockQPartners};
use serde::Deserialize;

#[derive(Debug, Deserialize)]
struct BatchExpected {
    model: Vec<String>,
    best_dockq: Vec<f64>,
}

fn fixture(path: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join(path)
        .to_string_lossy()
        .into_owned()
}

fn main() {
    let expected_path = fixture("testdata/batch/expected.json");
    let expected: BatchExpected =
        serde_json::from_str(&std::fs::read_to_string(&expected_path).expect("read expected.json"))
            .expect("parse expected.json");

    let results = all_dockq(
        &fixture("testdata/batch/reference.cif"),
        &expected.model,
        &fixture("testdata/batch/models"),
        &DockQPartners {
            receptor: "A".to_string(),
            ligand: "B".to_string(),
        },
        &DockQConfig::default(),
    )
    .expect("batch scoring");

    println!("idx\tmodel\texpected\tactual\tdelta");
    for (idx, result) in results.iter().enumerate() {
        let actual = result
            .result
            .as_ref()
            .unwrap_or_else(|err| panic!("model {} failed: {}", result.model, err))
            .dockq;
        let expected_dockq = expected.best_dockq[idx];
        let delta = (actual - expected_dockq).abs();
        println!(
            "{}\t{}\t{:.12}\t{:.12}\t{:.12}",
            idx + 1,
            result.model,
            expected_dockq,
            actual,
            delta
        );
    }
}
