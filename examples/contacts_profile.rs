//! Time split of contact extraction over a directory of structures: parsing (pdbtbx, as massif reads them) and `all_interfaces_contacts`.
//! Usage: cargo run --release --example contacts_profile -- DIR
use std::time::Instant;

use dockq_rs::{all_interfaces_contacts, DockQConfig};

fn main() {
    let dir = std::env::args().nth(1).expect("a directory of structures");
    let mut paths: Vec<_> = std::fs::read_dir(&dir)
        .expect("readable directory")
        .filter_map(|entry| entry.ok().map(|entry| entry.path()))
        .filter(|path| path.extension().map_or(false, |ext| ext == "pdb"))
        .collect();
    paths.sort();
    let config = DockQConfig::default();
    let (mut parse, mut contacts, mut pairs) = (0.0, 0.0, 0usize);
    for path in &paths {
        let start = Instant::now();
        let (structure, _) = pdbtbx::open(path.to_str().unwrap()).expect("readable structure");
        parse += start.elapsed().as_secs_f64();
        let start = Instant::now();
        let interfaces = all_interfaces_contacts(&structure, &config);
        contacts += start.elapsed().as_secs_f64();
        pairs += interfaces.iter().map(|i| i.result.as_ref().map_or(0, Vec::len)).sum::<usize>();
    }
    let n = paths.len() as f64;
    println!("{dir}: {} models; per model: parse {:.4} s, contacts {:.4} s; contacting residue pairs per model {:.0}", paths.len(), parse / n, contacts / n, pairs as f64 / n);
}
