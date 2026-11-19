//! pdbtbx read options against `pdbtbx::open` (massif's reader): parse time and whether `all_interfaces_contacts` gives the same contacts.
//! Usage: cargo run --release --example parse_options -- DIR
use std::time::Instant;

use dockq_rs::{all_interfaces_contacts, DockQConfig};
use pdbtbx::{ReadOptions, StrictnessLevel};

fn main() {
    let dir = std::env::args().nth(1).expect("a directory of structures");
    let mut paths: Vec<_> = std::fs::read_dir(&dir)
        .expect("readable directory")
        .filter_map(|entry| entry.ok().map(|entry| entry.path()))
        .filter(|path| path.extension().map_or(false, |ext| ext == "pdb"))
        .collect();
    paths.sort();
    let config = DockQConfig::default();
    let mut loose = ReadOptions::default();
    loose.set_level(StrictnessLevel::Loose);
    let mut lean = ReadOptions::default();
    lean.set_level(StrictnessLevel::Loose).set_only_atomic_coords(true).set_only_first_model(true);
    let variants: Vec<(&str, ReadOptions)> = vec![("loose", loose), ("loose+atomic+first", lean)];
    let mut base_time = 0.0;
    let mut times = vec![0.0; variants.len()];
    let mut same = vec![0usize; variants.len()];
    for path in &paths {
        let p = path.to_str().unwrap();
        let start = Instant::now();
        let (reference, _) = pdbtbx::open(p).expect("readable structure");
        base_time += start.elapsed().as_secs_f64();
        let expected = format!("{:?}", all_interfaces_contacts(&reference, &config));
        for (k, (_, options)) in variants.iter().enumerate() {
            let start = Instant::now();
            let (structure, _) = options.read(p).expect("readable structure");
            times[k] += start.elapsed().as_secs_f64();
            same[k] += usize::from(format!("{:?}", all_interfaces_contacts(&structure, &config)) == expected);
        }
    }
    let n = paths.len() as f64;
    print!("{dir}: pdbtbx::open {:.4} s per model", base_time / n);
    for (k, (name, _)) in variants.iter().enumerate() {
        print!("; {name} {:.4} s (same contacts on {}/{})", times[k] / n, same[k], paths.len());
    }
    println!();
}
