//! Reproducible single-run microbenchmark of catalog load, overlap lineage and
//! Path A galaxy adapter for the checked-in 4096-particle Stage D catalog set.
use cosmogenesis_galaxies::GalaxyParams;
use cosmogenesis_structure::{HaloLineageV1, load_halo_catalog};
use cosmogenesis_universe::evolve_particle_galaxies;
use std::{path::PathBuf, time::Instant};
fn main() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../runs/structure_resolution/planck16");
    let names = ["20", "10", "5", "2", "1", "0.5", "0"];
    let t = Instant::now();
    let catalogs: Vec<_> = names
        .iter()
        .map(|z| {
            load_halo_catalog(&root.join(format!("halos_z{z}_b02_min10.json"))).expect("catalog")
        })
        .collect();
    let load = t.elapsed();
    let t = Instant::now();
    let lineage = HaloLineageV1::build(&catalogs).expect("lineage");
    let matching = t.elapsed();
    let t = Instant::now();
    let galaxies = evolve_particle_galaxies(&lineage, &GalaxyParams::default()).expect("Path A");
    let galaxy = t.elapsed();
    println!(
        "catalog_load={load:?} lineage_build={matching:?} path_a={galaxy:?} catalogs={} halos={} overlap_links={} lineages={} galaxy_states={} lineage_bytes_estimate={}",
        catalogs.len(),
        lineage.snapshot_halos.len(),
        lineage.links.len(),
        lineage.lineages.len(),
        galaxies.states.len(),
        serde_json::to_vec(&lineage).unwrap().len()
    );
}
