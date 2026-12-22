//! Builds versioned Path A halo-lineage and central-galaxy history files from
//! seven compatible checked-in catalog epochs.
use cosmogenesis_galaxies::GalaxyParams;
use cosmogenesis_storage::WritePolicy;
use cosmogenesis_structure::{HaloLineageV1, load_halo_catalog};
use cosmogenesis_universe::evolve_particle_galaxies;
use std::{env, fs, path::PathBuf};
fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.len() != 2 {
        eprintln!("usage: build_particle_history <catalog-directory> <output-directory>");
        std::process::exit(2);
    }
    let root = PathBuf::from(&args[0]);
    let out = PathBuf::from(&args[1]);
    fs::create_dir_all(&out).expect("output directory");
    let catalogs: Vec<_> = ["20", "10", "5", "2", "1", "0.5", "0"]
        .iter()
        .map(|z| {
            load_halo_catalog(&root.join(format!("halos_z{z}_b02_min10.json")))
                .expect("compatible FoF catalog")
        })
        .collect();
    println!("input_catalog_directory={}", root.display());
    for (z, catalog) in ["20", "10", "5", "2", "1", "0.5", "0"].iter().zip(&catalogs) {
        println!(
            "input_catalog=halos_z{z}_b02_min10.json step={} redshift={} halos={}",
            catalog.payload.step,
            catalog.payload.redshift.map_or_else(|| "unavailable".into(), |v| v.to_string()),
            catalog.payload.halos.len()
        );
    }
    let lineage = HaloLineageV1::build(&catalogs)
        .expect("catalogs must share compatible simulation and FoF identity");
    let galaxies =
        evolve_particle_galaxies(&lineage, &GalaxyParams::default()).expect("Path A SAM evolution");
    let lp = out.join("halo-lineage.json");
    let gp = out.join("path-a-galaxies.json");
    lineage
        .save_atomic(&lp, WritePolicy::Overwrite)
        .expect("save lineage");
    galaxies
        .save_atomic(&gp, WritePolicy::Overwrite)
        .expect("save galaxy history");
    println!(
        "lineage={} catalogs={} halo_states={} links={} events={}",
        lp.display(),
        lineage.catalogs.len(),
        lineage.snapshot_halos.len(),
        lineage.links.len(),
        lineage.events.len()
    );
    println!(
        "galaxies={} sampled_states={} digest={}",
        gp.display(),
        galaxies.states.len(),
        galaxies.history_sha256
    );
}
