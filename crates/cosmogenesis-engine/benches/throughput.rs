//! Phase 11 measured-throughput benchmark (harness = false).
//!
//! Measures wall-clock throughput of the verified reference workloads and
//! prints a stable table for `docs/VALIDATION.md`. **No wall-clock values
//! are asserted** (timing is machine-dependent and flaky); correctness is
//! pinned by the test suite. Run with `cargo bench --bench throughput`
//! (release profile).
//!
//! The two IC-fixture configs (`stage_a_lattice`, `planck_lcdm_box`) ship
//! without an `[integrator]` section by design; their rows execute with an
//! explicit benchmark-only `fixed_dt` integrator (documented in the table),
//! initialized through the same `generate_initial_conditions` contract as
//! `val2` — the IC-level verification scope is unchanged.

use std::path::PathBuf;
use std::time::Instant;

use cosmogenesis_engine::EngineConfig;
use cosmogenesis_engine::simulation::{RunTarget, Simulation};
use cosmogenesis_storage::config::{IntegratorConfig, load_and_validate_config};

fn repo_config(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

fn measure(name: &str, config: &str, steps: u64, fixture_dt_s: Option<f64>) {
    let v = load_and_validate_config(&repo_config(config)).unwrap();
    let mut sim = match (Simulation::from_config(&v, None), fixture_dt_s) {
        (Ok(sim), _) => sim,
        (Err(_), Some(dt_s)) => {
            // IC-fixture config: no `[integrator]` — synthesize a benchmark-only
            // fixed-dt integrator and initialize through the IC contract.
            let integ: IntegratorConfig = toml::from_str(&format!(
                "timestep_mode = \"fixed_dt\"\ndt = {dt_s}\nsoftening = 1.0e9\n"
            ))
            .unwrap();
            let engine = EngineConfig::from_integrator_config(&integ, None).unwrap();
            let ic = cosmogenesis_initial_conditions::generate_initial_conditions(&v).unwrap();
            Simulation::from_snapshot(&ic.snapshot, engine, false).unwrap()
        }
        (Err(e), None) => panic!("cannot initialize {config}: {e}"),
    };
    // Warm one step so first-touch costs stay out of the measurement.
    sim.run(RunTarget::Steps(1), None, |_| {}).unwrap();
    let t0 = Instant::now();
    let summary = sim.run(RunTarget::Steps(steps), None, |_| {}).unwrap();
    let wall = t0.elapsed().as_secs_f64().max(1.0e-12);
    let steps_s = summary.steps_executed as f64 / wall;
    println!(
        "| {name} | {config} | {} | {steps} | {wall:.4} | {steps_s:.1} |",
        summary.final_step
    );
}

fn main() {
    println!("# cosmogenesis throughput (release, measured on this machine)");
    println!("| workload | config | final step | steps | wall [s] | steps/s |");
    println!("| --- | --- | --- | --- | --- | --- |");
    measure("kepler N=2", "kepler_two_body.toml", 10_000, None);
    measure(
        "stage_a N=64 (IC fixture, fixed_dt 5.0e12 s)",
        "demonstration_lattice.toml",
        50,
        Some(5.0e12),
    );
    measure("first_cosmology N=512", "first_cosmology.toml", 25, None);
    println!("# particle-steps/s = steps/s x N (direct O(N^2) summation regime)");
}
