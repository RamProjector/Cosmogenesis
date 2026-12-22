//! Gate A performance-baseline driver (Performance Addendum P2/P12/P14).
//!
//! Measures, per workload config, with defined seeds/step counts:
//! - **init** — initial-condition generation + engine construction wall time,
//! - **physics** — `steps × Simulation::step(None)` wall time, with per-phase
//!   gravity timings taken from the in-engine [`PhaseTimers`]
//!   (`cosmogenesis_gravity::PhaseTimers`),
//! - **io** — `Simulation::save_checkpoint` wall time (serialize + atomic
//!   write + checksum),
//! - **memory** — `/proc/self/status` VmRSS/VmHWM and the P13 pre-init
//!   [`MemoryEstimate`] (over-budget configs are refused, not resized).
//!
//! Usage:
//! `cargo run --release -p cosmogenesis-universe --example gate_a_baseline -- \
//!   <config.toml> <label> [--steps N] [--reps K] [--io] [--out DIR]`
//!
//! Writes `<out>/<label>.json` (default out: `reports/performance/machine`).
//! One process per workload keeps VmHWM per-workload; reps share the process,
//! so per-rep RSS is VmRSS (current) and VmHWM is the process peak.

use std::path::{Path, PathBuf};
use std::time::Instant;

use cosmogenesis_engine::EngineConfig;
use cosmogenesis_engine::simulation::Simulation;
use cosmogenesis_initial_conditions::generate_initial_conditions;
use cosmogenesis_storage::WritePolicy;
use cosmogenesis_storage::config::{ValidatedUniverseConfig, load_and_validate_config};
use cosmogenesis_storage::memory_estimate::{MemoryEstimate, estimate_run_memory};

struct Args {
    config: PathBuf,
    label: String,
    steps: u64,
    reps: usize,
    io: bool,
    out: PathBuf,
}

fn parse_args() -> Result<Args, String> {
    let mut it = std::env::args().skip(1);
    let config = PathBuf::from(it.next().ok_or(
        "usage: gate_a_baseline <config.toml> <label> [--steps N] [--reps K] [--io] [--out DIR]",
    )?);
    let label = it.next().ok_or("missing <label>")?;
    let (mut steps, mut reps, mut io) = (8_u64, 3_usize, false);
    let mut out = PathBuf::from("reports/performance/machine");
    while let Some(a) = it.next() {
        match a.as_str() {
            "--steps" => {
                steps = it
                    .next()
                    .ok_or("--steps needs a value")?
                    .parse()
                    .map_err(|e| format!("--steps: {e}"))?
            }
            "--reps" => {
                reps = it
                    .next()
                    .ok_or("--reps needs a value")?
                    .parse()
                    .map_err(|e| format!("--reps: {e}"))?
            }
            "--io" => io = true,
            "--out" => out = PathBuf::from(it.next().ok_or("--out needs a value")?),
            other => return Err(format!("unknown argument `{other}`")),
        }
    }
    if steps == 0 || reps == 0 {
        return Err("--steps and --reps must be >= 1".to_owned());
    }
    Ok(Args {
        config,
        label,
        steps,
        reps,
        io,
        out,
    })
}

/// `/proc/self/status` value in bytes for `key` (`VmRSS:`/`VmHWM:`).
fn proc_status_bytes(key: &str) -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    for line in s.lines() {
        if let Some(rest) = line.strip_prefix(key) {
            let kb: u64 = rest.trim().strip_suffix("kB")?.trim().parse().ok()?;
            return Some(kb * 1024);
        }
    }
    None
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

fn secs(t: std::time::Duration) -> f64 {
    t.as_secs_f64()
}

fn main() {
    let args = match parse_args() {
        Ok(a) => a,
        Err(e) => {
            eprintln!("error: {e}");
            std::process::exit(2);
        }
    };
    if let Err(e) = run(&args) {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

fn run(args: &Args) -> Result<(), String> {
    let cfg: ValidatedUniverseConfig =
        load_and_validate_config(&args.config).map_err(|e| e.to_string())?;

    // P13 gate: refuse over-budget workloads (e.g. 128^3 on a 1 GB box).
    let est: MemoryEstimate = estimate_run_memory(&cfg);
    let mut out = serde_json::json!({
        "schema": "cosmogenesis.perf.gate_a/1",
        "label": args.label,
        "config": args.config.display().to_string(),
        "config_sha256": cfg.config_sha256,
        "steps_per_rep": args.steps,
        "reps": args.reps,
        "with_io": args.io,
        "memory_estimate": {
            "n_particles": est.n_particles,
            "pm_grid": est.pm_grid,
            "init_bytes": est.init_bytes,
            "evolve_bytes": est.evolve_bytes,
            "io_bytes": est.io_bytes,
            "total_bytes": est.total_bytes,
            "budget_bytes": est.budget_bytes,
            "within_budget": est.within_budget,
            "notes": est.notes,
        },
    });
    if !est.within_budget {
        out["gate"] = serde_json::json!("refused_over_budget");
        write_out(args, &out)?;
        eprintln!(
            "P13: {} refused — estimate {} B > budget {} B",
            args.label, est.total_bytes, est.budget_bytes
        );
        return Ok(());
    }
    out["gate"] = serde_json::json!("accepted");

    let mut records = Vec::new();
    for rep in 0..args.reps {
        // -- init: IC generation (matches `cosmogenesis run` fresh path).
        let t = Instant::now();
        let generated =
            generate_initial_conditions(&cfg).map_err(|e| format!("IC generation: {e}"))?;
        let ic_wall = t.elapsed();

        // -- init: engine construction from the IC snapshot.
        let t = Instant::now();
        let engine_cfg = EngineConfig::from_validated_config(&cfg).map_err(|e| e.to_string())?;
        let mut sim = Simulation::from_snapshot(&generated.snapshot, engine_cfg, false)
            .map_err(|e| format!("Simulation::from_snapshot: {e}"))?;
        let construct_wall = t.elapsed();

        // -- physics: fixed step count, no IO, phase timers from the engine.
        sim.reset_phase_timings();
        let t = Instant::now();
        for _ in 0..args.steps {
            sim.step(None).map_err(|e| format!("step: {e}"))?;
        }
        let physics_wall = t.elapsed();
        let phases = sim.phase_timings();

        // -- io: full checkpoint serialize + atomic write + checksum.
        let io_wall = if args.io {
            let p = std::env::temp_dir().join(format!(
                "gate_a_io_{}_{}.json",
                args.label,
                std::process::id()
            ));
            let t = Instant::now();
            sim.save_checkpoint(
                &p,
                WritePolicy::Overwrite,
                false,
                Some("gate_a_baseline".to_owned()),
            )
            .map_err(|e| format!("save_checkpoint: {e}"))?;
            let w = t.elapsed();
            let _ = std::fs::remove_file(&p);
            w
        } else {
            std::time::Duration::ZERO
        };

        records.push(serde_json::json!({
            "rep": rep,
            "init_ic_s": secs(ic_wall),
            "init_construct_s": secs(construct_wall),
            "init_total_s": secs(ic_wall + construct_wall),
            "physics_wall_s": secs(physics_wall),
            "physics_per_step_s": secs(physics_wall) / args.steps as f64,
            "io_s": if args.io { serde_json::json!(secs(io_wall)) } else { serde_json::Value::Null },
            "phases": {
                "mass_deposit_s": secs(phases.mass_deposit),
                "fft_forward_s": secs(phases.fft_forward),
                "green_kernel_s": secs(phases.green_kernel),
                "force_interp_s": secs(phases.force_interp),
                "short_range_s": secs(phases.short_range),
                "direct_sum_s": secs(phases.direct_sum),
                "gravity_total_s": secs(phases.gravity_total),
                "force_evals": phases.force_evals,
                "unattributed_wall_s": secs(phases.unattributed_wall),
                "steps": phases.steps,
            },
            "rss_bytes": proc_status_bytes("VmRSS:"),
            "vm_hwm_bytes": proc_status_bytes("VmHWM:"),
            "particle_count": sim.particle_count(),
            "solver": sim.config().comoving_solver.describe(),
        }));
    }

    // Summary: median + min/max across reps for the primary metrics.
    let get = |k: &str| -> Vec<f64> {
        records
            .iter()
            .filter_map(|r| r.get(k).and_then(|v| v.as_f64()))
            .collect()
    };
    let stat = |k: &str| {
        let v = get(k);
        serde_json::json!({
            "median": median(v.clone()),
            "min": v.iter().cloned().fold(f64::INFINITY, f64::min),
            "max": v.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
        })
    };
    out["summary"] = serde_json::json!({
        "init_total_s": stat("init_total_s"),
        "physics_per_step_s": stat("physics_per_step_s"),
        "io_s": stat("io_s"),
    });
    out["records"] = serde_json::Value::Array(records);
    write_out(args, &out)?;
    Ok(())
}

fn write_out(args: &Args, out: &serde_json::Value) -> Result<(), String> {
    std::fs::create_dir_all(&args.out).map_err(|e| e.to_string())?;
    let p: &Path = &args.out.join(format!("{}.json", args.label));
    std::fs::write(
        p,
        serde_json::to_string_pretty(out).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    eprintln!("wrote {}", p.display());
    Ok(())
}
