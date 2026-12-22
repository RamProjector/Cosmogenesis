//! End-to-end CLI integration tests (Phase 3 — Slice 3C, benchmark `G12`):
//! `validate → init → run → step → resume → stats → export`, plus invalid-input
//! rejection and 0-ULP resume via the compiled `cosmogenesis` binary.

use std::{
    fs,
    path::PathBuf,
    process::Command,
    sync::atomic::{AtomicU64, Ordering},
};

use cosmogenesis_storage::load_snapshot;

static COUNTER: AtomicU64 = AtomicU64::new(0);

fn cli() -> &'static str {
    env!("CARGO_BIN_EXE_cosmogenesis")
}

fn temp_dir(tag: &str) -> PathBuf {
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("cg-cli-g12-{tag}-{}-{id}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn repo_config(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

#[test]
fn g12_end_to_end_comoving_cli_pipeline() {
    let dir = temp_dir("comoving");
    let cfg_path = dir.join("mini_cosmo.toml");
    // 2^3 = 8 particles, z = 0.8 -> 0.0 (crosses matter-Lambda equality a_mL ≈ 0.7717).
    fs::write(
        &cfg_path,
        r#"
schema_version = 1
[universe]
name = "cli_mini_cosmo"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 67.4
omega_m = 0.315
omega_k = 0.0
t_cmb_0_k = 2.72548
n_eff = 3.046
omega_lambda = 0.6849079066487018
[timeline]
initial_redshift = 0.8
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 50.0
velocity_convention = "canonical_comoving"
[initial_conditions]
kind = "uniform_lattice_perturbed"
n_side = 2
seed = 42
displacement_sigma_grid = 0.05
[integrator]
timestep_mode = "fixed_dln_a"
dln_a = 0.08
softening = 0.1
softening_unit = "grid_spacing"
gravity_solver = "ewald"
ewald_preset = "standard"
"#,
    )
    .unwrap();

    // 1. validate (plus repo Milestone 1 configs)
    for p in [
        cfg_path.clone(),
        repo_config("first_cosmology.toml"),
        repo_config("kepler_two_body.toml"),
    ] {
        let out = Command::new(cli())
            .args(["validate"])
            .arg(&p)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "validate {:?} failed: {}",
            p,
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(String::from_utf8_lossy(&out.stdout).contains("VALID:"));
    }

    // 2. init
    let init_snap = dir.join("init.json");
    let out = Command::new(cli())
        .args(["init"])
        .arg(&cfg_path)
        .args(["-o"])
        .arg(&init_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );

    // 3. run --from init.json --steps 3 --checkpoint mid.json (with --config)
    let mid_snap = dir.join("mid.json");
    let out = Command::new(cli())
        .args(["run", "--config"])
        .arg(&cfg_path)
        .args(["--from"])
        .arg(&init_snap)
        .args(["--steps", "3", "--checkpoint"])
        .arg(&mid_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );

    // 4. step --from mid.json -o step4.json
    let step4_snap = dir.join("step4.json");
    let out = Command::new(cli())
        .args(["step", "--config"])
        .arg(&cfg_path)
        .args(["--from"])
        .arg(&mid_snap)
        .args(["-o"])
        .arg(&step4_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );

    // 5. resume --from step4.json --to-z 0.0 --checkpoint final.json --diagnostics --events
    let final_snap = dir.join("final.json");
    let diag_csv = dir.join("diag.csv");
    let events_json = dir.join("events.json");
    let out = Command::new(cli())
        .args(["resume", "--config"])
        .arg(&cfg_path)
        .args(["--from"])
        .arg(&step4_snap)
        .args(["--to-z", "0.0", "--checkpoint"])
        .arg(&final_snap)
        .args(["--diagnostics"])
        .arg(&diag_csv)
        .args(["--events"])
        .arg(&events_json)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );

    // Compare against uninterrupted run from init -> z = 0.0 (0-ULP bit-identical!).
    let direct_snap = dir.join("direct_final.json");
    let out = Command::new(cli())
        .args(["run", "--config"])
        .arg(&cfg_path)
        .args(["--from"])
        .arg(&init_snap)
        .args(["--to-z", "0.0", "--checkpoint"])
        .arg(&direct_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let s_split = load_snapshot(&final_snap).unwrap();
    let s_direct = load_snapshot(&direct_snap).unwrap();
    assert_eq!(s_split.payload_sha256, s_direct.payload_sha256);

    // Verify required events in events.json (Initialized, EpochTransition, SimulationCompleted, CheckpointSaved).
    let ev_raw = fs::read_to_string(&events_json).unwrap();
    let ev_val: serde_json::Value = serde_json::from_str(&ev_raw).unwrap();
    let kinds: Vec<&str> = ev_val["events"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e["event"]["kind"].as_str().unwrap())
        .collect();
    for required in [
        "initialized",
        "epoch_transition",
        "simulation_completed",
        "checkpoint_saved",
    ] {
        assert!(
            kinds.contains(&required),
            "missing event `{required}` in {kinds:?}"
        );
    }

    // Verify diagnostics CSV has header + rows.
    let csv = fs::read_to_string(&diag_csv).unwrap();
    let lines: Vec<&str> = csv.lines().collect();
    assert!(lines[0].starts_with("step,scale_factor,redshift,"));
    assert!(lines.len() >= 3);

    // 6. stats (plain + --json --with-gravity)
    let out = Command::new(cli())
        .args(["stats"])
        .arg(&final_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(String::from_utf8_lossy(&out.stdout).contains("STATS:"));

    let out = Command::new(cli())
        .args(["stats", "--json", "--with-gravity"])
        .arg(&final_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let st_val: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(st_val["particle_count"], 8);
    assert!(st_val["potential_energy_j"].as_f64().is_some());

    // 7. export (particles-csv, summary-json, snapshot-json)
    let p_csv = dir.join("particles.csv");
    let out = Command::new(cli())
        .args(["export", "--format", "particles-csv", "-o"])
        .arg(&p_csv)
        .arg(&final_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let p_lines: Vec<String> = fs::read_to_string(&p_csv)
        .unwrap()
        .lines()
        .map(str::to_owned)
        .collect();
    assert_eq!(p_lines.len(), 9); // header + 8 particles
    assert!(p_lines[0].contains("vx_m_s_canonical_comoving"));

    let s_json = dir.join("summary.json");
    let out = Command::new(cli())
        .args(["export", "--format", "summary-json", "-o"])
        .arg(&s_json)
        .arg(&final_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );

    // Also test Roadmap's exact `--from init.json --steps 2` without `--config` (documented comoving defaults).
    let no_cfg_snap = dir.join("nocfg.json");
    let out = Command::new(cli())
        .args(["run", "--from"])
        .arg(&init_snap)
        .args(["--steps", "2", "--checkpoint"])
        .arg(&no_cfg_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        load_snapshot(&no_cfg_snap)
            .unwrap()
            .payload
            .state
            .step
            .get(),
        2
    );

    // Phase 4A: run with `--gravity-solver pppm --pm-grid 16` and `pm --pm-grid 16`.
    let pppm_snap = dir.join("pppm.json");
    let out = Command::new(cli())
        .args(["run", "--config"])
        .arg(&cfg_path)
        .args(["--from"])
        .arg(&init_snap)
        .args([
            "--gravity-solver",
            "pppm",
            "--pm-grid",
            "16",
            "--steps",
            "2",
            "--checkpoint",
        ])
        .arg(&pppm_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        load_snapshot(&pppm_snap).unwrap().payload.state.step.get(),
        2
    );

    let pm_snap = dir.join("pm.json");
    let out = Command::new(cli())
        .args(["run", "--from"])
        .arg(&init_snap)
        .args([
            "--gravity-solver",
            "pm",
            "--pm-grid",
            "16",
            "--pm-gradient",
            "spectral",
            "--steps",
            "2",
            "--checkpoint",
        ])
        .arg(&pm_snap)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );

    // Phase 4A: config validation rejects mixing ewald_* with pm solver.
    let bad_solver = dir.join("bad_solver.toml");
    fs::write(
        &bad_solver,
        r#"
schema_version = 1
[universe]
name = "bad_solver"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 10.0
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 10.0
[integrator]
timestep_mode = "fixed_dln_a"
dln_a = 0.05
softening = 0.1
gravity_solver = "pm"
pm_grid = 16
ewald_preset = "standard"
"#,
    )
    .unwrap();
    assert!(
        !Command::new(cli())
            .args(["validate"])
            .arg(&bad_solver)
            .output()
            .unwrap()
            .status
            .success()
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn g12_rejects_invalid_integrator_and_cli_inputs() {
    let dir = temp_dir("invalid");

    // Zero softening on demonstration config must be rejected.
    let bad_eps = dir.join("bad_eps.toml");
    fs::write(
        &bad_eps,
        r#"
schema_version = 1
[universe]
name = "bad_eps"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 10.0
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 10.0
[integrator]
timestep_mode = "fixed_dln_a"
dln_a = 0.05
softening = 0.0
allow_zero_softening = true
gravity_solver = "ewald"
"#,
    )
    .unwrap();
    assert!(
        !Command::new(cli())
            .args(["validate"])
            .arg(&bad_eps)
            .status()
            .unwrap()
            .success()
    );

    // `run` without --config or --from fails.
    assert!(
        !Command::new(cli())
            .args(["run", "--steps", "1"])
            .status()
            .unwrap()
            .success()
    );

    // Isolated Kepler snapshot without --config / --dt / --softening fails (no silent timescale).
    let kep_init = dir.join("kep_init.json");
    assert!(
        Command::new(cli())
            .args(["init"])
            .arg(repo_config("kepler_two_body.toml"))
            .args(["-o"])
            .arg(&kep_init)
            .status()
            .unwrap()
            .success()
    );
    assert!(
        !Command::new(cli())
            .args(["run", "--from"])
            .arg(&kep_init)
            .args(["--steps", "1"])
            .status()
            .unwrap()
            .success()
    );

    // Isolated Kepler run WITH --config and --to-z fails (incompatible frame).
    assert!(
        !Command::new(cli())
            .args(["run", "--config"])
            .arg(repo_config("kepler_two_body.toml"))
            .args(["--to-z", "0.0"])
            .status()
            .unwrap()
            .success()
    );

    // Existing checkpoint without --overwrite fails (CreateNew safety).
    assert!(
        !Command::new(cli())
            .args(["run", "--config"])
            .arg(repo_config("kepler_two_body.toml"))
            .args(["--steps", "1", "--checkpoint"])
            .arg(&kep_init)
            .status()
            .unwrap()
            .success()
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_phase4d_halos_live_solvers_cosmology_and_power_spectrum() {
    let dir = std::env::temp_dir().join(format!("cg-cli-4d-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let cfg = repo_config("first_cosmology.toml");
    let init_snap = dir.join("init.json");

    // 1. cosmology subcommand reports linear growth D(a)/D(1) and f(a).
    let out_cos = Command::new(cli())
        .args(["cosmology"])
        .arg(&cfg)
        .args(["--z", "0.0"])
        .output()
        .unwrap();
    assert!(
        out_cos.status.success(),
        "{}",
        String::from_utf8_lossy(&out_cos.stderr)
    );
    let cos_txt = String::from_utf8(out_cos.stdout).unwrap();
    assert!(cos_txt.contains("linear_growth"), "cos_txt={cos_txt}");
    assert!(cos_txt.contains("growth_rate"), "cos_txt={cos_txt}");

    // 2. init first_cosmology.toml.
    let st = Command::new(cli())
        .args(["init"])
        .arg(&cfg)
        .args(["-o"])
        .arg(&init_snap)
        .status()
        .unwrap();
    assert!(st.success());

    // 3. stats --with-gravity using PM and P3M solvers.
    for solver in ["pm", "pppm"] {
        let out = Command::new(cli())
            .args(["stats"])
            .arg(&init_snap)
            .args([
                "--with-gravity",
                "--gravity-solver",
                solver,
                "--pm-grid",
                "16",
                "--softening",
                "0.5",
                "--softening-unit",
                "mpc",
                "--json",
            ])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "stats {solver} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert!(v.get("potential_energy_j").is_some());
    }

    // 4. export --format summary-json --with-gravity --gravity-solver pppm.
    let exp_json = dir.join("summary_pppm.json");
    let out_exp = Command::new(cli())
        .args(["export"])
        .arg(&init_snap)
        .args(["-o"])
        .arg(&exp_json)
        .args([
            "--format",
            "summary-json",
            "--with-gravity",
            "--gravity-solver",
            "pppm",
            "--pm-grid",
            "16",
            "--softening",
            "0.5",
            "--softening-unit",
            "mpc",
        ])
        .output()
        .unwrap();
    assert!(
        out_exp.status.success(),
        "export pppm failed: {}",
        String::from_utf8_lossy(&out_exp.stderr)
    );
    let exp_v: serde_json::Value = serde_json::from_slice(&fs::read(&exp_json).unwrap()).unwrap();
    assert!(exp_v.get("potential_energy_j").is_some());

    // 5. halos subcommand (large linking length so particles link into >=1 halo).
    let cat_path = dir.join("halos.json");
    let out_h = Command::new(cli())
        .args(["halos"])
        .arg(&init_snap)
        .args(["--linking-length-b", "2.0", "--min-particles", "4", "-o"])
        .arg(&cat_path)
        .output()
        .unwrap();
    assert!(
        out_h.status.success(),
        "{}",
        String::from_utf8_lossy(&out_h.stderr)
    );
    let cat_v: serde_json::Value = serde_json::from_slice(&fs::read(&cat_path).unwrap()).unwrap();
    assert_eq!(cat_v["format_version"], 1);
    assert!(!cat_v["payload"]["halos"].as_array().unwrap().is_empty());

    // 6. run --halos-every 2 --halos-dir <dir> emits halos_step_000002.json and HaloDetected events.
    let hdir = dir.join("live_halos");
    let ev_path = dir.join("events.json");
    let out_r = Command::new(cli())
        .args(["run", "--from"])
        .arg(&init_snap)
        .args([
            "--steps",
            "2",
            "--dln-a",
            "0.01",
            "--gravity-solver",
            "pm",
            "--pm-grid",
            "16",
            "--halos-every",
            "2",
            "--halos-dir",
        ])
        .arg(&hdir)
        .args(["--fof-b", "2.0", "--fof-min-particles", "4", "--events"])
        .arg(&ev_path)
        .output()
        .unwrap();
    assert!(
        out_r.status.success(),
        "{}",
        String::from_utf8_lossy(&out_r.stderr)
    );
    assert!(hdir.join("halos_step_000002.json").exists());
    let ev_txt = fs::read_to_string(&ev_path).unwrap();
    assert!(ev_txt.contains("halo_detected"));

    // 7. --halos-dir without --halos-every fails cleanly.
    assert!(
        !Command::new(cli())
            .args(["run", "--from"])
            .arg(&init_snap)
            .args(["--steps", "1", "--halos-dir"])
            .arg(&hdir)
            .status()
            .unwrap()
            .success()
    );

    // 8. power-spectrum subcommand writes verified SHA-256-sealed JSON.
    let pk_path = dir.join("pk.json");
    let out_pk = Command::new(cli())
        .args(["power-spectrum"])
        .arg(&init_snap)
        .args(["--grid", "16", "--bins", "6", "--spacing", "log", "-o"])
        .arg(&pk_path)
        .output()
        .unwrap();
    assert!(
        out_pk.status.success(),
        "{}",
        String::from_utf8_lossy(&out_pk.stderr)
    );
    let pk_v: serde_json::Value = serde_json::from_slice(&fs::read(&pk_path).unwrap()).unwrap();
    assert_eq!(pk_v["format_version"], 1);
    assert_eq!(pk_v["payload"]["bins"].as_array().unwrap().len(), 6);
    assert_eq!(pk_v["spectrum_sha256"].as_str().unwrap().len(), 64);

    // 8b. --interlaced runs and produces a sealed spectrum with the same shape.
    let pki_path = dir.join("pk_interlaced.json");
    let out_pki = Command::new(cli())
        .args(["power-spectrum"])
        .arg(&init_snap)
        .args([
            "--grid",
            "16",
            "--bins",
            "6",
            "--spacing",
            "log",
            "--interlaced",
            "-o",
        ])
        .arg(&pki_path)
        .output()
        .unwrap();
    assert!(
        out_pki.status.success(),
        "{}",
        String::from_utf8_lossy(&out_pki.stderr)
    );
    let pki_v: serde_json::Value = serde_json::from_slice(&fs::read(&pki_path).unwrap()).unwrap();
    assert_eq!(pki_v["format_version"], 1);
    assert_eq!(pki_v["payload"]["bins"].as_array().unwrap().len(), 6);
    assert_eq!(pki_v["spectrum_sha256"].as_str().unwrap().len(), 64);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn i4_cli_checkpoint_rotate_and_resume_latest() {
    // [I4] CLI two-level rotation + `--resume-latest` end-to-end through the
    // compiled binary: rotated layout under `--checkpoint-dir`, then resuming
    // from the directory's highest-step checkpoint reaches the right step count.
    let dir = temp_dir("i4-rotate");
    let ckpt_dir = dir.join("ckpts");

    let run1 = Command::new(cli())
        .args([
            "run",
            "--config",
            repo_config("kepler_two_body.toml").to_str().unwrap(),
            "--steps",
            "20",
        ])
        .args([
            "--checkpoint-dir",
            ckpt_dir.to_str().unwrap(),
            "--checkpoint-every",
            "5",
            "--checkpoint-rotate",
            "--recent-keep",
            "2",
            "--milestone-every",
            "10",
            "--milestone-keep",
            "4",
        ])
        .args([
            "-o",
            dir.join("full20.json").to_str().unwrap(),
            "--overwrite",
        ])
        .output()
        .unwrap();
    assert!(
        run1.status.success(),
        "rotate run failed: {}",
        String::from_utf8_lossy(&run1.stderr)
    );

    let recent: Vec<String> = fs::read_dir(ckpt_dir.join("recent"))
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    let milestones: Vec<String> = fs::read_dir(ckpt_dir.join("milestones"))
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    assert_eq!(recent.len(), 2, "{recent:?}");
    assert!(
        recent.contains(&"checkpoint_step_000015.json".to_owned()),
        "{recent:?}"
    );
    assert!(
        recent.contains(&"checkpoint_step_000020.json".to_owned()),
        "{recent:?}"
    );
    assert!(
        milestones.contains(&"checkpoint_step_000010.json".to_owned()),
        "{milestones:?}"
    );
    assert!(
        milestones.contains(&"checkpoint_step_000020.json".to_owned()),
        "{milestones:?}"
    );

    // `--resume-latest` picks up step 20 from the directory and advances 5 more.
    let out2 = dir.join("resumed25.json");
    let run2 = Command::new(cli())
        .args([
            "resume",
            "--config",
            repo_config("kepler_two_body.toml").to_str().unwrap(),
            "--resume-latest",
            ckpt_dir.to_str().unwrap(),
            "--steps",
            "5",
        ])
        .args(["-o", out2.to_str().unwrap(), "--overwrite"])
        .output()
        .unwrap();
    assert!(
        run2.status.success(),
        "resume-latest failed: {}",
        String::from_utf8_lossy(&run2.stderr)
    );
    let env = load_snapshot(&out2).unwrap();
    assert_eq!(env.payload.state.step, 25.into());

    // `--from` and `--resume-latest` are mutually exclusive.
    let bad = Command::new(cli())
        .args([
            "resume",
            "--from",
            out2.to_str().unwrap(),
            "--resume-latest",
            ckpt_dir.to_str().unwrap(),
            "--steps",
            "1",
        ])
        .output()
        .unwrap();
    assert!(!bad.status.success());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn i5_cli_halos_percolation_advisory_warns() {
    // [Pass 2 / F1] `cosmogenesis halos` prints the percolation advisory to
    // stderr when a FoF group wraps the periodic box, and stays silent otherwise.
    let dir = temp_dir("i5-perc");
    let cfg_path = dir.join("mini_cosmo.toml");
    fs::write(
        &cfg_path,
        r#"
schema_version = 1
[universe]
name = "cli_mini_cosmo_perc"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 67.4
omega_m = 0.315
omega_k = 0.0
t_cmb_0_k = 2.72548
n_eff = 3.046
omega_lambda = 0.6849079066487018
[timeline]
initial_redshift = 0.8
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 50.0
velocity_convention = "canonical_comoving"
[initial_conditions]
kind = "uniform_lattice_perturbed"
n_side = 2
seed = 42
displacement_sigma_grid = 0.05
[integrator]
timestep_mode = "fixed_dln_a"
dln_a = 0.08
softening = 0.1
softening_unit = "grid_spacing"
gravity_solver = "ewald"
ewald_preset = "standard"
"#,
    )
    .unwrap();
    let init_snap = dir.join("init.json");
    let out = Command::new(cli())
        .args(["init"])
        .arg(&cfg_path)
        .args(["-o"])
        .arg(&init_snap)
        .args(["--overwrite"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "init failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    // b = 1.01 percolates the periodic lattice -> advisory on stderr.
    let perc = Command::new(cli())
        .args(["halos"])
        .arg(&init_snap)
        .args(["--linking-length-b", "1.01", "--min-particles", "2"])
        .output()
        .unwrap();
    assert!(
        perc.status.success(),
        "halos failed: {}",
        String::from_utf8_lossy(&perc.stderr)
    );
    assert!(
        String::from_utf8_lossy(&perc.stderr).contains("percolation"),
        "expected percolation advisory on stderr: {}",
        String::from_utf8_lossy(&perc.stderr)
    );

    // b = 0.2 finds nothing percolating -> no advisory.
    let clean = Command::new(cli())
        .args(["halos"])
        .arg(&init_snap)
        .args(["--linking-length-b", "0.2", "--min-particles", "2"])
        .output()
        .unwrap();
    assert!(clean.status.success());
    assert!(
        !String::from_utf8_lossy(&clean.stderr).contains("percolation"),
        "unexpected advisory: {}",
        String::from_utf8_lossy(&clean.stderr)
    );

    let _ = fs::remove_dir_all(&dir);
}
