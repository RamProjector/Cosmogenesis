//! Integration tests for the Phase 1 `cosmogenesis` CLI (`validate` and
//! `cosmology` subcommands).

use std::{
    fs,
    path::PathBuf,
    process::Command,
    sync::atomic::{AtomicU64, Ordering},
};

static COUNTER: AtomicU64 = AtomicU64::new(0);

fn cli_bin() -> &'static str {
    env!("CARGO_BIN_EXE_cosmogenesis")
}

fn default_config_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../configs/default_universe.toml")
}

fn write_temp_toml(contents: &str) -> PathBuf {
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join("cosmogenesis-cli-tests");
    fs::create_dir_all(&dir).unwrap();
    let path = dir.join(format!("cfg-{}-{id}.toml", std::process::id()));
    fs::write(&path, contents).unwrap();
    path
}

#[test]
fn validate_and_query_default_universe() {
    let cfg = default_config_path();
    let out = Command::new(cli_bin())
        .args(["validate", cfg.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("VALID:"));
    assert!(stdout.contains("planck_2018_flat_lcdm_reference"));

    let out_z0 = Command::new(cli_bin())
        .args(["cosmology", cfg.to_str().unwrap(), "--z", "0"])
        .output()
        .unwrap();
    assert!(out_z0.status.success());
    let s0 = String::from_utf8_lossy(&out_z0.stdout);
    assert!(s0.contains("cosmic_age t(a)"));
    assert!(s0.contains("13.79068"));

    let out_neg_z = Command::new(cli_bin())
        .args(["cosmology", cfg.to_str().unwrap(), "--z", "-0.5"])
        .output()
        .unwrap();
    assert!(
        out_neg_z.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out_neg_z.stderr)
    );

    let out_a = Command::new(cli_bin())
        .args(["cosmology", cfg.to_str().unwrap(), "--a", "0.5"])
        .output()
        .unwrap();
    assert!(out_a.status.success());

    // Mutually exclusive --z and --a must fail.
    let out_both = Command::new(cli_bin())
        .args(["cosmology", cfg.to_str().unwrap(), "--z", "0", "--a", "1"])
        .output()
        .unwrap();
    assert!(!out_both.status.success());
}

#[test]
fn rejects_invalid_configs_with_nonzero_exit() {
    let invalid_cases = [
        // Unknown key
        r#"
schema_version = 1
[universe]
name = "bad_unknown"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
extra_key = 42
[timeline]
initial_redshift = 10.0
final_redshift = 0.0
"#,
        // Bad closure
        r#"
schema_version = 1
[universe]
name = "bad_closure"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 0.5
omega_r = 0.0
omega_lambda = 0.8
omega_k = 0.0
[timeline]
initial_redshift = 10.0
final_redshift = 0.0
"#,
        // Wrong schema version
        r#"
schema_version = 2
[universe]
name = "bad_version"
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
"#,
        // Both initial_redshift and initial_scale_factor
        r#"
schema_version = 1
[universe]
name = "bad_timeline_dup"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 10.0
initial_scale_factor = 0.09
final_redshift = 0.0
"#,
        // Final earlier than initial
        r#"
schema_version = 1
[universe]
name = "bad_timeline_order"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_scale_factor = 1.0
final_scale_factor = 0.5
"#,
        // Invalid redshift z = -1
        r#"
schema_version = 1
[universe]
name = "bad_z"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 10.0
final_redshift = -1.0
"#,
        // Bounce inside timeline
        r#"
schema_version = 1
[universe]
name = "bounce"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 0.01
omega_r = 0.0
omega_lambda = 2.0
omega_k = -1.01
[timeline]
initial_scale_factor = 0.1
final_scale_factor = 1.0
"#,
        // Ambiguous radiation spec
        r#"
schema_version = 1
[universe]
name = "ambig_rad"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
t_cmb_0_k = 2.72548
n_eff = 3.046
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 10.0
final_redshift = 0.0
"#,
    ];

    for (idx, body) in invalid_cases.iter().enumerate() {
        let path = write_temp_toml(body);
        let out = Command::new(cli_bin())
            .args(["validate", path.to_str().unwrap()])
            .output()
            .unwrap();
        let _ = fs::remove_file(&path);
        assert!(
            !out.status.success(),
            "case {idx} unexpectedly passed:\n{}",
            String::from_utf8_lossy(&out.stdout)
        );
    }

    let missing = Command::new(cli_bin())
        .args(["validate", "/nonexistent/cosmogenesis_missing.toml"])
        .output()
        .unwrap();
    assert!(!missing.status.success());
}

#[test]
fn inspect_valid_and_corrupted_snapshots() {
    use std::collections::BTreeMap;

    use cosmogenesis_core::{
        CoordinateFrame, InitialConditionClass, Mass, MatterKind, ModelKind, ParticleId,
        ScaleFactor, StepCount, Vec3,
    };
    use cosmogenesis_storage::{
        ParticleSetV1, RngStateV1, SnapshotEnvelopeV1, SnapshotMetadataV1, SnapshotPayloadV1,
        SnapshotStateV1, VelocityConventionV1, WritePolicy, load_and_validate_config,
        save_snapshot,
    };

    let cfg = load_and_validate_config(&default_config_path()).unwrap();
    let box_l = 1.0e22;
    let mut model_kinds = BTreeMap::new();
    model_kinds.insert("cosmology".to_owned(), ModelKind::Dynamical);

    let payload = SnapshotPayloadV1 {
        metadata: SnapshotMetadataV1 {
            subgrid_states: Vec::new(),
            subgrid_pending_s_bits: Vec::new(),
            universe_name: cfg.metadata.name,
            config_sha256: cfg.config_sha256,
            initial_condition_class: InitialConditionClass::Demonstration,
            model_kinds,
            notes: None,
        },
        cosmology: cfg.cosmology,
        state: SnapshotStateV1 {
            step: StepCount::new(0),
            cosmic_time: None,
            scale_factor: ScaleFactor::PRESENT,
            coordinate_frame: CoordinateFrame::ComovingPeriodic,
            box_size_m: Some(box_l),
            velocity_convention: VelocityConventionV1::Peculiar,
            code_units_si: None,
            softening_breach_active: false,
            softening_breach_steps: 0,
        },
        rng: RngStateV1::chacha20([7u8; 32], 1, 0, Some(99)),
        particles: ParticleSetV1::new(
            vec![ParticleId::new(0)],
            vec![Mass::from_kg(1.0e40).unwrap()],
            vec![Vec3::try_new(0.25 * box_l, 0.5 * box_l, 0.75 * box_l).unwrap()],
            vec![Vec3::ZERO],
            vec![MatterKind::CombinedMatter],
            Some(box_l),
        )
        .unwrap(),
        events_state: Vec::new(),
    };
    let env = SnapshotEnvelopeV1::seal(payload).unwrap();

    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join("cosmogenesis-cli-tests");
    fs::create_dir_all(&dir).unwrap();
    let snap_path = dir.join(format!("snap-{}-{id}.json", std::process::id()));
    save_snapshot(&snap_path, &env, WritePolicy::Overwrite, true).unwrap();

    let ok_out = Command::new(cli_bin())
        .args(["inspect", snap_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        ok_out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&ok_out.stderr)
    );
    let stdout = String::from_utf8_lossy(&ok_out.stdout);
    assert!(stdout.contains("SNAPSHOT OK:"));
    assert!(stdout.contains(&env.payload_sha256));
    assert!(stdout.contains("particles       : 1"));

    // Corrupt a single byte and confirm non-zero exit.
    let corrupted = fs::read_to_string(&snap_path).unwrap().replacen(
        "planck_2018_flat_lcdm_reference",
        "planck_2018_flat_lcdm_referencE",
        1,
    );
    fs::write(&snap_path, corrupted).unwrap();
    let bad_out = Command::new(cli_bin())
        .args(["inspect", snap_path.to_str().unwrap()])
        .output()
        .unwrap();
    let _ = fs::remove_file(&snap_path);
    assert!(!bad_out.status.success());
    assert!(String::from_utf8_lossy(&bad_out.stderr).contains("checksum mismatch"));
}

#[test]
fn init_and_inspect_cli_workflow() {
    let stage_a =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../configs/demonstration_lattice.toml");
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join("cosmogenesis-cli-tests");
    fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join(format!("init-{}-{id}.json", std::process::id()));
    let bak_path = dir.join(format!("init-{}-{id}.json.bak", std::process::id()));

    // 1. Validate demonstration_lattice.toml.
    let val = Command::new(cli_bin())
        .args(["validate", stage_a.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        val.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&val.stderr)
    );
    assert!(String::from_utf8_lossy(&val.stdout).contains("box=10.000000 Mpc"));

    // 2. Init creates snapshot.
    let init1 = Command::new(cli_bin())
        .args([
            "init",
            stage_a.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        init1.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&init1.stderr)
    );
    let s1 = String::from_utf8_lossy(&init1.stdout);
    assert!(s1.contains("INITIALIZED:"));
    assert!(s1.contains("particles       : 512"));
    let orig_bytes = fs::read(&out_path).unwrap();

    // 3. Re-running init without overwrite flag fails and leaves bytes intact.
    let init_refuse = Command::new(cli_bin())
        .args([
            "init",
            stage_a.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!init_refuse.status.success());
    assert_eq!(fs::read(&out_path).unwrap(), orig_bytes);

    // 4. --overwrite-with-backup succeeds and creates .bak.
    let init_bak = Command::new(cli_bin())
        .args([
            "init",
            stage_a.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
            "--overwrite-with-backup",
            "--compact",
        ])
        .output()
        .unwrap();
    assert!(
        init_bak.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&init_bak.stderr)
    );
    assert_eq!(fs::read(&bak_path).unwrap(), orig_bytes);

    // 5. Inspect succeeds on the initialized snapshot.
    let insp = Command::new(cli_bin())
        .args(["inspect", out_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(insp.status.success());
    let si = String::from_utf8_lossy(&insp.stdout);
    assert!(si.contains("SNAPSHOT OK:"));
    assert!(si.contains("particles       : 512"));

    // 6. Init on background-only default_universe.toml fails cleanly.
    let init_missing = Command::new(cli_bin())
        .args([
            "init",
            default_config_path().to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
            "--overwrite",
        ])
        .output()
        .unwrap();
    assert!(!init_missing.status.success());

    let _ = fs::remove_file(&out_path);
    let _ = fs::remove_file(&bak_path);
}

fn planck_box_config_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../configs/planck_lcdm_box.toml")
}

fn parse_scalar(stdout: &str, key: &str) -> f64 {
    let line = stdout
        .lines()
        .find(|l| l.trim_start().starts_with(key))
        .unwrap_or_else(|| panic!("missing output line for {key}"));
    let value = line.split(':').nth(1).unwrap().trim();
    value
        .split_whitespace()
        .next()
        .unwrap()
        .parse::<f64>()
        .unwrap_or_else(|_| panic!("unparsable value for {key}: {value}"))
}

#[test]
fn recombination_reports_freezeout_and_decoupling() {
    let cfg = planck_box_config_path();
    let out = Command::new(cli_bin())
        .args(["recombination", cfg.to_str().unwrap(), "--steps", "2048"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("Recombination: planck_lcdm_16_100mpc"));
    assert!(stdout.contains("model: Peebles (1968) effective three-level atom + Compton T_b"));

    // Saha-valid initial condition and 10^-4-class Peebles freeze-out.
    let x_init = parse_scalar(&stdout, "x_e(initial)");
    assert!(x_init > 0.99, "x_e(initial) = {x_init}");
    let x_final = parse_scalar(&stdout, "x_e(final)");
    assert!(
        x_final > 1.0e-4 && x_final < 6.0e-4,
        "x_e(final) = {x_final}"
    );

    // Visibility-function decoupling peak near z = 1090 (Planck 2018: 1089.9).
    let z_star = parse_scalar(&stdout, "z_star");
    assert!(z_star > 1050.0 && z_star < 1120.0, "z_star = {z_star}");
    let z_half = parse_scalar(&stdout, "z(x_e = 0.5)");
    assert!(z_half > 1230.0 && z_half < 1320.0, "z_half = {z_half}");

    // Fixed probe rows including the decoupling epoch and today.
    assert!(stdout.contains("z = 1500.000000"));
    assert!(stdout.contains("z = 1090.000000"));
    assert!(stdout.contains("z = 0.000000"));
}

#[test]
fn recombination_rejects_invalid_arguments_and_configs() {
    let cfg = planck_box_config_path();

    // Below the minimum step count.
    let out_steps = Command::new(cli_bin())
        .args(["recombination", cfg.to_str().unwrap(), "--steps", "4"])
        .output()
        .unwrap();
    assert!(!out_steps.status.success());

    // Mass-fraction closure violation (X + Y > 1).
    let out_comp = Command::new(cli_bin())
        .args([
            "recombination",
            cfg.to_str().unwrap(),
            "--x-h",
            "0.8",
            "--y-he",
            "0.5",
        ])
        .output()
        .unwrap();
    assert!(!out_comp.status.success());

    // Config without omega_b: strict error, no fallback.
    let out_cfg = Command::new(cli_bin())
        .args(["recombination", default_config_path().to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!out_cfg.status.success());
    let err = String::from_utf8_lossy(&out_cfg.stderr);
    assert!(err.contains("omega_b"), "stderr: {err}");
}

#[test]
fn softening_advisory_printed_for_integrator_configs() {
    // P1 #7: `validate` prints the non-fatal softening advisory (eps/dq ratio
    // and the Power et al. (2003) alpha=2/alpha=4 band) whenever a config has
    // an integrator + box + resolvable particle count.
    let cfg = default_config_path()
        .parent()
        .unwrap()
        .join("planck_lcdm_box.toml");
    let out = std::process::Command::new(cli_bin())
        .args(["validate", cfg.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(out.status.success());
    let text = String::from_utf8_lossy(&out.stdout);
    assert!(text.contains("softening_advisory: eps/dq ="), "{text}");
    assert!(text.contains("Power et al. (2003) band"), "{text}");
    assert!(text.contains("alpha=2 revision"), "{text}");
    // No integrator -> no advisory line.
    let out2 = std::process::Command::new(cli_bin())
        .args(["validate", default_config_path().to_str().unwrap()])
        .output()
        .unwrap();
    assert!(out2.status.success());
    let text2 = String::from_utf8_lossy(&out2.stdout);
    assert!(!text2.contains("softening_advisory"), "{text2}");
}
