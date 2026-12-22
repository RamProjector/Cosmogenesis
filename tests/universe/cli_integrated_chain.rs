//! Stage A end-to-end integration pins (master development directive):
//! the NORMAL CLI workflow (config → init → run → step → resume) drives the
//! integrated [`cosmogenesis_universe::UniverseCoupler`] whenever the
//! configuration explicitly declares `[universe_evolution]`. Normal
//! checkpoints preserve ALL subgrid operator state (structure, star
//! formation, planets, and the shared coupling bookkeeping); resumed runs
//! keep causal citation continuity; independent runs are bitwise
//! reproducible. These tests drive the compiled binary — the real
//! user-facing path, not a test-only pathway.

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
    let dir = std::env::temp_dir().join(format!("cg-cli-u10-{tag}-{}-{id}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Explicit `[universe_evolution]` declaration: every scientifically
/// important parameter is spelled out (no buried defaults) and the model
/// identity strings name exactly which evolution models run.
const EVOLUTION_SECTION: &str = r#"
[universe_evolution]
structure_model = "monte_carlo_eps_merger_tree"
galaxy_model = "semi_analytic_single_zone"
planetary_model = "core_accretion_mmsn"
n_hosts = 3
base_seed = 20261218
structure_interval = 2
galaxy_interval = 2
planets_interval = 4
halo_mass_threshold_msun = 1.0e11
host_mass_msun = 1.0e12
end_redshift = 20.0
mass_resolution_msun = 1.0e10
smooth_accretion_frac = 0.02
delta_omega = 0.05
"#;

/// Minimal Stage-B box (8^3 particles) with gaussian_zeldovich_3d ICs so the
/// tree variance model derives sigma_8 from the validated initial
/// conditions, plus the explicit evolution declaration.
fn evolution_config() -> String {
    format!(
        r#"
schema_version = 1
[universe]
name = "u10_integrated"
description = "Stage A integrated universe-evolution end-to-end pin."
initial_condition_class = "physically_motivated"
[cosmology]
h0_km_s_mpc = 67.4
omega_m = 0.315
omega_b = 0.0493
omega_c = 0.2657
omega_k = 0.0
t_cmb_0_k = 2.72548
n_eff = 3.046
omega_lambda = 0.6849079066487018
[timeline]
initial_redshift = 6.0
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 32.0
velocity_convention = "canonical_comoving"
[initial_conditions]
kind = "gaussian_zeldovich_3d"
n_side = 8
seed = 20261218
stream = 0
n_s = 0.9649
sigma_8 = 0.811
[integrator]
timestep_mode = "fixed_dln_a"
dln_a = 0.08
softening = 0.1
softening_unit = "grid_spacing"
gravity_solver = "ewald"
ewald_preset = "standard"
[output]
diagnostics_every_steps = 1
write_policy = "create_new"
pretty_snapshots = false
{EVOLUTION_SECTION}"#
    )
}

fn assert_ok(out: &std::process::Output, what: &str) -> String {
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    assert!(
        out.status.success(),
        "{what} failed: {}\nstdout: {stdout}",
        String::from_utf8_lossy(&out.stderr)
    );
    stdout
}

#[test]
fn u10a_integrated_cli_universe_evolution_chain() {
    let dir = temp_dir("chain");
    let cfg_path = dir.join("u10.toml");
    fs::write(&cfg_path, evolution_config()).unwrap();

    // 1. validate — the explicit model identity passes.
    let out = Command::new(cli())
        .args(["validate"])
        .arg(&cfg_path)
        .output()
        .unwrap();
    let stdout = assert_ok(&out, "validate");
    assert!(
        stdout.contains("VALID:"),
        "unexpected validate output: {stdout}"
    );

    // 2. init.
    let init_snap = dir.join("init.json");
    let out = Command::new(cli())
        .args(["init"])
        .arg(&cfg_path)
        .args(["-o"])
        .arg(&init_snap)
        .output()
        .unwrap();
    assert_ok(&out, "init");

    // 3. integrated run: model identity is explicit in the normal workflow,
    //    and the event log carries galaxy + planetary outputs with causal
    //    citations through real data.
    let mid_snap = dir.join("mid.json");
    let ev1 = dir.join("events1.json");
    let out = Command::new(cli())
        .args(["run", "--config"])
        .arg(&cfg_path)
        .args(["--from"])
        .arg(&init_snap)
        .args(["--steps", "12", "--checkpoint"])
        .arg(&mid_snap)
        .args(["--events"])
        .arg(&ev1)
        .output()
        .unwrap();
    let stdout = assert_ok(&out, "integrated run");
    assert!(
        stdout.contains(
            "UNIVERSE EVOLUTION: structure=monte_carlo_eps_merger_tree \
             galaxy=semi_analytic_single_zone planetary=core_accretion_mmsn \
             hosts=3 base_seed=20261218"
        ),
        "model identity missing from run output: {stdout}"
    );
    let ev1_text = fs::read_to_string(&ev1).unwrap();
    assert!(
        ev1_text.contains("galaxy_star_formation"),
        "no galaxy star-formation events recorded"
    );
    assert!(
        ev1_text.contains("planet_formed"),
        "no planetary-formation events recorded"
    );
    assert!(
        ev1_text.contains("\"cites\""),
        "no causal citations in the event log"
    );

    // 4. the NORMAL checkpoint preserves every subgrid operator state,
    //    including the shared coupling bookkeeping.
    let mid = load_snapshot(&mid_snap).unwrap();
    let kinds: Vec<&str> = mid
        .payload
        .metadata
        .subgrid_states
        .iter()
        .map(|s| s.kind.as_str())
        .collect();
    assert_eq!(
        kinds,
        [
            "structure",
            "star_formation",
            "planets",
            "universe_coupling"
        ],
        "normal checkpoint must carry all operator states"
    );
    for st in &mid.payload.metadata.subgrid_states {
        assert!(!st.state.is_empty(), "empty state for {}", st.kind);
    }

    // 5. normal inspection still works on the coupled checkpoint.
    let out = Command::new(cli())
        .args(["inspect"])
        .arg(&mid_snap)
        .output()
        .unwrap();
    assert_ok(&out, "inspect coupled checkpoint");

    // 6. step continues through the same integrated path.
    let step_snap = dir.join("step13.json");
    let out = Command::new(cli())
        .args(["step", "--config"])
        .arg(&cfg_path)
        .args(["--from"])
        .arg(&mid_snap)
        .args(["-o"])
        .arg(&step_snap)
        .output()
        .unwrap();
    assert_ok(&out, "step from coupled checkpoint");

    // 7. resume continues the coupled history: citation continuity across
    //    restore is proven by planetary events citing recorded predecessors
    //    (a broken restore aborts with "citation to unrecorded emission").
    let final_snap = dir.join("final.json");
    let ev2 = dir.join("events2.json");
    let out = Command::new(cli())
        .args(["resume", "--config"])
        .arg(&cfg_path)
        .args(["--from"])
        .arg(&step_snap)
        .args(["--steps", "6", "--checkpoint"])
        .arg(&final_snap)
        .args(["--events"])
        .arg(&ev2)
        .output()
        .unwrap();
    let stdout = assert_ok(&out, "resume coupled run");
    assert!(
        stdout.contains("final_step=19"),
        "expected final_step=19 (12 + 1 + 6): {stdout}"
    );
    let ev2_text = fs::read_to_string(&ev2).unwrap();
    assert!(
        ev2_text.contains("planet_formed") && ev2_text.contains("\"cites\""),
        "resumed segment lost planetary citations"
    );

    // 8. reproducibility (acceptance criterion 9): an independent run with
    //    the same configuration reproduces the same state bitwise.
    let dir2 = temp_dir("chain2");
    let cfg2 = dir2.join("u10.toml");
    fs::write(&cfg2, evolution_config()).unwrap();
    let init2 = dir2.join("init.json");
    let out = Command::new(cli())
        .args(["init"])
        .arg(&cfg2)
        .args(["-o"])
        .arg(&init2)
        .output()
        .unwrap();
    assert_ok(&out, "init (independent)");
    let mid2 = dir2.join("mid.json");
    let out = Command::new(cli())
        .args(["run", "--config"])
        .arg(&cfg2)
        .args(["--from"])
        .arg(&init2)
        .args(["--steps", "12", "--checkpoint"])
        .arg(&mid2)
        .output()
        .unwrap();
    assert_ok(&out, "run (independent)");
    assert_eq!(
        mid.payload_sha256,
        load_snapshot(&mid2).unwrap().payload_sha256,
        "same configuration must reproduce the same coupled state bitwise"
    );

    // 9. 0-ULP resume (acceptance criterion 8): the split history
    //    (12 + 1 + 6 steps) equals an uninterrupted 19-step run bitwise.
    let direct = dir2.join("direct19.json");
    let out = Command::new(cli())
        .args(["run", "--config"])
        .arg(&cfg2)
        .args(["--from"])
        .arg(&init2)
        .args(["--steps", "19", "--checkpoint"])
        .arg(&direct)
        .output()
        .unwrap();
    assert_ok(&out, "direct 19-step run");
    assert_eq!(
        load_snapshot(&direct).unwrap().payload_sha256,
        load_snapshot(&final_snap).unwrap().payload_sha256,
        "split coupled run must equal an uninterrupted run bitwise"
    );
}

#[test]
fn u10b_universe_evolution_config_validation_refusals() {
    // Unknown model identity strings are refused (never silently mapped to a
    // default model).
    let dir = temp_dir("validate");
    let bad = evolution_config().replace(
        "structure_model = \"monte_carlo_eps_merger_tree\"",
        "structure_model = \"live_fof_linked_galaxies\"",
    );
    let p = dir.join("bad_model.toml");
    fs::write(&p, bad).unwrap();
    let out = Command::new(cli())
        .args(["validate"])
        .arg(&p)
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "unknown structure_model must be refused"
    );
    let text = format!(
        "{}{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(
        text.contains("structure_model"),
        "missing model refusal: {text}"
    );

    // Out-of-range parameters are refused.
    let bad = evolution_config().replace("n_hosts = 3", "n_hosts = 0");
    let p = dir.join("bad_hosts.toml");
    fs::write(&p, bad).unwrap();
    let out = Command::new(cli())
        .args(["validate"])
        .arg(&p)
        .output()
        .unwrap();
    assert!(!out.status.success(), "n_hosts = 0 must be refused");
    let text = format!(
        "{}{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(text.contains("n_hosts"), "missing n_hosts refusal: {text}");

    // Mid-run parameter changes that would fabricate physics are refused:
    // the tree variance model derives sigma_8 from gaussian_zeldovich_3d ICs,
    // so evolution with non-Gaussian ICs is rejected with a clear message.
    let lattice = evolution_config()
        .replace(
            r#"kind = "gaussian_zeldovich_3d"
n_side = 8
seed = 20261218
stream = 0
n_s = 0.9649
sigma_8 = 0.811"#,
            r#"kind = "uniform_lattice_perturbed"
n_side = 2
seed = 42
displacement_sigma_grid = 0.05"#,
        )
        .replace(
            "initial_condition_class = \"physically_motivated\"",
            "initial_condition_class = \"demonstration\"",
        );
    let p = dir.join("lattice_evo.toml");
    fs::write(&p, lattice).unwrap();
    let init_snap = dir.join("lattice_init.json");
    let out = Command::new(cli())
        .args(["init"])
        .arg(&p)
        .args(["-o"])
        .arg(&init_snap)
        .output()
        .unwrap();
    assert_ok(&out, "init lattice config");
    let out = Command::new(cli())
        .args(["run", "--config"])
        .arg(&p)
        .args(["--from"])
        .arg(&init_snap)
        .args(["--steps", "2", "--checkpoint"])
        .arg(dir.join("lattice_mid.json"))
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "evolution without a sigma_8 source must be refused"
    );
    let text = format!(
        "{}{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(
        text.contains("gaussian_zeldovich"),
        "missing sigma_8-source refusal: {text}"
    );
}

/// Stage B end-to-end observation pipeline (directive §10, the 12-step
/// chain): a valid coupled config initializes, the coupler runs one real
/// step, real galaxy / star-formation / planetary outputs are observable,
/// the read-only observation export verifies against operator and event
/// data, a checkpoint restores, the run continues, and the second export
/// verifies record identity and lineage. Drives the compiled binary.
#[test]
fn u10d_observation_pipeline_end_to_end() {
    use cosmogenesis_storage::observation::{ObjectCategory, ObservationExportV1, PositionSource};

    let dir = temp_dir("obs");
    let cfg_path = dir.join("u10d.toml");
    // Steps 1–2: valid config with explicit coupled operator settings; all
    // cadences at 1 so one step executes every real operator.
    let cfg = evolution_config().replace(
        "structure_interval = 2\ngalaxy_interval = 2\nplanets_interval = 4",
        "structure_interval = 1\ngalaxy_interval = 1\nplanets_interval = 1",
    );
    assert!(cfg.contains("structure_interval = 1"), "cadence override");
    fs::write(&cfg_path, &cfg).unwrap();
    let out = Command::new(cli())
        .args(["validate"])
        .arg(&cfg_path)
        .output()
        .unwrap();
    let stdout = assert_ok(&out, "validate");
    assert!(stdout.contains("VALID:"));

    let init_snap = dir.join("init.json");
    let out = Command::new(cli())
        .args(["init"])
        .arg(&cfg_path)
        .args(["-o"])
        .arg(&init_snap)
        .output()
        .unwrap();
    assert_ok(&out, "init");

    // Step 3: run the coupler for one real simulation step.
    let step1 = dir.join("step1.json");
    let ev1 = dir.join("events1.json");
    let out = Command::new(cli())
        .args(["run", "--config"])
        .arg(&cfg_path)
        .args(["--from"])
        .arg(&init_snap)
        .args(["--steps", "1", "--checkpoint"])
        .arg(&step1)
        .args(["--events"])
        .arg(&ev1)
        .output()
        .unwrap();
    let stdout = assert_ok(&out, "one-step run");
    assert!(
        stdout.contains("UNIVERSE EVOLUTION:"),
        "coupled identity missing: {stdout}"
    );

    // Step 4: real galaxy outputs are observable in the operator state.
    let snap1 = load_snapshot(&step1).unwrap();
    let sf_blob = snap1
        .payload
        .metadata
        .subgrid_states
        .iter()
        .find(|s| s.kind == "star_formation")
        .expect("star_formation state");
    let gst: cosmogenesis_universe::GalaxyOperatorState =
        serde_json::from_slice(&sf_blob.state).unwrap();
    assert_eq!(gst.galaxies.len(), 3);
    for g in &gst.galaxies {
        assert!(
            (1..=3).contains(&g.halo_id),
            "galaxy {} must cite its host halo, got {}",
            g.galaxy_id,
            g.halo_id
        );
        assert!(g.cold_gas_msun.is_finite() && g.cold_gas_msun >= 0.0);
        assert!(g.stellar_mass_msun.is_finite() && g.stellar_mass_msun >= 0.0);
        assert!(g.smbh_mass_msun.is_finite());
    }
    assert!(
        gst.galaxies.iter().any(|g| g.accreted_msun > 0.0),
        "real accretion must deliver baryons on the first step"
    );
    assert!(
        gst.galaxies.iter().any(|g| g.stellar_mass_msun > 0.0),
        "real star formation must occur on the first step"
    );

    // Step 5: one real star-formation episode with causal citations.
    let ev1_text = fs::read_to_string(&ev1).unwrap();
    assert!(
        ev1_text.contains("galaxy_star_formation"),
        "no real star-formation episode after the first step"
    );
    assert!(ev1_text.contains("\"cites\""), "episodes must cite causes");

    // Step 6: real planetary-system outputs with individual planet records.
    let planets_blob = snap1
        .payload
        .metadata
        .subgrid_states
        .iter()
        .find(|s| s.kind == "planets")
        .expect("planets state");
    let pst: cosmogenesis_universe::PlanetaryOperatorState =
        serde_json::from_slice(&planets_blob.state).unwrap();
    let sampled = pst
        .sampled
        .iter()
        .find(|s| !s.planets.is_empty())
        .expect("a sampled planetary system with preserved planet outcomes");
    for p in &sampled.planets {
        assert!(p.mass_mearth > 0.0 && p.a_au > 0.0);
        assert!(!p.pathway.is_empty());
    }
    assert!(ev1_text.contains("planet_formed"));

    // Step 7: export the observation record (FoF halos with documented
    // loose linking so the unevolved lattice still yields real groups).
    let export1 = dir.join("export1.json");
    let out = Command::new(cli())
        .args(["observation"])
        .arg(&step1)
        .args(["--config"])
        .arg(&cfg_path)
        .args([
            "--halos",
            "--linking-length-b",
            "2.0",
            "--min-particles",
            "2",
            "-o",
        ])
        .arg(&export1)
        .output()
        .unwrap();
    let stdout = assert_ok(&out, "observation export");
    assert!(stdout.contains("OBSERVATION EXPORT:"), "{stdout}");
    assert!(stdout.contains("unplaced"), "{stdout}");

    // Step 8: verify the records against the operator and event data.
    let doc = ObservationExportV1::from_json(&fs::read_to_string(&export1).unwrap()).unwrap();
    doc.validate().unwrap();
    assert_eq!(doc.snapshot_payload_sha256, snap1.payload_sha256);
    assert_eq!(doc.config_sha256, snap1.payload.metadata.config_sha256);
    assert_eq!(
        doc.model_identity.structure_model, "monte_carlo_eps_merger_tree",
        "model provenance must be explicit"
    );
    let counts = doc.counts_by_category();
    assert_eq!(counts[&ObjectCategory::Particle], 512);
    assert_eq!(counts[&ObjectCategory::Galaxy], 3);
    for g in &gst.galaxies {
        let rec = doc
            .objects
            .iter()
            .find(|o| o.id.category == ObjectCategory::Galaxy && o.id.id == g.galaxy_id)
            .expect("galaxy record");
        assert_eq!(
            rec.properties["stellar_mass_msun"].to_bits(),
            g.stellar_mass_msun.to_bits()
        );
        assert_eq!(
            rec.properties["cold_gas_msun"].to_bits(),
            g.cold_gas_msun.to_bits()
        );
        assert_eq!(rec.spatial.status, PositionSource::Unplaced);
        assert!(
            rec.spatial.position_m.is_none(),
            "never invented coordinates"
        );
    }
    for p in &sampled.planets {
        let rec = doc
            .objects
            .iter()
            .find(|o| o.id.category == ObjectCategory::Planet && o.id.id == p.planet_id)
            .expect("planet record");
        assert_eq!(
            rec.properties["mass_mearth"].to_bits(),
            p.mass_mearth.to_bits()
        );
        assert_eq!(rec.properties["a_au"].to_bits(), p.a_au.to_bits());
        assert_eq!(rec.labels["pathway"], p.pathway);
        assert_eq!(rec.spatial.status, PositionSource::Unplaced);
    }
    // Star-formation episodes cite their real events and parents.
    let n_episodes = counts[&ObjectCategory::StarFormationEpisode];
    assert!(n_episodes >= 1);
    for o in &doc.objects {
        if o.id.category == ObjectCategory::StarFormationEpisode {
            assert_eq!(o.events.len(), 1);
            assert_eq!(o.events[0].kind, "galaxy_star_formation");
            assert!(
                o.parents
                    .iter()
                    .all(|p| doc.objects.iter().any(|q| q.id == *p))
            );
        }
    }
    // Placed records carry real coordinates with an explicit source.
    for o in &doc.objects {
        match o.id.category {
            ObjectCategory::Particle => {
                assert_eq!(o.spatial.status, PositionSource::SnapshotParticle);
                assert!(o.spatial.position_m.is_some());
            }
            ObjectCategory::FofHalo => {
                assert_eq!(o.spatial.status, PositionSource::FofCenterOfMass);
                assert!(o.spatial.position_m.is_some());
            }
            ObjectCategory::MonteCarloHostHalo
            | ObjectCategory::Galaxy
            | ObjectCategory::StellarSystem
            | ObjectCategory::PlanetarySystem
            | ObjectCategory::Planet
            | ObjectCategory::StarFormationEpisode => {
                assert_eq!(o.spatial.status, PositionSource::Unplaced);
                assert!(o.spatial.position_m.is_none());
            }
        }
    }

    // Steps 9–11: the checkpoint restores and the run continues two steps.
    let step3 = dir.join("step3.json");
    let ev2 = dir.join("events2.json");
    let out = Command::new(cli())
        .args(["run", "--config"])
        .arg(&cfg_path)
        .args(["--from"])
        .arg(&step1)
        .args(["--steps", "2", "--checkpoint"])
        .arg(&step3)
        .args(["--events"])
        .arg(&ev2)
        .output()
        .unwrap();
    assert_ok(&out, "restore + continue");

    // Step 12: export again and verify records and lineage.
    let export2 = dir.join("export2.json");
    let out = Command::new(cli())
        .args(["observation"])
        .arg(&step3)
        .args(["--config"])
        .arg(&cfg_path)
        .args(["-o"])
        .arg(&export2)
        .output()
        .unwrap();
    assert_ok(&out, "second export");
    let doc2 = ObservationExportV1::from_json(&fs::read_to_string(&export2).unwrap()).unwrap();
    doc2.validate().unwrap();
    // Lineage: same config identity and model identity across the restore.
    assert_eq!(doc2.config_sha256, doc.config_sha256);
    assert_eq!(doc2.model_identity, doc.model_identity);
    assert_ne!(doc2.snapshot_payload_sha256, doc.snapshot_payload_sha256);
    // Record identity: pre-existing galaxy and planet records survive the
    // checkpoint/restore unchanged (identifier continuity, no duplicates).
    for o in &doc.objects {
        if matches!(
            o.id.category,
            ObjectCategory::Galaxy | ObjectCategory::Planet | ObjectCategory::MonteCarloHostHalo
        ) {
            let again = doc2
                .objects
                .iter()
                .find(|q| q.id == o.id)
                .unwrap_or_else(|| panic!("record {:?} must survive restore", o.id));
            if o.id.category == ObjectCategory::Planet {
                assert_eq!(
                    again.properties["mass_mearth"].to_bits(),
                    o.properties["mass_mearth"].to_bits(),
                    "planet outcomes must survive restore exactly"
                );
            }
        }
    }
    let counts2 = doc2.counts_by_category();
    assert_eq!(counts2[&ObjectCategory::Particle], 512);
    assert!(
        counts2[&ObjectCategory::Planet] >= counts[&ObjectCategory::Planet],
        "continued simulation preserves prior planet records"
    );
}
