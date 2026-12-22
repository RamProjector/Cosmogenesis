//! Integration tests for `cosmogenesis-initial-conditions` covering roadmap
//! benchmarks `R1`–`R4`, plus analytic 1D Zel'dovich pancake and explicit
//! small-`N` particle-list generators.

use std::{
    f64::consts::TAU,
    fs,
    path::PathBuf,
    sync::atomic::{AtomicU64, Ordering},
};

use cosmogenesis_core::{
    CoordinateFrame, CosmicTime, InitialConditionClass, MatterKind, ScaleFactor,
    constants::{ASTRONOMICAL_UNIT_M, MEGAPARSEC_M, METERS_PER_KILOMETER, NOMINAL_SOLAR_MASS_KG},
};
use cosmogenesis_cosmology::{CosmologyParams, critical_density, hubble_rate};
use cosmogenesis_initial_conditions::{
    DeterministicRng, InitialConditionError, LatticePerturbationParams, ZeldovichPancakeParams,
    generate_initial_conditions, generate_uniform_lattice_perturbed, generate_zeldovich_pancake_1d,
};
use cosmogenesis_storage::{
    Axis, VelocityConventionV1, WritePolicy, load_and_validate_config, load_snapshot,
    parse_and_validate_config, save_snapshot,
};

static COUNTER: AtomicU64 = AtomicU64::new(0);

fn config_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs")
        .join(name)
}

fn temp_file(label: &str) -> PathBuf {
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join("cosmogenesis-ic-tests");
    fs::create_dir_all(&dir).unwrap();
    dir.join(format!("{label}-{}-{id}.json", std::process::id()))
}

#[test]
fn r1_deterministic_stage_a_reproducibility_and_default_hash_preserved() {
    // Phase 1 default_universe.toml must retain its exact Phase 2A config_sha256.
    let default_cfg = load_and_validate_config(&config_path("default_universe.toml")).unwrap();
    assert_eq!(
        default_cfg.config_sha256,
        "58be3c2d40a23910898242c9133f4d205c3d5180d326783a439ed7dc08aee37e"
    );
    assert!(matches!(
        generate_initial_conditions(&default_cfg),
        Err(InitialConditionError::MissingDomain)
    ));

    let cfg = load_and_validate_config(&config_path("demonstration_lattice.toml")).unwrap();
    assert_eq!(
        cfg.metadata.initial_condition_class,
        InitialConditionClass::Demonstration
    );

    let g1 = generate_initial_conditions(&cfg).unwrap();
    let g2 = generate_initial_conditions(&cfg).unwrap();

    assert_eq!(g1.snapshot.payload_sha256, g2.snapshot.payload_sha256);
    assert_eq!(g1.snapshot.payload.rng, g2.snapshot.payload.rng);
    assert_eq!(g1.snapshot.payload.particles.len(), 512);
    assert_eq!(g1.rng.word_pos(), g2.rng.word_pos());
    assert!(g1.rng.word_pos() > 0);

    let p1 = &g1.snapshot.payload.particles;
    let p2 = &g2.snapshot.payload.particles;
    assert_eq!(p1.ids, p2.ids);
    assert_eq!(p1.kinds, p2.kinds);
    for i in 0..p1.len() {
        assert_eq!(
            p1.masses_kg[i].as_kg().to_bits(),
            p2.masses_kg[i].as_kg().to_bits()
        );
        for axis in 0..3 {
            assert_eq!(
                p1.positions_m[i].to_array()[axis].to_bits(),
                p2.positions_m[i].to_array()[axis].to_bits()
            );
            assert_eq!(
                p1.velocities_m_s[i].to_array()[axis].to_bits(),
                p2.velocities_m_s[i].to_array()[axis].to_bits()
            );
        }
    }
}

#[test]
fn r2_seed_and_stream_sensitivity() {
    let cosmo = CosmologyParams::planck_2018_flat_reference().unwrap();
    let a_init = ScaleFactor::new(1.0 / 51.0).unwrap();
    let params = LatticePerturbationParams {
        n_side: 4,
        box_size_m: 10.0 * MEGAPARSEC_M,
        displacement_sigma_grid: 0.05,
        velocity_sigma_km_s: 25.0,
        sinusoid_amplitude_grid: 0.0,
        sinusoid_mode: 1,
        matter_kind: MatterKind::DarkMatter,
        velocity_convention: VelocityConventionV1::CanonicalComoving,
    };

    let mut r_a = DeterministicRng::from_seed_u64(42, 0);
    let mut r_b = DeterministicRng::from_seed_u64(43, 0);
    let mut r_c = DeterministicRng::from_seed_u64(42, 1);

    let (pa, _) = generate_uniform_lattice_perturbed(&cosmo, a_init, &params, &mut r_a).unwrap();
    let (pb, _) = generate_uniform_lattice_perturbed(&cosmo, a_init, &params, &mut r_b).unwrap();
    let (pc, _) = generate_uniform_lattice_perturbed(&cosmo, a_init, &params, &mut r_c).unwrap();

    assert_ne!(pa.positions_m, pb.positions_m);
    assert_ne!(pa.velocities_m_s, pb.velocities_m_s);
    assert_ne!(pa.positions_m, pc.positions_m);
    assert_ne!(pb.positions_m, pc.positions_m);
}

#[test]
fn r3_mass_density_conservation_centering_and_wrapping() {
    let cosmo = CosmologyParams::planck_2018_flat_reference().unwrap();
    let a_init = ScaleFactor::new(0.02).unwrap();
    let box_l = 25.0 * MEGAPARSEC_M;
    let rho_crit_0 = critical_density(cosmo.h0()).unwrap().as_kg_m3();
    let expected_mass = cosmo.omega_m().get() * rho_crit_0 * box_l.powi(3);

    for n_side in [4u32, 8u32, 10u32] {
        let params = LatticePerturbationParams {
            n_side,
            box_size_m: box_l,
            displacement_sigma_grid: 0.15,
            velocity_sigma_km_s: 50.0,
            sinusoid_amplitude_grid: 0.05,
            sinusoid_mode: 1,
            matter_kind: MatterKind::CombinedMatter,
            velocity_convention: VelocityConventionV1::Peculiar,
        };
        let mut rng = DeterministicRng::from_seed_u64(777, 2);
        let (particles, diag) =
            generate_uniform_lattice_perturbed(&cosmo, a_init, &params, &mut rng).unwrap();

        let n = (n_side as usize).pow(3);
        assert_eq!(particles.len(), n);

        // Total mass within 1e-12 relative error of Omega_m * rho_crit,0 * L^3.
        let rel_mass_err = ((particles.total_mass_kg() - expected_mass) / expected_mass).abs();
        assert!(
            rel_mass_err <= 1.0e-12,
            "n_side={n_side} rel_mass_err={rel_mass_err:.3e}"
        );

        // Mean displacement (pre-wrapping) zero-centered to near machine precision.
        let mean_d = diag.mean_displacement_m.unwrap();
        for (axis, &d) in mean_d.iter().enumerate() {
            assert!(
                d.abs() <= 1.0e-14 * box_l,
                "n_side={n_side} axis={axis} mean_d={d:.3e}"
            );
        }

        // Mean velocity zero-centered.
        let mut mean_v = [0.0_f64; 3];
        for v in &particles.velocities_m_s {
            let arr = v.to_array();
            for (acc, &comp) in mean_v.iter_mut().zip(&arr) {
                *acc += comp;
            }
        }
        for (axis, mv) in mean_v.iter_mut().enumerate() {
            *mv /= n as f64;
            assert!(
                mv.abs() <= 1.0e-12 * 50.0 * METERS_PER_KILOMETER,
                "n_side={n_side} axis={axis} mean_v={mv:.3e}"
            );
        }

        // All positions strictly within [0, L)^3.
        for pos in &particles.positions_m {
            for &c in &pos.to_array() {
                assert!((0.0..box_l).contains(&c));
            }
        }

        // Compare canonical_comoving vs peculiar: p = a * v_pec identically.
        let mut can_params = params;
        can_params.velocity_convention = VelocityConventionV1::CanonicalComoving;
        let mut rng_can = DeterministicRng::from_seed_u64(777, 2);
        let (p_can, _) =
            generate_uniform_lattice_perturbed(&cosmo, a_init, &can_params, &mut rng_can).unwrap();
        for i in 0..n {
            for axis in 0..3 {
                assert_eq!(
                    p_can.velocities_m_s[i].to_array()[axis],
                    particles.velocities_m_s[i].to_array()[axis] * a_init.get()
                );
            }
        }
    }
}

#[test]
fn r4_snapshot_round_trip_and_live_chacha20_1000_draws() {
    let cfg = load_and_validate_config(&config_path("demonstration_lattice.toml")).unwrap();
    let mut generated = generate_initial_conditions(&cfg).unwrap();

    for pretty in [true, false] {
        let path = temp_file(if pretty { "r4-pretty" } else { "r4-compact" });
        save_snapshot(&path, &generated.snapshot, WritePolicy::CreateNew, pretty).unwrap();
        let loaded = load_snapshot(&path).unwrap();
        let _ = fs::remove_file(&path);

        assert_eq!(loaded.payload_sha256, generated.snapshot.payload_sha256);

        // Exact f64 bits for every particle.
        let orig = &generated.snapshot.payload.particles;
        let back = &loaded.payload.particles;
        assert_eq!(orig.len(), back.len());
        for i in 0..orig.len() {
            assert_eq!(
                orig.masses_kg[i].as_kg().to_bits(),
                back.masses_kg[i].as_kg().to_bits()
            );
            for axis in 0..3 {
                assert_eq!(
                    orig.positions_m[i].to_array()[axis].to_bits(),
                    back.positions_m[i].to_array()[axis].to_bits()
                );
                assert_eq!(
                    orig.velocities_m_s[i].to_array()[axis].to_bits(),
                    back.velocities_m_s[i].to_array()[axis].to_bits()
                );
            }
        }

        // Next 1,000 u64 draws and 500 Box-Muller pairs (1,000 f64s) are bit-identical.
        let mut live_clone = generated.rng.clone();
        let mut restored = DeterministicRng::from_state(&loaded.payload.rng).unwrap();
        assert_eq!(live_clone.word_pos(), restored.word_pos());
        assert_eq!(live_clone.stream(), restored.stream());

        for _ in 0..1_000 {
            assert_eq!(live_clone.next_u64(), restored.next_u64());
        }
        for _ in 0..500 {
            let (a0, a1) = live_clone.standard_normal_pair();
            let (b0, b1) = restored.standard_normal_pair();
            assert_eq!(a0.to_bits(), b0.to_bits());
            assert_eq!(a1.to_bits(), b1.to_bits());
        }
    }

    // Also verify resuming mid-block after an odd number of u32 draws.
    let _ = generated.rng.next_u32();
    let _ = generated.rng.next_u32();
    let _ = generated.rng.next_u32();
    let state = generated.rng.to_state();
    let mut restored_mid = DeterministicRng::from_state(&state).unwrap();
    for _ in 0..1_000 {
        assert_eq!(generated.rng.next_u32(), restored_mid.next_u32());
    }
}

#[test]
fn zeldovich_pancake_1d_exact_and_guards() {
    let toml_eds = r#"
schema_version = 1
[universe]
name = "eds_pancake_g9"
initial_condition_class = "analytic_benchmark"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 50.0
final_redshift = 1.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 10.0
velocity_convention = "canonical_comoving"
[initial_conditions]
kind = "zeldovich_pancake_1d"
n_side = 8
crossing_redshift = 1.0
mode = 1
axis = "x"
"#;
    let cfg = parse_and_validate_config(toml_eds, "pancake").unwrap();
    let generated = generate_initial_conditions(&cfg).unwrap();
    assert_eq!(generated.rng.word_pos(), 0); // Purely analytic: draws zero RNG words.

    let box_l = 10.0 * MEGAPARSEC_M;
    let dq = box_l / 8.0;
    let k = TAU / box_l;
    let a = 1.0 / 51.0;
    let a_cross = 0.5;
    let h_a = hubble_rate(&cfg.cosmology, cfg.a_init)
        .unwrap()
        .as_inv_seconds();

    let p = &generated.snapshot.payload.particles;
    for ix in 0..8 {
        let qx = (ix as f64 + 0.5) * dq;
        let expected_disp = (a / (k * a_cross)) * (k * qx).sin();
        let expected_x = qx + expected_disp;
        let expected_p = a * a * h_a * expected_disp;
        for iy in 0..8 {
            for iz in 0..8 {
                let idx = (ix * 8 + iy) * 8 + iz;
                let pos = p.positions_m[idx].to_array();
                let vel = p.velocities_m_s[idx].to_array();
                assert!((pos[0] - expected_x).abs() <= 1.0e-14 * box_l);
                assert!((pos[1] - (iy as f64 + 0.5) * dq).abs() <= 1.0e-14 * box_l);
                assert!((pos[2] - (iz as f64 + 0.5) * dq).abs() <= 1.0e-14 * box_l);
                assert!((vel[0] - expected_p).abs() <= 1.0e-14 * expected_p.abs().max(1.0));
                assert_eq!(vel[1], 0.0);
                assert_eq!(vel[2], 0.0);
            }
        }
    }

    // Mass conservation and zero-mean displacement (by cell-centered sine symmetry).
    let target_m = generated.diagnostics.target_total_mass_kg.unwrap();
    assert!(((p.total_mass_kg() - target_m) / target_m).abs() <= 1.0e-12);
    let mean_d = generated.diagnostics.mean_displacement_m.unwrap();
    assert!(mean_d[0].abs() <= 1.0e-14 * box_l);

    // Reject non-EdS cosmology (Planck 2018).
    let planck = CosmologyParams::planck_2018_flat_reference().unwrap();
    let bad_params = ZeldovichPancakeParams {
        n_side: 8,
        box_size_m: box_l,
        a_cross: ScaleFactor::new(0.5).unwrap(),
        mode: 1,
        axis: Axis::Y,
        matter_kind: MatterKind::CombinedMatter,
        velocity_convention: VelocityConventionV1::Peculiar,
    };
    assert!(matches!(
        generate_zeldovich_pancake_1d(&planck, cfg.a_init, &bad_params),
        Err(InitialConditionError::InvalidParameters(_))
    ));

    // Reject post-shell-crossing a_cross <= a_init.
    let mut crossed = bad_params;
    crossed.a_cross = cfg.a_init;
    assert!(matches!(
        generate_zeldovich_pancake_1d(&cfg.cosmology, cfg.a_init, &crossed),
        Err(InitialConditionError::InvalidParameters(_))
    ));
}

#[test]
fn explicit_particles_kepler_units_and_guards() {
    let toml_kepler = r#"
schema_version = 1
[universe]
name = "kepler_two_body"
initial_condition_class = "analytic_benchmark"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_scale_factor = 1.0
final_scale_factor = 1.0
[domain]
coordinate_frame = "isolated_cartesian"
[initial_conditions]
kind = "explicit_particles"
mass_unit = "solar_mass"
length_unit = "au"
velocity_unit = "km_s"

[[initial_conditions.particles]]
mass = 1.0
position = [0.0, 0.0, 0.0]
velocity = [0.0, 0.0, 0.0]
kind = "baryonic"

[[initial_conditions.particles]]
mass = 0.0
position = [1.0, 0.0, 0.0]
velocity = [0.0, 29.78, 0.0]
kind = "test_particle"
"#;
    let cfg = parse_and_validate_config(toml_kepler, "kepler").unwrap();
    let generated = generate_initial_conditions(&cfg).unwrap();
    let state = &generated.snapshot.payload.state;
    assert_eq!(state.coordinate_frame, CoordinateFrame::IsolatedCartesian);
    assert_eq!(state.velocity_convention, VelocityConventionV1::Proper);
    assert_eq!(state.box_size_m, None);
    assert_eq!(state.cosmic_time, Some(CosmicTime::ZERO));

    let p = &generated.snapshot.payload.particles;
    assert_eq!(p.len(), 2);
    assert_eq!(p.masses_kg[0].as_kg(), NOMINAL_SOLAR_MASS_KG);
    assert_eq!(p.masses_kg[1].as_kg(), 0.0);
    assert_eq!(p.positions_m[1].x(), ASTRONOMICAL_UNIT_M);
    assert_eq!(p.velocities_m_s[1].y(), 29.78 * METERS_PER_KILOMETER);

    // Reject out-of-box explicit particle in comoving_periodic (no silent wrapping).
    let bad_periodic = r#"
schema_version = 1
[universe]
name = "bad_explicit"
initial_condition_class = "analytic_benchmark"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_scale_factor = 1.0
final_scale_factor = 1.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 1.0
[initial_conditions]
kind = "explicit_particles"
length_unit = "mpc"
[[initial_conditions.particles]]
mass = 1.0
position = [1.5, 0.0, 0.0]
velocity = [0.0, 0.0, 0.0]
"#;
    let bad_cfg = parse_and_validate_config(bad_periodic, "bad_explicit").unwrap();
    assert!(generate_initial_conditions(&bad_cfg).is_err());

    // Reject omega_m = 0 for uniform lattice.
    let zero_m = CosmologyParams::de_sitter(cfg.cosmology.h0()).unwrap();
    let mut rng = DeterministicRng::from_seed_u64(1, 0);
    let lp = LatticePerturbationParams {
        n_side: 2,
        box_size_m: MEGAPARSEC_M,
        displacement_sigma_grid: 0.0,
        velocity_sigma_km_s: 0.0,
        sinusoid_amplitude_grid: 0.0,
        sinusoid_mode: 1,
        matter_kind: MatterKind::CombinedMatter,
        velocity_convention: VelocityConventionV1::Peculiar,
    };
    assert!(matches!(
        generate_uniform_lattice_perturbed(&zero_m, ScaleFactor::PRESENT, &lp, &mut rng),
        Err(InitialConditionError::InvalidParameters(_))
    ));
}

#[test]
fn stage_b_gaussian_zeldovich_3d_determinism_variance_coupling_and_guards() {
    use cosmogenesis_core::{InitialConditionClass, ModelKind};
    use cosmogenesis_cosmology::{hubble_rate, linear_growth};
    use cosmogenesis_initial_conditions::{
        EisensteinHu98, GaussianZeldovich3DParams, LinearPowerSpectrum, TransferModel,
        generate_gaussian_zeldovich_3d,
    };
    use cosmogenesis_storage::{load_and_validate_config, parse_and_validate_config};
    use std::path::PathBuf;

    let cfg_path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../configs/planck_lcdm_box.toml");
    let cfg = load_and_validate_config(&cfg_path).unwrap();
    let g1 = generate_initial_conditions(&cfg).unwrap();
    let g2 = generate_initial_conditions(&cfg).unwrap();
    assert_eq!(g1.snapshot.payload_sha256, g2.snapshot.payload_sha256);
    assert_eq!(g1.rng.word_pos(), g2.rng.word_pos());
    assert_eq!(
        g1.snapshot.payload.metadata.initial_condition_class,
        InitialConditionClass::PhysicallyMotivated
    );
    assert_eq!(
        g1.snapshot
            .payload
            .metadata
            .model_kinds
            .get("initial_conditions"),
        Some(&ModelKind::EmpiricalFit)
    );
    let d1 = g1.diagnostics;
    println!(
        "STAGE B planck_lcdm_box (16^3, 100 Mpc, z=50): max_disp={:.4} dq rms_disp={:.4} dq D={:.6e} f={:.6} r_s={:.3} Mpc cfg_sha={} init_sha={}",
        d1.max_displacement_grid.unwrap(),
        d1.rms_displacement_grid.unwrap(),
        d1.growth_factor_init.unwrap(),
        d1.growth_rate_init.unwrap(),
        d1.sound_horizon_mpc.unwrap(),
        cfg.config_sha256,
        g1.snapshot.payload_sha256,
    );
    // At z = 50 in 100 Mpc (dq = 6.25 Mpc), displacements must stay well below shell crossing (< 0.5 dq).
    assert!(d1.max_displacement_grid.unwrap() < 0.5);
    assert!(d1.rms_displacement_grid.unwrap() < 0.2);

    // Exact growing-mode velocity-displacement coupling p_can = a^2 H(a) f(a) Psi & zero net momentum.
    let a = cfg.a_init;
    let gr = linear_growth(&cfg.cosmology, a).unwrap();
    let h_s = hubble_rate(&cfg.cosmology, a).unwrap().as_inv_seconds();
    let pref = a.get() * a.get() * h_s * gr.growth_rate;
    let pset = &g1.snapshot.payload.particles;
    let box_m = cfg.domain.unwrap().box_size_m.unwrap();
    let dq = box_m / 16.0;
    let mut sum_v = [0.0; 3];
    let mut max_abs_v_err = 0.0_f64;
    for i in 0..pset.len() {
        let ix = i / 256;
        let iy = (i / 16) % 16;
        let iz = i % 16;
        let q = [
            (ix as f64 + 0.5) * dq,
            (iy as f64 + 0.5) * dq,
            (iz as f64 + 0.5) * dq,
        ];
        let pos = pset.positions_m[i].to_array();
        let vel = pset.velocities_m_s[i].to_array();
        for k in 0..3 {
            sum_v[k] += vel[k];
            let mut dx = pos[k] - q[k];
            if dx >= 0.5 * box_m {
                dx -= box_m;
            } else if dx < -0.5 * box_m {
                dx += box_m;
            }
            max_abs_v_err = max_abs_v_err.max((vel[k] - pref * dx).abs());
        }
    }
    let v_scale_box = pref * box_m;
    assert!(
        max_abs_v_err / v_scale_box < 1.0e-14,
        "max_abs_v_err/v_scale_box={}",
        max_abs_v_err / v_scale_box
    );
    let v_rms = (pset
        .velocities_m_s
        .iter()
        .map(|v| {
            let a = v.to_array();
            a[0] * a[0] + a[1] * a[1] + a[2] * a[2]
        })
        .sum::<f64>()
        / (pset.len() as f64))
        .sqrt();
    let mean_v_norm =
        (sum_v[0].powi(2) + sum_v[1].powi(2) + sum_v[2].powi(2)).sqrt() / (pset.len() as f64);
    assert!(
        mean_v_norm / v_rms < 1.0e-14,
        "mean_v_norm/v_rms={}",
        mean_v_norm / v_rms
    );

    // Ensemble displacement variance across 16 independent seeds on 16^3 matches exact discrete sum (1/V) Σ P(k)/k^2.
    let box_mpc = 200.0;
    let vol_mpc = box_mpc * box_mpc * box_mpc;
    let tf = EisensteinHu98::from_cosmology(&cfg.cosmology).unwrap();
    let spec = LinearPowerSpectrum::new(
        tf,
        TransferModel::EisensteinHu98Bao,
        cfg.cosmology.h0().as_km_s_mpc() / 100.0,
        0.9649,
        0.811,
    )
    .unwrap();
    let n = 16usize;
    let half = n / 2;
    let kf = std::f64::consts::TAU / box_mpc;
    let mut expected_var_mpc2 = 0.0_f64;
    for qx in 0..n {
        let hx = if qx <= half {
            qx as f64
        } else {
            qx as f64 - n as f64
        };
        for qy in 0..n {
            let hy = if qy <= half {
                qy as f64
            } else {
                qy as f64 - n as f64
            };
            for qz in 0..n {
                if qx == 0 && qy == 0 && qz == 0 {
                    continue;
                }
                let hz = if qz <= half {
                    qz as f64
                } else {
                    qz as f64 - n as f64
                };
                let k2 = kf * kf * (hx * hx + hy * hy + hz * hz);
                let pk = spec.pk_at_growth(k2.sqrt(), gr.d_norm) / vol_mpc;
                // Account for zeroed Nyquist component on each axis.
                let mut fac = 0.0;
                if qx != half {
                    fac += (kf * hx).powi(2);
                }
                if qy != half {
                    fac += (kf * hy).powi(2);
                }
                if qz != half {
                    fac += (kf * hz).powi(2);
                }
                expected_var_mpc2 += pk * fac / (k2 * k2);
            }
        }
    }
    let dq_200 = box_mpc / (n as f64);
    let mut emp_var_sum = 0.0_f64;
    let n_real = 16usize;
    let gp = GaussianZeldovich3DParams {
        n_side: n as u32,
        box_size_m: box_mpc * MEGAPARSEC_M,
        n_s: 0.9649,
        sigma_8: 0.811,
        transfer_model: TransferModel::EisensteinHu98Bao,
        matter_kind: MatterKind::CombinedMatter,
        velocity_convention: VelocityConventionV1::CanonicalComoving,
        phase_matching: cosmogenesis_initial_conditions::zeldovich3d::PhaseMatching::Sequential,
    };
    for s in 0..n_real {
        let mut rng = DeterministicRng::from_seed_u64(9000 + s as u64, 0);
        let (_, diag) = generate_gaussian_zeldovich_3d(&cfg.cosmology, a, &gp, &mut rng).unwrap();
        let rms_mpc = diag.rms_displacement_grid.unwrap() * dq_200;
        emp_var_sum += rms_mpc * rms_mpc;
    }
    let emp_var = emp_var_sum / (n_real as f64);
    let rel_var = (emp_var - expected_var_mpc2).abs() / expected_var_mpc2;
    println!(
        "STAGE B 16-seed variance: emp={emp_var:.6e} Mpc^2 exp={expected_var_mpc2:.6e} Mpc^2 rel={rel_var:.3e}"
    );
    assert!(rel_var < 0.20, "rel_var={rel_var}");

    // Guards: wrong initial_condition_class and missing omega_b rejected.
    let bad_class = r#"
schema_version = 1
[universe]
name = "bad"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 67.4
omega_m = 0.315
omega_b = 0.0493
omega_k = 0.0
t_cmb_0_k = 2.72548
n_eff = 3.046
omega_lambda = 0.6849079066487018
[timeline]
initial_redshift = 50.0
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 100.0
[initial_conditions]
kind = "gaussian_zeldovich_3d"
n_side = 8
seed = 1
n_s = 0.9649
sigma_8 = 0.811
"#;
    assert!(parse_and_validate_config(bad_class, "bad_class").is_err());

    let no_ob = bad_class
        .replace("demonstration", "physically_motivated")
        .replace("omega_b = 0.0493\n", "");
    let cfg_no_ob = parse_and_validate_config(&no_ob, "no_ob").unwrap();
    assert!(matches!(
        generate_initial_conditions(&cfg_no_ob),
        Err(InitialConditionError::InvalidParameters(_))
    ));
}

#[test]
fn stage_b_no_wiggle_peculiar_seed_sensitivity_and_extra_guards() {
    use cosmogenesis_core::HubbleRate;
    use cosmogenesis_cosmology::CosmologyParams;
    use cosmogenesis_initial_conditions::{
        EisensteinHu98, GaussianZeldovich3DParams, TransferModel, generate_gaussian_zeldovich_3d,
    };
    use cosmogenesis_storage::parse_and_validate_config;

    let planck_toml = r#"
schema_version = 1
[universe]
name = "sb_checks"
initial_condition_class = "physically_motivated"
[cosmology]
h0_km_s_mpc = 67.4
omega_m = 0.315
omega_b = 0.0493
omega_k = 0.0
t_cmb_0_k = 2.72548
n_eff = 3.046
omega_lambda = 0.6849079066487018
[timeline]
initial_redshift = 31.0
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 100.0
[initial_conditions]
kind = "gaussian_zeldovich_3d"
n_side = 8
seed = 42
stream = 0
n_s = 0.9649
sigma_8 = 0.811
"#;
    let cfg = parse_and_validate_config(planck_toml, "sb_checks").unwrap();
    // z = 31 => a = 1/32 = 0.03125 (exact power of two for exact p_can = a * v_pec comparison).
    let a = ScaleFactor::new(0.03125).unwrap();
    let base = GaussianZeldovich3DParams {
        n_side: 8,
        box_size_m: 100.0 * MEGAPARSEC_M,
        n_s: 0.9649,
        sigma_8: 0.811,
        transfer_model: TransferModel::EisensteinHu98Bao,
        matter_kind: MatterKind::CombinedMatter,
        velocity_convention: VelocityConventionV1::CanonicalComoving,
        phase_matching: cosmogenesis_initial_conditions::zeldovich3d::PhaseMatching::Sequential,
    };

    // 1. CanonicalComoving vs Peculiar at identical seed/stream: identical positions & exact p_can = a * v_pec.
    let (p_can, _) = generate_gaussian_zeldovich_3d(
        &cfg.cosmology,
        a,
        &base,
        &mut DeterministicRng::from_seed_u64(42, 0),
    )
    .unwrap();
    let mut pec_params = base;
    pec_params.velocity_convention = VelocityConventionV1::Peculiar;
    let (p_pec, _) = generate_gaussian_zeldovich_3d(
        &cfg.cosmology,
        a,
        &pec_params,
        &mut DeterministicRng::from_seed_u64(42, 0),
    )
    .unwrap();
    assert_eq!(p_can.positions_m, p_pec.positions_m);
    for (vc, vp) in p_can.velocities_m_s.iter().zip(p_pec.velocities_m_s.iter()) {
        for k in 0..3 {
            let diff = (vc.to_array()[k] - a.get() * vp.to_array()[k]).abs();
            assert!(diff <= 1.0e-15 * vc.to_array()[k].abs() + 1.0e-12);
        }
    }

    // 2. EisensteinHu98NoWiggle differs from BAO and remains finite/small.
    let mut nw_params = base;
    nw_params.transfer_model = TransferModel::EisensteinHu98NoWiggle;
    let (p_nw, d_nw) = generate_gaussian_zeldovich_3d(
        &cfg.cosmology,
        a,
        &nw_params,
        &mut DeterministicRng::from_seed_u64(42, 0),
    )
    .unwrap();
    assert_ne!(p_nw.positions_m, p_can.positions_m);
    assert!(d_nw.max_displacement_grid.unwrap() < 0.5);
    assert!(d_nw.rms_displacement_grid.unwrap() > 0.0);

    // 3. TOML `no_wiggle = true` parses and matches.
    let nw_toml = format!("{planck_toml}no_wiggle = true\n");
    let cfg_nw = parse_and_validate_config(&nw_toml, "nw").unwrap();
    let g_nw = generate_initial_conditions(&cfg_nw).unwrap();
    assert_eq!(
        g_nw.snapshot.payload.particles.positions_m,
        p_nw.positions_m
    );

    // 4. Different seed and different stream yield distinct realizations.
    let (p_seed2, _) = generate_gaussian_zeldovich_3d(
        &cfg.cosmology,
        a,
        &base,
        &mut DeterministicRng::from_seed_u64(43, 0),
    )
    .unwrap();
    let (p_stream1, _) = generate_gaussian_zeldovich_3d(
        &cfg.cosmology,
        a,
        &base,
        &mut DeterministicRng::from_seed_u64(42, 1),
    )
    .unwrap();
    assert_ne!(p_seed2.positions_m, p_can.positions_m);
    assert_ne!(p_stream1.positions_m, p_can.positions_m);
    assert_ne!(p_seed2.positions_m, p_stream1.positions_m);

    // 5. Guards: missing t_cmb_0_k (explicit omega_r only), f_b >= 1 (omega_b == omega_m), omega_m == 0.
    let no_tcmb_toml = r#"
schema_version = 1
[universe]
name = "no_tcmb"
initial_condition_class = "physically_motivated"
[cosmology]
h0_km_s_mpc = 67.4
omega_m = 0.315
omega_b = 0.0493
omega_r = 9.2e-5
omega_k = 0.0
omega_lambda = 0.684908
[timeline]
initial_redshift = 50.0
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 100.0
[initial_conditions]
kind = "gaussian_zeldovich_3d"
n_side = 8
seed = 1
stream = 0
n_s = 0.9649
sigma_8 = 0.811
"#;
    let cfg_no_tcmb = parse_and_validate_config(no_tcmb_toml, "no_tcmb").unwrap();
    assert!(matches!(
        EisensteinHu98::from_cosmology(&cfg_no_tcmb.cosmology),
        Err(InitialConditionError::InvalidParameters(_))
    ));
    let h = HubbleRate::from_km_s_mpc(67.4).unwrap();
    assert!(matches!(
        EisensteinHu98::new(0.14, 1.0, 2.72548),
        Err(InitialConditionError::InvalidParameters(_))
    ));
    assert!(matches!(
        EisensteinHu98::new(0.14, 1.05, 2.72548),
        Err(InitialConditionError::InvalidParameters(_))
    ));
    let ds = CosmologyParams::de_sitter(h).unwrap();
    assert!(matches!(
        EisensteinHu98::from_cosmology(&ds),
        Err(InitialConditionError::InvalidParameters(_))
    ));
}
