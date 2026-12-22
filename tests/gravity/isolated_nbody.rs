//! Validation benchmarks `G1`–`G5`, `G8`, and SI checkpoint-resume integration
//! tests for `cosmogenesis-gravity` (Phase 3 — Slice 3A, isolated Newtonian).

use core::f64::consts::{PI, SQRT_2, TAU};

use cosmogenesis_core::{
    CosmicTime, MatterKind, ParticleId, StepCount, TimeStep,
    constants::{
        ASTRONOMICAL_UNIT_M, GRAVITATIONAL_CONSTANT_SI, NOMINAL_SOLAR_GM_SI, NOMINAL_SOLAR_MASS_KG,
    },
};
use cosmogenesis_gravity::{
    CodeUnits, GravState, GravityError, IsolatedDirectSolver, PlummerSoftening,
    compute_isolated_diagnostics, step_kdk_isolated, step_kdk_isolated_si, vec3_norm,
};
use cosmogenesis_initial_conditions::generate_initial_conditions;
use cosmogenesis_storage::{
    ParticleSetV1, SnapshotEnvelopeV1, SnapshotPayloadV1, WritePolicy, load_snapshot,
    parse_and_validate_config, save_snapshot,
};

fn unit_g_units() -> CodeUnits {
    CodeUnits::with_unit_g(1.0, 1.0).unwrap()
}

fn equal_mass_kepler_state(e: f64) -> GravState {
    // G = 1, m1 = m2 = 0.5 (M = 1), a = 1, T = 2*pi, start at periapsis.
    let r_p = 1.0 - e;
    let v_p = ((1.0 + e) / (1.0 - e)).sqrt();
    GravState::from_code_units(
        unit_g_units(),
        0.0,
        StepCount::new(0),
        vec![ParticleId::new(0), ParticleId::new(1)],
        vec![MatterKind::Baryonic, MatterKind::Baryonic],
        vec![0.5, 0.5],
        &[[-0.5 * r_p, 0.0, 0.0], [0.5 * r_p, 0.0, 0.0]],
        &[[0.0, -0.5 * v_p, 0.0], [0.0, 0.5 * v_p, 0.0]],
    )
    .unwrap()
}

#[test]
fn g1_two_body_force_and_plummer_softening() {
    let m1 = 1.7_f64;
    let m2 = 0.43_f64;
    let r1 = [0.2, -0.5, 1.1];
    let r2 = [-0.9, 0.8, -0.3];
    let dr = [r2[0] - r1[0], r2[1] - r1[1], r2[2] - r1[2]];
    let r2_mag = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];

    for eps in [0.0_f64, 0.25_f64, 1.5_f64] {
        let units = unit_g_units();
        let solver = IsolatedDirectSolver::new(PlummerSoftening::new(eps).unwrap());
        let mut state = GravState::from_code_units(
            units,
            0.0,
            StepCount::new(0),
            vec![ParticleId::new(0), ParticleId::new(1)],
            vec![MatterKind::Baryonic, MatterKind::DarkMatter],
            vec![m1, m2],
            &[r1, r2],
            &[[0.0; 3]; 2],
        )
        .unwrap();
        let rep = solver.evaluate(&mut state).unwrap();
        assert_eq!(rep.pair_count, 1);

        let d = (r2_mag + eps * eps).sqrt();
        let d3 = d * d * d;
        let a1 = state.acceleration(0).unwrap();
        let a2 = state.acceleration(1).unwrap();
        let a1_exp = [m2 * dr[0] / d3, m2 * dr[1] / d3, m2 * dr[2] / d3];
        let a2_exp = [-m1 * dr[0] / d3, -m1 * dr[1] / d3, -m1 * dr[2] / d3];

        let err1 = vec3_norm([a1[0] - a1_exp[0], a1[1] - a1_exp[1], a1[2] - a1_exp[2]])
            / vec3_norm(a1_exp);
        let err2 = vec3_norm([a2[0] - a2_exp[0], a2[1] - a2_exp[1], a2[2] - a2_exp[2]])
            / vec3_norm(a2_exp);
        assert!(err1 <= 1.0e-14, "eps={eps} err1={err1:.3e}");
        assert!(err2 <= 1.0e-14, "eps={eps} err2={err2:.3e}");

        // Specific potentials and total potential energy U = 0.5 * sum(m_i phi_i).
        let phi1_exp = -m2 / d;
        let phi2_exp = -m1 / d;
        assert!(((state.potential(0).unwrap() - phi1_exp) / phi1_exp).abs() <= 1.0e-15);
        assert!(((state.potential(1).unwrap() - phi2_exp) / phi2_exp).abs() <= 1.0e-15);

        let diag = compute_isolated_diagnostics(&state).unwrap();
        let u_exp = -m1 * m2 / d;
        assert!(((diag.potential_energy - u_exp) / u_exp).abs() <= 1.0e-15);

        // Newton's third law in SI force check for Sun-Earth scale.
        if eps == 0.25 {
            let su = CodeUnits::si();
            let si_solver = IsolatedDirectSolver::new(
                PlummerSoftening::from_meters(0.25 * ASTRONOMICAL_UNIT_M, &su).unwrap(),
            );
            let mut sun_earth = GravState::from_code_units(
                su,
                0.0,
                StepCount::new(0),
                vec![ParticleId::new(0), ParticleId::new(1)],
                vec![MatterKind::Baryonic, MatterKind::TestParticle],
                vec![NOMINAL_SOLAR_MASS_KG, 0.0],
                &[[0.0; 3], [ASTRONOMICAL_UNIT_M, 0.0, 0.0]],
                &[[0.0; 3]; 2],
            )
            .unwrap();
            si_solver.evaluate(&mut sun_earth).unwrap();
            let d_si = (1.0_f64 + 0.25 * 0.25).sqrt() * ASTRONOMICAL_UNIT_M;
            let a_exp_si = -GRAVITATIONAL_CONSTANT_SI * NOMINAL_SOLAR_MASS_KG * ASTRONOMICAL_UNIT_M
                / d_si.powi(3);
            let a_got_si = sun_earth.acceleration(1).unwrap()[0];
            assert!(((a_got_si - a_exp_si) / a_exp_si).abs() <= 1.0e-14);
            // Test particle exerts zero acceleration on the Sun.
            assert_eq!(sun_earth.acceleration(0).unwrap(), [0.0, 0.0, 0.0]);
        }
    }
}

#[test]
fn g2_newtons_third_law_and_momentum_conservation() {
    let solver = IsolatedDirectSolver::new(PlummerSoftening::positive(0.15).unwrap());
    let mut state = GravState::from_code_units(
        unit_g_units(),
        0.0,
        StepCount::new(0),
        (0..5).map(ParticleId::new).collect(),
        vec![
            MatterKind::Baryonic,
            MatterKind::DarkMatter,
            MatterKind::CombinedMatter,
            MatterKind::Baryonic,
            MatterKind::TestParticle,
        ],
        vec![1.2, 0.4, 2.7, 0.05, 0.0],
        &[
            [0.3, -0.4, 0.2],
            [-1.1, 0.7, -0.5],
            [0.8, 0.9, -0.6],
            [-0.2, -1.3, 1.0],
            [0.5, 0.1, 0.4],
        ],
        &[
            [0.1, 0.3, -0.2],
            [-0.4, 0.2, 0.1],
            [0.2, -0.1, 0.05],
            [0.3, 0.15, -0.25],
            [-0.9, 0.8, 0.2],
        ],
    )
    .unwrap();

    solver.evaluate(&mut state).unwrap();

    // Instantaneous net force F_tot = sum m_i a_i == 0.
    let mut f_tot = [0.0_f64; 3];
    for i in 0..state.len() {
        let m = state.masses()[i];
        let a = state.acceleration(i).unwrap();
        for (acc, &comp) in f_tot.iter_mut().zip(&a) {
            *acc += m * comp;
        }
    }
    assert!(
        vec3_norm(f_tot) <= 1.0e-14,
        "|F_tot|={:.3e}",
        vec3_norm(f_tot)
    );

    let d0 = compute_isolated_diagnostics(&state).unwrap();
    let mut max_dp = 0.0_f64;
    let mut max_dl = 0.0_f64;
    let dt = 0.01;
    for step_idx in 0..500 {
        let rep = step_kdk_isolated(&mut state, dt, &solver).unwrap();
        // FSAL reuse: accelerations were already valid after evaluate().
        assert_eq!(rep.force_evaluations, 1, "step {step_idx}");
        let d = compute_isolated_diagnostics(&state).unwrap();
        let dp = vec3_norm([
            d.linear_momentum[0] - d0.linear_momentum[0],
            d.linear_momentum[1] - d0.linear_momentum[1],
            d.linear_momentum[2] - d0.linear_momentum[2],
        ]);
        let dl = vec3_norm([
            d.angular_momentum[0] - d0.angular_momentum[0],
            d.angular_momentum[1] - d0.angular_momentum[1],
            d.angular_momentum[2] - d0.angular_momentum[2],
        ]);
        max_dp = max_dp.max(dp);
        max_dl = max_dl.max(dl);
    }
    assert!(max_dp <= 1.0e-13, "max_dp={max_dp:.3e}");
    assert!(max_dl <= 1.0e-13, "max_dl={max_dl:.3e}");
    eprintln!(
        "G2: |F_tot|={:.3e}, max|dP|={max_dp:.3e}, max|dL|={max_dl:.3e}",
        vec3_norm(f_tot)
    );

    // Coincident particles at eps = 0 return ZeroSeparation cleanly.
    let unsoft = IsolatedDirectSolver::new(PlummerSoftening::unsoftened());
    let mut dup = GravState::from_code_units(
        unit_g_units(),
        0.0,
        StepCount::new(0),
        vec![ParticleId::new(10), ParticleId::new(20)],
        vec![MatterKind::Baryonic, MatterKind::Baryonic],
        vec![1.0, 1.0],
        &[[0.5, 0.5, 0.5], [0.5, 0.5, 0.5]],
        &[[0.0; 3]; 2],
    )
    .unwrap();
    assert_eq!(
        unsoft.evaluate(&mut dup),
        Err(GravityError::ZeroSeparation {
            first: ParticleId::new(10),
            second: ParticleId::new(20),
        })
    );
}

#[test]
fn g3_circular_kepler_orbit_20_orbits() {
    let solver = IsolatedDirectSolver::new(PlummerSoftening::unsoftened());
    let mut state = equal_mass_kepler_state(0.0);
    let steps_per_orbit = 1_000usize;
    let orbits = 20usize;
    let dt = TAU / (steps_per_orbit as f64);

    // Priming happens automatically on the very first step.
    let r0 = step_kdk_isolated(&mut state, dt, &solver).unwrap();
    assert_eq!(r0.force_evaluations, 2);

    let e0 = -0.125_f64;
    let l0 = 0.25_f64;
    let mut max_rel_e = 0.0_f64;
    let mut max_rel_e_first = 0.0_f64;
    let mut max_rel_e_last = 0.0_f64;
    let mut max_rel_r = 0.0_f64;
    let mut max_rel_l = 0.0_f64;

    let total_steps = steps_per_orbit * orbits;
    for s in 1..total_steps {
        let rep = step_kdk_isolated(&mut state, dt, &solver).unwrap();
        assert_eq!(rep.force_evaluations, 1);
        let d = compute_isolated_diagnostics(&state).unwrap();
        let rel_e = ((d.total_energy - e0) / e0).abs();
        let rel_l = ((d.angular_momentum_norm() - l0) / l0).abs();
        let p0 = state.position(0);
        let p1 = state.position(1);
        let sep = vec3_norm([p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]]);
        let rel_r = (sep - 1.0).abs();

        max_rel_e = max_rel_e.max(rel_e);
        max_rel_l = max_rel_l.max(rel_l);
        max_rel_r = max_rel_r.max(rel_r);
        if s < steps_per_orbit {
            max_rel_e_first = max_rel_e_first.max(rel_e);
        }
        if s >= total_steps - steps_per_orbit {
            max_rel_e_last = max_rel_e_last.max(rel_e);
        }
    }

    eprintln!(
        "G3 (20 orbits, dt=T/1000): max|dE/E|={max_rel_e:.3e} (orbit1={max_rel_e_first:.3e}, orbit20={max_rel_e_last:.3e}), max|dr/r|={max_rel_r:.3e}, max|dL/L|={max_rel_l:.3e}"
    );
    assert!(max_rel_e <= 1.0e-6);
    assert!(max_rel_l <= 1.0e-12);
    // Analytic KDK shadow-orbit radial oscillation for circular Kepler (omega = 1)
    // started at (r=1, v=1) is (omega * dt)^2 / 2 ≈ 1.974e-5 at dt = T/1000.
    let expected_kdk_dr = 0.5 * dt * dt;
    assert!(
        ((max_rel_r - expected_kdk_dr) / expected_kdk_dr).abs() < 1.0e-3,
        "max_rel_r={max_rel_r:.6e} vs expected KDK 0.5*dt^2={expected_kdk_dr:.6e}"
    );
    // No secular energy drift across 20 orbits (bounded symplectic shadow Hamiltonian).
    assert!(max_rel_e_last <= 2.0 * max_rel_e_first + 1.0e-12);
}

#[test]
fn g4_eccentric_kepler_orbit_e05_10_orbits() {
    let solver = IsolatedDirectSolver::new(PlummerSoftening::unsoftened());
    let mut state = equal_mass_kepler_state(0.5);
    solver.evaluate(&mut state).unwrap();
    let d0 = compute_isolated_diagnostics(&state).unwrap();
    let e0 = d0.total_energy;
    let l0 = d0.angular_momentum_norm();
    assert!(((e0 - (-0.125)) / 0.125).abs() <= 1.0e-15);

    let steps_per_orbit = 2_000usize;
    let orbits = 10usize;
    let dt = TAU / (steps_per_orbit as f64);
    let total_steps = steps_per_orbit * orbits;

    let mut max_rel_e = 0.0_f64;
    let mut max_rel_e_first = 0.0_f64;
    let mut max_rel_e_last = 0.0_f64;
    let mut max_rel_l = 0.0_f64;

    for s in 0..total_steps {
        step_kdk_isolated(&mut state, dt, &solver).unwrap();
        let d = compute_isolated_diagnostics(&state).unwrap();
        let rel_e = ((d.total_energy - e0) / e0).abs();
        let rel_l = ((d.angular_momentum_norm() - l0) / l0).abs();
        max_rel_e = max_rel_e.max(rel_e);
        max_rel_l = max_rel_l.max(rel_l);
        if s < steps_per_orbit {
            max_rel_e_first = max_rel_e_first.max(rel_e);
        }
        if s >= total_steps - steps_per_orbit {
            max_rel_e_last = max_rel_e_last.max(rel_e);
        }
    }

    eprintln!(
        "G4 (e=0.5, 10 orbits, dt=T/2000): max|dE/E|={max_rel_e:.3e} (orbit1={max_rel_e_first:.3e}, orbit10={max_rel_e_last:.3e}), max|dL/L|={max_rel_l:.3e}"
    );
    assert!(max_rel_l <= 1.0e-12);
    assert!(max_rel_e <= 1.0e-4);
    assert!(max_rel_e_last <= 1.1 * max_rel_e_first + 1.0e-12);
}

#[test]
fn g5_leapfrog_second_order_convergence() {
    let solver = IsolatedDirectSolver::new(PlummerSoftening::unsoftened());
    let step_counts = [200usize, 400, 800, 1_600, 3_200];
    let mut pos_errors = Vec::with_capacity(step_counts.len());

    for &n_steps in &step_counts {
        let mut state = equal_mass_kepler_state(0.5);
        let init_p1 = state.position(1);
        let dt = TAU / (n_steps as f64);
        for _ in 0..n_steps {
            step_kdk_isolated(&mut state, dt, &solver).unwrap();
        }
        let fin_p1 = state.position(1);
        let err = vec3_norm([
            fin_p1[0] - init_p1[0],
            fin_p1[1] - init_p1[1],
            fin_p1[2] - init_p1[2],
        ]);
        pos_errors.push(err);
    }

    let mut slopes = Vec::new();
    for i in 0..(pos_errors.len() - 1) {
        let slope = (pos_errors[i] / pos_errors[i + 1]).log2();
        slopes.push(slope);
        assert!(
            (1.9..=2.1).contains(&slope),
            "expected O(dt^2) slope 2.0+-0.1 between N={} and N={}, got {slope:.4} (errs: {:.3e} -> {:.3e})",
            step_counts[i],
            step_counts[i + 1],
            pos_errors[i],
            pos_errors[i + 1]
        );
    }
    let err_strs: Vec<String> = pos_errors.iter().map(|e| format!("{e:.4e}")).collect();
    eprintln!("G5 errors=[{}] slopes={slopes:.4?}", err_strs.join(", "));
}

#[test]
fn g8_radial_free_fall_arrival_time() {
    // G = 1, m1 = m2 = 0.5 (M = 1), r0 = 1.0 => t_ff = pi / (2 * sqrt(2)).
    let t_ff_exact = PI / (2.0 * SQRT_2);
    let cases = [
        (0.1_f64, 5.0e-4_f64),
        (0.03_f64, 2.0e-4_f64),
        (0.01_f64, 1.0e-4_f64),
        (0.003_f64, 2.5e-5_f64),
    ];

    let mut prev_rel = f64::INFINITY;
    for &(eps, dt) in &cases {
        let solver = IsolatedDirectSolver::new(PlummerSoftening::positive(eps).unwrap());
        let mut state = GravState::from_code_units(
            unit_g_units(),
            0.0,
            StepCount::new(0),
            vec![ParticleId::new(0), ParticleId::new(1)],
            vec![MatterKind::Baryonic, MatterKind::Baryonic],
            vec![0.5, 0.5],
            &[[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]],
            &[[0.0; 3]; 2],
        )
        .unwrap();

        let mut prev_x = 0.5_f64;
        let mut prev_t = 0.0_f64;
        let mut t_cross = None;
        let mut saw_breach = false;
        while state.time_code() < 1.5 * t_ff_exact {
            let rep = step_kdk_isolated(&mut state, dt, &solver).unwrap();
            saw_breach |= rep.softening_breached;
            let cur_x = state.position(1)[0];
            let cur_t = state.time_code();
            if cur_x <= 0.0 {
                let frac = prev_x / (prev_x - cur_x);
                t_cross = Some(prev_t + frac * (cur_t - prev_t));
                break;
            }
            prev_x = cur_x;
            prev_t = cur_t;
        }
        let tc = t_cross.expect("free-fall particles must cross x = 0");
        assert!(
            saw_breach,
            "eps={eps} must flag softening_breached near crossing"
        );
        let rel_err = (tc - t_ff_exact) / t_ff_exact;
        eprintln!(
            "G8 eps={eps:<5} dt={dt:<7.1e}: t_cross={tc:.8} vs t_ff={t_ff_exact:.8} (rel={rel_err:+.3e})"
        );
        assert!(
            rel_err.abs() < prev_rel,
            "expected monotonic convergence as eps shrinks"
        );
        prev_rel = rel_err.abs();
    }
    assert!(
        prev_rel < 1.0e-2,
        "smallest eps should match t_ff within 1%, got {prev_rel:.3e}"
    );
}

#[test]
fn ic_to_gravity_and_bit_exact_snapshot_resume_round_trip() {
    let v_earth_km_s = (NOMINAL_SOLAR_GM_SI / ASTRONOMICAL_UNIT_M).sqrt() / 1_000.0;
    let toml_cfg = format!(
        r#"
schema_version = 1
[universe]
name = "kepler_handoff"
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
velocity = [0.0, {v_earth_km_s:.15}, 0.0]
kind = "test_particle"
"#
    );

    let cfg = parse_and_validate_config(&toml_cfg, "kepler_handoff").unwrap();
    let generated = generate_initial_conditions(&cfg).unwrap();
    let init_p = &generated.snapshot.payload.particles;
    let units =
        CodeUnits::from_si_particles_exact_roundtrip(&init_p.masses_kg, &init_p.positions_m)
            .unwrap();
    assert!(units.is_exact_pow2_roundtrip());

    let solver = IsolatedDirectSolver::new(PlummerSoftening::unsoftened());
    let dt_si = TimeStep::from_seconds(3_600.0 * 6.0).unwrap(); // 6 hours

    // Uninterrupted 100-step run.
    let mut full = GravState::from_si(
        units,
        CosmicTime::ZERO,
        StepCount::new(0),
        &init_p.ids,
        &init_p.kinds,
        &init_p.masses_kg,
        &init_p.positions_m,
        &init_p.velocities_m_s,
    )
    .unwrap();
    for _ in 0..100 {
        step_kdk_isolated_si(&mut full, dt_si, &solver).unwrap();
    }

    // Split 50 -> save JSON snapshot -> reload JSON snapshot -> 50 run.
    let mut split = GravState::from_si(
        units,
        CosmicTime::ZERO,
        StepCount::new(0),
        &init_p.ids,
        &init_p.kinds,
        &init_p.masses_kg,
        &init_p.positions_m,
        &init_p.velocities_m_s,
    )
    .unwrap();
    for _ in 0..50 {
        step_kdk_isolated_si(&mut split, dt_si, &solver).unwrap();
    }
    let exported = split.to_si().unwrap();
    let mut mid_payload: SnapshotPayloadV1 = generated.snapshot.payload.clone();
    mid_payload.state.step = exported.step;
    mid_payload.state.cosmic_time = Some(exported.time_s);
    mid_payload.particles = ParticleSetV1::new(
        exported.ids,
        exported.masses_kg,
        exported.positions_m,
        exported.velocities_m_s,
        exported.kinds,
        None,
    )
    .unwrap();
    let mid_env = SnapshotEnvelopeV1::seal(mid_payload).unwrap();
    let snap_path = std::env::temp_dir().join(format!("cg-g3a-resume-{}.json", std::process::id()));
    save_snapshot(&snap_path, &mid_env, WritePolicy::Overwrite, false).unwrap();
    let loaded = load_snapshot(&snap_path).unwrap();
    let _ = std::fs::remove_file(&snap_path);

    let lp = &loaded.payload.particles;
    let mut resumed = GravState::from_si(
        units,
        loaded.payload.state.cosmic_time.unwrap(),
        loaded.payload.state.step,
        &lp.ids,
        &lp.kinds,
        &lp.masses_kg,
        &lp.positions_m,
        &lp.velocities_m_s,
    )
    .unwrap();
    assert!(!resumed.accelerations_valid());
    let first_resumed = step_kdk_isolated_si(&mut resumed, dt_si, &solver).unwrap();
    assert_eq!(first_resumed.force_evaluations, 2);
    for _ in 0..49 {
        step_kdk_isolated_si(&mut resumed, dt_si, &solver).unwrap();
    }

    assert_eq!(full.step(), resumed.step());
    assert_eq!(full.time_code().to_bits(), resumed.time_code().to_bits());
    for i in 0..full.len() {
        for k in 0..3 {
            assert_eq!(
                full.position(i)[k].to_bits(),
                resumed.position(i)[k].to_bits(),
                "pos mismatch particle {i} axis {k}"
            );
            assert_eq!(
                full.velocity(i)[k].to_bits(),
                resumed.velocity(i)[k].to_bits(),
                "vel mismatch particle {i} axis {k}"
            );
        }
    }

    // Verify SI diagnostics conversion succeeds without overflow.
    let diag_si = compute_isolated_diagnostics(&resumed)
        .unwrap()
        .to_si(&units)
        .unwrap();
    assert_eq!(diag_si.total_mass.as_kg(), NOMINAL_SOLAR_MASS_KG);
}
