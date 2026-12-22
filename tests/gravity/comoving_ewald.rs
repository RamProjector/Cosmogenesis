//! Validation benchmarks `G6`, `G7`, `G9`, `G10`, drift/kick factor analytic
//! checks, and 0-ULP comoving checkpoint-resume integration tests for
//! `cosmogenesis-gravity` (Phase 3 — Slice 3B).

use core::f64::consts::TAU;

use cosmogenesis_core::{
    HubbleRate, MatterKind, ParticleId, ScaleFactor, StepCount, constants::MEGAPARSEC_M,
};
use cosmogenesis_cosmology::{CosmologyParams, comoving_drift_factor, comoving_kick_factor};
use cosmogenesis_gravity::{
    CodeUnits, ComovingState, EwaldParams, EwaldPeriodicSolver, ForceEvalReport,
    GravityError, LayzerIrvineTracker, PeriodicGravitySolver, PlummerSoftening,
    compute_comoving_diagnostics, step_kdk_comoving, vec3_norm, wrap_periodic_code,
};
use std::sync::atomic::{AtomicUsize, Ordering};
use cosmogenesis_initial_conditions::{
    ZeldovichPancakeParams, generate_initial_conditions, generate_zeldovich_pancake_1d,
};
use cosmogenesis_storage::{
    Axis, ParticleSetV1, SnapshotEnvelopeV1, VelocityConventionV1, WritePolicy, load_snapshot,
    parse_and_validate_config, save_snapshot,
};

fn uniform_cubic_lattice_state(n_side: usize, box_l: f64) -> ComovingState {
    let n = n_side * n_side * n_side;
    let dq = box_l / (n_side as f64);
    let mut ids = Vec::with_capacity(n);
    let mut positions = Vec::with_capacity(n);
    let mut id = 0u64;
    for ix in 0..n_side {
        for iy in 0..n_side {
            for iz in 0..n_side {
                ids.push(ParticleId::new(id));
                positions.push([
                    (ix as f64 + 0.5) * dq,
                    (iy as f64 + 0.5) * dq,
                    (iz as f64 + 0.5) * dq,
                ]);
                id += 1;
            }
        }
    }
    ComovingState::from_code_units(
        CodeUnits::with_unit_g(1.0, 1.0).unwrap(),
        box_l,
        ScaleFactor::PRESENT,
        StepCount::new(0),
        ids,
        vec![MatterKind::CombinedMatter; n],
        vec![1.0 / (n as f64); n],
        &positions,
        &vec![[0.0; 3]; n],
    )
    .unwrap()
}

struct LeavesAccelerationInvalidAfterPriming {
    calls: AtomicUsize,
    prime: EwaldPeriodicSolver,
}

impl PeriodicGravitySolver for LeavesAccelerationInvalidAfterPriming {
    fn evaluate(&self, state: &mut ComovingState) -> Result<ForceEvalReport, GravityError> {
        if self.calls.fetch_add(1, Ordering::SeqCst) == 0 {
            self.prime.evaluate(state)
        } else {
            // Simulate a buggy solver violating its documented success contract.
            Ok(ForceEvalReport {
                pair_count: 0,
                min_pair_distance: None,
                max_acceleration: None,
                min_separation_below_softening: false,
            })
        }
    }
}

#[test]
fn kdk_rejects_solver_success_without_fresh_acceleration_validity() {
    let h0 = HubbleRate::from_km_s_mpc(70.0).unwrap();
    let eds = CosmologyParams::einstein_de_sitter(h0).unwrap();
    let mut state = uniform_cubic_lattice_state(2, 1.0);
    let solver = LeavesAccelerationInvalidAfterPriming {
        calls: AtomicUsize::new(0),
        prime: EwaldPeriodicSolver::new(
            PlummerSoftening::unsoftened(),
            EwaldParams::high_precision(),
        ),
    };

    let result = step_kdk_comoving(
        &mut state,
        ScaleFactor::new(1.01).unwrap(),
        &eds,
        &solver,
    );
    assert!(matches!(result, Err(GravityError::AccelerationsNotEvaluated)));
    assert_eq!(solver.calls.load(Ordering::SeqCst), 2);
    assert!(!state.accelerations_valid());
}

#[test]
fn eds_drift_and_kick_factors_match_analytic_formulas() {
    let h0 = HubbleRate::from_km_s_mpc(70.0).unwrap();
    let eds = CosmologyParams::einstein_de_sitter(h0).unwrap();
    let a1 = ScaleFactor::new(0.02).unwrap();
    let a2 = ScaleFactor::new(0.5).unwrap();

    let d_got = comoving_drift_factor(&eds, a1, a2).unwrap().as_seconds();
    let k_got = comoving_kick_factor(&eds, a1, a2).unwrap().as_seconds();
    let inv_h0 = h0.as_inv_seconds().recip();
    let d_exp = 2.0 * inv_h0 * (a1.get().sqrt().recip() - a2.get().sqrt().recip());
    let k_exp = 2.0 * inv_h0 * (a2.get().sqrt() - a1.get().sqrt());

    assert!(((d_got - d_exp) / d_exp).abs() < 1.0e-12);
    assert!(((k_got - k_exp) / k_exp).abs() < 1.0e-12);

    // Reverse sign & zero interval.
    assert_eq!(
        comoving_drift_factor(&eds, a2, a1).unwrap().as_seconds(),
        -d_got
    );
    assert_eq!(
        comoving_kick_factor(&eds, a1, a1).unwrap().as_seconds(),
        0.0
    );
}

#[test]
fn g6_ewald_uniform_lattice_zero_force_symmetry() {
    for eps in [0.0_f64, 0.015_f64] {
        let solver = EwaldPeriodicSolver::new(
            PlummerSoftening::new(eps).unwrap(),
            EwaldParams::high_precision(),
        );
        for n_side in [2usize, 3, 4] {
            let mut state = uniform_cubic_lattice_state(n_side, 1.0);
            solver.evaluate(&mut state).unwrap();
            let mut max_a = 0.0_f64;
            for i in 0..state.len() {
                max_a = max_a.max(vec3_norm(state.comoving_acceleration(i).unwrap()));
            }
            eprintln!("G6 eps={eps} N={} max|g_i|={max_a:.3e}", n_side.pow(3));
            assert!(
                max_a <= 1.0e-12,
                "eps={eps} n_side={n_side} max_a={max_a:.3e}"
            );
        }
    }
}

#[test]
fn g7_ewald_shift_invariance_alpha_invariance_and_cutoff_convergence() {
    let box_l = 2.5_f64;
    let raw_positions = [
        [0.12, 0.45, 2.31],
        [1.83, 0.09, 1.12],
        [0.74, 2.11, 0.63],
        [2.41, 1.52, 1.94],
        [1.05, 1.37, 0.18],
        [0.33, 0.88, 1.44],
    ];
    let masses = vec![0.4, 1.1, 0.25, 0.85, 0.6, 0.0];
    let kinds = vec![
        MatterKind::DarkMatter,
        MatterKind::Baryonic,
        MatterKind::CombinedMatter,
        MatterKind::DarkMatter,
        MatterKind::Baryonic,
        MatterKind::TestParticle,
    ];
    let ids: Vec<ParticleId> = (0..6).map(ParticleId::new).collect();
    let units = CodeUnits::with_unit_g(1.0, 1.0).unwrap();

    let mut base = ComovingState::from_code_units(
        units,
        box_l,
        ScaleFactor::new(0.25).unwrap(),
        StepCount::new(0),
        ids.clone(),
        kinds.clone(),
        masses.clone(),
        &raw_positions,
        &[[0.0; 3]; 6],
    )
    .unwrap();

    let solver_ref = EwaldPeriodicSolver::new(
        PlummerSoftening::unsoftened(),
        EwaldParams::new(3.5, 2.1, 8.0).unwrap(),
    );
    solver_ref.evaluate(&mut base).unwrap();

    // 1. Torus translation invariance (wraps particles across box faces).
    let shift = [0.37 * box_l, -0.61 * box_l, 0.83 * box_l];
    let shifted_pos: Vec<[f64; 3]> = raw_positions
        .iter()
        .map(|p| {
            [
                wrap_periodic_code(p[0] + shift[0], box_l),
                wrap_periodic_code(p[1] + shift[1], box_l),
                wrap_periodic_code(p[2] + shift[2], box_l),
            ]
        })
        .collect();
    let mut shifted = ComovingState::from_code_units(
        units,
        box_l,
        ScaleFactor::new(0.25).unwrap(),
        StepCount::new(0),
        ids.clone(),
        kinds.clone(),
        masses.clone(),
        &shifted_pos,
        &[[0.0; 3]; 6],
    )
    .unwrap();
    solver_ref.evaluate(&mut shifted).unwrap();

    let mut max_shift_err = 0.0_f64;
    for i in 0..6 {
        let g0 = base.comoving_acceleration(i).unwrap();
        let g1 = shifted.comoving_acceleration(i).unwrap();
        let rel = vec3_norm([g1[0] - g0[0], g1[1] - g0[1], g1[2] - g0[2]]) / vec3_norm(g0);
        max_shift_err = max_shift_err.max(rel);
    }
    eprintln!("G7 torus-shift max rel err={max_shift_err:.3e}");
    assert!(max_shift_err <= 1.0e-13);

    // 2. Single-particle +-L periodicity on unit pair kernel.
    let d0 = [0.21, -0.34, 0.48];
    let (_, fp0) = solver_ref.evaluate_unit_pair(d0, 0.0).unwrap();
    for s_vec in [[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 2.0, -1.0]] {
        let (_, fp1) = solver_ref
            .evaluate_unit_pair([d0[0] + s_vec[0], d0[1] + s_vec[1], d0[2] + s_vec[2]], 0.0)
            .unwrap();
        let err = vec3_norm([fp1[0] - fp0[0], fp1[1] - fp0[1], fp1[2] - fp0[2]]) / vec3_norm(fp0);
        assert!(err <= 1.0e-14, "shift {s_vec:?} err={err:.3e}");
    }

    // 3. Full multi-particle U_com alpha-invariance & factored k-space Newton's 3rd law.
    let mut net_f = [0.0_f64; 3];
    for (i, &mi) in masses.iter().enumerate() {
        let g = base.comoving_acceleration(i).unwrap();
        for (acc, &c) in net_f.iter_mut().zip(&g) {
            *acc += mi * c;
        }
    }
    assert!(vec3_norm(net_f) <= 1.0e-14, "net_f={net_f:?}");

    let d_ref = compute_comoving_diagnostics(&base).unwrap();
    let solver_alt_alpha = EwaldPeriodicSolver::new(
        PlummerSoftening::unsoftened(),
        EwaldParams::new(2.2, 3.0, 5.5).unwrap(),
    );
    let mut alt = base.clone();
    solver_alt_alpha.evaluate(&mut alt).unwrap();
    let d_alt = compute_comoving_diagnostics(&alt).unwrap();
    let u_rel = (d_alt.comoving_potential_energy - d_ref.comoving_potential_energy).abs()
        / d_ref.comoving_potential_energy.abs();
    eprintln!("G7 U_com alpha-invariance rel err={u_rel:.3e}");
    assert!(u_rel <= 1.0e-13);

    // 4. Monotonic cutoff convergence at fixed alpha = 3.0.
    let cutoffs = [(1.0, 2.5), (1.2, 3.5), (1.4, 4.5), (1.6, 5.5), (1.9, 6.5)];
    let mut prev_err = f64::INFINITY;
    for &(rc, kc) in &cutoffs {
        let sol = EwaldPeriodicSolver::new(
            PlummerSoftening::unsoftened(),
            EwaldParams::new(3.0, rc, kc).unwrap(),
        );
        let mut cur = base.clone();
        sol.evaluate(&mut cur).unwrap();
        let mut max_rel = 0.0_f64;
        for i in 0..6 {
            let g0 = base.comoving_acceleration(i).unwrap();
            let g1 = cur.comoving_acceleration(i).unwrap();
            let rel = vec3_norm([g1[0] - g0[0], g1[1] - g0[1], g1[2] - g0[2]]) / vec3_norm(g0);
            max_rel = max_rel.max(rel);
        }
        eprintln!("G7 alpha=3.0 (rc={rc}, kc={kc}) max rel err={max_rel:.3e}");
        assert!(
            max_rel < prev_err,
            "expected monotonic convergence at ({rc}, {kc})"
        );
        prev_err = max_rel;
    }
    assert!(prev_err < 1.0e-13);
}

#[test]
fn g9_and_g10_zeldovich_pancake_and_layzer_irvine() {
    let h0 = HubbleRate::from_km_s_mpc(70.0).unwrap();
    let eds = CosmologyParams::einstein_de_sitter(h0).unwrap();
    let a_init = ScaleFactor::new(1.0 / 51.0).unwrap();
    let a_cross = ScaleFactor::new(0.5).unwrap(); // z_cross = 1
    let a_eval = ScaleFactor::new(0.4).unwrap(); // z = 1.5 (80% of shell crossing!)
    let box_m = 10.0 * MEGAPARSEC_M;
    let n_side = 8u32;

    let ic_params = ZeldovichPancakeParams {
        n_side,
        box_size_m: box_m,
        a_cross,
        mode: 1,
        axis: Axis::X,
        matter_kind: MatterKind::CombinedMatter,
        velocity_convention: VelocityConventionV1::CanonicalComoving,
    };
    let (pset, _) = generate_zeldovich_pancake_1d(&eds, a_init, &ic_params).unwrap();
    let units = CodeUnits::from_comoving_box_exact_roundtrip(box_m, pset.total_mass_kg()).unwrap();
    assert!(units.is_exact_pow2_roundtrip());

    let mut state = ComovingState::from_si(
        units,
        box_m,
        a_init,
        StepCount::new(0),
        &pset.ids,
        &pset.kinds,
        &pset.masses_kg,
        &pset.positions_m,
        &pset.velocities_m_s,
    )
    .unwrap();

    // Softening eps = 0.25 * dq suppresses transverse discrete-lattice shot noise
    // on an 8^3 grid while keeping the fundamental k = 2*pi/L pancake clean.
    let eps_code = 0.25 * state.box_size() / (n_side as f64);
    let solver = EwaldPeriodicSolver::new(
        PlummerSoftening::positive(eps_code).unwrap(),
        EwaldParams::standard(),
    );

    solver.evaluate(&mut state).unwrap();
    let d0 = compute_comoving_diagnostics(&state).unwrap();
    let mut tracker = LayzerIrvineTracker::new(a_init, &d0);

    let n_steps = 40usize;
    let ln_a0 = a_init.get().ln();
    let ln_a1 = a_eval.get().ln();
    let mut max_li_rel = 0.0_f64;
    let mut final_li_rel = 0.0_f64;
    let mut max_li_du = 0.0_f64;
    let mut u_min = d0.comoving_potential_energy;
    let mut u_max = d0.comoving_potential_energy;

    for s in 1..=n_steps {
        let a_next = if s == n_steps {
            a_eval
        } else {
            let frac = (s as f64) / (n_steps as f64);
            ScaleFactor::new((ln_a0 + frac * (ln_a1 - ln_a0)).exp()).unwrap()
        };
        let rep = step_kdk_comoving(&mut state, a_next, &eds, &solver).unwrap();
        assert_eq!(rep.force_evaluations, 1);
        let d = compute_comoving_diagnostics(&state).unwrap();
        u_min = u_min.min(d.comoving_potential_energy);
        u_max = u_max.max(d.comoving_potential_energy);
        let li = tracker.update(a_next, &d).unwrap();
        if let Some(r) = li.relative_residual {
            max_li_rel = max_li_rel.max(r.abs());
            final_li_rel = r.abs();
        }
        if let Some(r_du) = li.relative_to_delta_u {
            max_li_du = max_li_du.max(r_du.abs());
        }
    }

    // Compare against exact 1D Zel'dovich pancake x(q, a) = q + (1/k)(a/a_cross) sin(k q).
    let box_c = state.box_size();
    let dq = box_c / (n_side as f64);
    let k = TAU / box_c;
    let max_disp_exact = a_eval.get() / (k * a_cross.get());
    let mut max_dx_err = 0.0_f64;
    let mut sum_sq_err = 0.0_f64;
    let ns = n_side as usize;
    for ix in 0..ns {
        let qx = (ix as f64 + 0.5) * dq;
        let x_exp = wrap_periodic_code(qx + max_disp_exact * (k * qx).sin(), box_c);
        for iy in 0..ns {
            for iz in 0..ns {
                let idx = (ix * ns + iy) * ns + iz;
                let x_got = state.position(idx)[0];
                let mut err = x_got - x_exp;
                if err > 0.5 * box_c {
                    err -= box_c;
                } else if err < -0.5 * box_c {
                    err += box_c;
                }
                max_dx_err = max_dx_err.max(err.abs());
                sum_sq_err += err * err;
            }
        }
    }
    let rms_err_rel_l = (sum_sq_err / (state.len() as f64)).sqrt() / box_c;
    let max_err_rel_l = max_dx_err / box_c;
    let max_err_rel_disp = max_dx_err / max_disp_exact;

    let d_fin = compute_comoving_diagnostics(&state).unwrap();
    let dp_can = vec3_norm([
        d_fin.canonical_momentum[0] - d0.canonical_momentum[0],
        d_fin.canonical_momentum[1] - d0.canonical_momentum[1],
        d_fin.canonical_momentum[2] - d0.canonical_momentum[2],
    ]);

    eprintln!(
        "G9 (EdS 8^3, z=50->1.5, a/a_c=0.8, 40 steps, eps=0.25*dq): max|dx|/L={max_err_rel_l:.3e}, rms|dx|/L={rms_err_rel_l:.3e}, max|dx|/A_disp={max_err_rel_disp:.3e}, |dP_can|={dp_can:.3e}"
    );
    eprintln!(
        "G10 (Layzer-Irvine): U_com in [{u_min:+.3e}, {u_max:+.3e}] (crosses 0), max|res|/|dU_com|={max_li_du:.3e}, final|res|/|U_com|={final_li_rel:.3e}, peak_spike|res|/|U_com|={max_li_rel:.3e}"
    );

    assert!(max_err_rel_l < 1.0e-2, "max_err_rel_l={max_err_rel_l:.3e}");
    assert!(
        max_err_rel_disp < 5.0e-2,
        "max_err_rel_disp={max_err_rel_disp:.3e}"
    );
    assert!(dp_can <= 1.0e-12, "dp_can={dp_can:.3e}");
    assert!(u_max > 0.0 && u_min < 0.0, "expected U_com zero-crossing");
    assert!(max_li_du < 5.0e-3, "max_li_du={max_li_du:.3e}");
    assert!(final_li_rel < 5.0e-3, "final_li_rel={final_li_rel:.3e}");
}

#[test]
fn comoving_snapshot_resume_is_bit_identical() {
    let toml_cfg = r#"
schema_version = 1
[universe]
name = "comoving_resume_64"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 67.4
omega_m = 0.315
omega_k = 0.0
t_cmb_0_k = 2.72548
n_eff = 3.046
omega_lambda = 0.6849079066487018
[timeline]
initial_redshift = 50.0
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 10.0
velocity_convention = "canonical_comoving"
[initial_conditions]
kind = "uniform_lattice_perturbed"
n_side = 4
seed = 123
displacement_sigma_grid = 0.08
velocity_sigma_km_s = 15.0
"#;
    let cfg = parse_and_validate_config(toml_cfg, "comoving_resume_64").unwrap();
    let ic_out = generate_initial_conditions(&cfg).unwrap();
    let p0 = &ic_out.snapshot.payload.particles;
    let box_m = ic_out.snapshot.payload.state.box_size_m.unwrap();
    let units = CodeUnits::from_comoving_box_exact_roundtrip(box_m, p0.total_mass_kg()).unwrap();
    let solver = EwaldPeriodicSolver::new(
        PlummerSoftening::positive(0.1 * (box_m / units.length_m()) / 4.0).unwrap(),
        EwaldParams::standard(),
    );

    let a0 = ic_out.snapshot.payload.state.scale_factor;
    let schedule: Vec<ScaleFactor> = (1..=6)
        .map(|i| ScaleFactor::new(a0.get() * (0.15 * i as f64).exp()).unwrap())
        .collect();

    // Uninterrupted 6 steps.
    let mut full = ComovingState::from_si(
        units,
        box_m,
        a0,
        StepCount::new(0),
        &p0.ids,
        &p0.kinds,
        &p0.masses_kg,
        &p0.positions_m,
        &p0.velocities_m_s,
    )
    .unwrap();
    for &a_next in &schedule {
        step_kdk_comoving(&mut full, a_next, &cfg.cosmology, &solver).unwrap();
    }

    // 3 steps -> save JSON -> load JSON -> recompute CodeUnits from conserved (box_m, total_mass) -> 3 steps.
    let mut split = ComovingState::from_si(
        units,
        box_m,
        a0,
        StepCount::new(0),
        &p0.ids,
        &p0.kinds,
        &p0.masses_kg,
        &p0.positions_m,
        &p0.velocities_m_s,
    )
    .unwrap();
    for &a_next in &schedule[..3] {
        step_kdk_comoving(&mut split, a_next, &cfg.cosmology, &solver).unwrap();
    }
    let exp = split.to_si().unwrap();
    let mut mid_payload = ic_out.snapshot.payload.clone();
    mid_payload.state.step = exp.step;
    mid_payload.state.scale_factor = exp.scale_factor;
    mid_payload.particles = ParticleSetV1::new(
        exp.ids,
        exp.masses_kg,
        exp.positions_m,
        exp.canonical_momenta_m_s,
        exp.kinds,
        Some(exp.box_size_m),
    )
    .unwrap();
    let env = SnapshotEnvelopeV1::seal(mid_payload).unwrap();
    let path = std::env::temp_dir().join(format!("cg-g3b-resume-{}.json", std::process::id()));
    save_snapshot(&path, &env, WritePolicy::Overwrite, false).unwrap();
    let loaded = load_snapshot(&path).unwrap();
    let _ = std::fs::remove_file(&path);

    let lp = &loaded.payload.particles;
    let lbox = loaded.payload.state.box_size_m.unwrap();
    let resumed_units =
        CodeUnits::from_comoving_box_exact_roundtrip(lbox, lp.total_mass_kg()).unwrap();
    assert_eq!(units, resumed_units);
    let mut resumed = ComovingState::from_si(
        resumed_units,
        lbox,
        loaded.payload.state.scale_factor,
        loaded.payload.state.step,
        &lp.ids,
        &lp.kinds,
        &lp.masses_kg,
        &lp.positions_m,
        &lp.velocities_m_s,
    )
    .unwrap();
    for &a_next in &schedule[3..] {
        step_kdk_comoving(&mut resumed, a_next, &cfg.cosmology, &solver).unwrap();
    }

    assert_eq!(full.step(), resumed.step());
    assert_eq!(
        full.scale_factor().get().to_bits(),
        resumed.scale_factor().get().to_bits()
    );
    for i in 0..full.len() {
        for k in 0..3 {
            assert_eq!(
                full.position(i)[k].to_bits(),
                resumed.position(i)[k].to_bits(),
                "pos mismatch i={i} k={k}"
            );
            assert_eq!(
                full.canonical_momentum(i)[k].to_bits(),
                resumed.canonical_momentum(i)[k].to_bits(),
                "p mismatch i={i} k={k}"
            );
        }
    }
}

#[test]
fn g10_layzer_irvine_second_order_convergence_and_step_wrappers() {
    use cosmogenesis_core::{TimeStep, Vec3, constants::NOMINAL_SOLAR_MASS_KG};
    use cosmogenesis_gravity::{step_kdk_comoving_dln_a, step_kdk_comoving_dt};

    let lcdm = CosmologyParams::planck_2018_flat_reference().unwrap();
    let a0 = ScaleFactor::new(0.2).unwrap();
    let a1 = ScaleFactor::new(0.8).unwrap();
    let box_m = 5.0 * MEGAPARSEC_M;
    let total_mass = NOMINAL_SOLAR_MASS_KG * 5.0e12;
    let units = CodeUnits::from_comoving_box_exact_roundtrip(box_m, total_mass).unwrap();
    let box_c = box_m / units.length_m();

    let positions = [
        [0.18 * box_c, 0.22 * box_c, 0.31 * box_c],
        [0.39 * box_c, 0.28 * box_c, 0.27 * box_c],
        [0.64 * box_c, 0.71 * box_c, 0.58 * box_c],
        [0.77 * box_c, 0.63 * box_c, 0.44 * box_c],
        [0.52 * box_c, 0.14 * box_c, 0.86 * box_c],
        [0.11 * box_c, 0.82 * box_c, 0.73 * box_c],
    ];
    let m_each = (total_mass / units.mass_kg()) / 5.0;
    let masses = vec![m_each, m_each, m_each, m_each, m_each, 0.0];
    let kinds = vec![
        MatterKind::DarkMatter,
        MatterKind::DarkMatter,
        MatterKind::Baryonic,
        MatterKind::Baryonic,
        MatterKind::CombinedMatter,
        MatterKind::TestParticle,
    ];
    let ids: Vec<ParticleId> = (0..6).map(ParticleId::new).collect();
    let solver = EwaldPeriodicSolver::new(
        PlummerSoftening::positive(0.05 * box_c).unwrap(),
        EwaldParams::standard(),
    );

    let mut max_raws = Vec::new();
    let total_dln_a = (a1.get() / a0.get()).ln();
    for &n_steps in &[40usize, 80, 160] {
        let mut st = ComovingState::from_code_units(
            units,
            box_c,
            a0,
            StepCount::new(0),
            ids.clone(),
            kinds.clone(),
            masses.clone(),
            &positions,
            &[[0.0; 3]; 6],
        )
        .unwrap();
        solver.evaluate(&mut st).unwrap();
        let d0 = compute_comoving_diagnostics(&st).unwrap();
        let mut tracker = LayzerIrvineTracker::new(a0, &d0);
        let dln_a = total_dln_a / (n_steps as f64);
        let mut max_raw = 0.0_f64;
        let mut max_du = 0.0_f64;
        for _ in 0..n_steps {
            step_kdk_comoving_dln_a(&mut st, dln_a, &lcdm, &solver).unwrap();
            let d = compute_comoving_diagnostics(&st).unwrap();
            let li = tracker.update(st.scale_factor(), &d).unwrap();
            max_raw = max_raw.max(li.raw_residual.abs());
            if let Some(r) = li.relative_to_delta_u {
                max_du = max_du.max(r.abs());
            }
        }
        eprintln!("G10-conv N_steps={n_steps}: max|raw|={max_raw:.3e}, max|res|/|dU|={max_du:.3e}");
        max_raws.push(max_raw);
    }
    let ratio1 = max_raws[0] / max_raws[1];
    let ratio2 = max_raws[1] / max_raws[2];
    eprintln!("G10-conv ratios (expect ~4.0): [{ratio1:.2}, {ratio2:.2}]");
    assert!(ratio1 > 3.5 && ratio2 > 3.5, "ratios=[{ratio1}, {ratio2}]");

    // Verify from_si_peculiar + step_kdk_comoving_dt wrapper.
    let mut st_dt = ComovingState::from_si_peculiar(
        units,
        box_m,
        a0,
        StepCount::new(0),
        &ids[..2],
        &kinds[..2],
        &[
            cosmogenesis_core::Mass::from_kg(1.0e13 * NOMINAL_SOLAR_MASS_KG).unwrap(),
            cosmogenesis_core::Mass::from_kg(1.0e13 * NOMINAL_SOLAR_MASS_KG).unwrap(),
        ],
        &[
            Vec3::try_new(0.2 * box_m, 0.2 * box_m, 0.2 * box_m).unwrap(),
            Vec3::try_new(0.7 * box_m, 0.7 * box_m, 0.7 * box_m).unwrap(),
        ],
        &[
            Vec3::try_new(1.0e5, 0.0, 0.0).unwrap(),
            Vec3::try_new(-1.0e5, 0.0, 0.0).unwrap(),
        ],
    )
    .unwrap();
    let v_pec = st_dt.peculiar_velocity(0)[0] * units.velocity_m_s();
    assert!(((v_pec - 1.0e5) / 1.0e5).abs() < 1.0e-14);
    let rep = step_kdk_comoving_dt(
        &mut st_dt,
        TimeStep::from_seconds(1.0e14).unwrap(),
        &lcdm,
        &solver,
    )
    .unwrap();
    assert_eq!(rep.force_evaluations, 2); // priming step
    assert!(rep.a_end.get() > a0.get());
}
