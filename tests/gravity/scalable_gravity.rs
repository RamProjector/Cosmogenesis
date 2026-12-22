//! Phase 4 — Slice 4A integration tests & benchmarks for scalable periodic
//! comoving gravity (`PmPeriodicSolver`, `PppmPeriodicSolver`) against the
//! reference `EwaldPeriodicSolver`.

use std::time::Instant;

use cosmogenesis_core::{Mass, MatterKind, ParticleId, ScaleFactor, StepCount};
use cosmogenesis_cosmology::CosmologyParams;
use cosmogenesis_gravity::{
    CodeUnits, ComovingSolver, ComovingState, EwaldParams, EwaldPeriodicSolver, GravityError,
    LayzerIrvineTracker, PlummerSoftening, PmGradient, PmParams, PmPeriodicSolver, PppmParams,
    PppmPeriodicSolver, compute_comoving_diagnostics, step_kdk_comoving_dln_a,
};
use cosmogenesis_initial_conditions::{DeterministicRng, generate_initial_conditions};
use cosmogenesis_storage::{VelocityConventionV1, parse_and_validate_config};

fn build_state_from_toml(toml: &str) -> (CosmologyParams, ComovingState) {
    let cfg = parse_and_validate_config(toml, "scalable").unwrap();
    let ic = generate_initial_conditions(&cfg).unwrap();
    let p = &ic.snapshot.payload;
    let s = &p.state;
    let box_m = s.box_size_m.unwrap();
    let units =
        CodeUnits::from_comoving_box_exact_roundtrip(box_m, p.particles.total_mass_kg()).unwrap();
    let st = match s.velocity_convention {
        VelocityConventionV1::CanonicalComoving => ComovingState::from_si(
            units,
            box_m,
            s.scale_factor,
            s.step,
            &p.particles.ids,
            &p.particles.kinds,
            &p.particles.masses_kg,
            &p.particles.positions_m,
            &p.particles.velocities_m_s,
        )
        .unwrap(),
        VelocityConventionV1::Peculiar => ComovingState::from_si_peculiar(
            units,
            box_m,
            s.scale_factor,
            s.step,
            &p.particles.ids,
            &p.particles.kinds,
            &p.particles.masses_kg,
            &p.particles.positions_m,
            &p.particles.velocities_m_s,
        )
        .unwrap(),
        VelocityConventionV1::Proper => panic!("expected comoving"),
    };
    (cfg.cosmology, st)
}

fn force_error_stats(ref_st: &ComovingState, test_st: &ComovingState) -> (f64, f64, f64) {
    let n = ref_st.len();
    let mut errs = Vec::with_capacity(n);
    for i in 0..n {
        let gr = ref_st.comoving_acceleration(i).unwrap();
        let gt = test_st.comoving_acceleration(i).unwrap();
        let nr = (gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2]).sqrt();
        let diff =
            ((gt[0] - gr[0]).powi(2) + (gt[1] - gr[1]).powi(2) + (gt[2] - gr[2]).powi(2)).sqrt();
        if nr > 0.0 {
            errs.push(diff / nr);
        }
    }
    errs.sort_by(f64::total_cmp);
    let m = errs.len();
    let median = errs[m / 2];
    let p99 = errs[((m as f64) * 0.99).floor().min((m - 1) as f64) as usize];
    let max = errs[m - 1];
    (median, p99, max)
}

fn net_force_norm(st: &ComovingState) -> f64 {
    let mut s = [0.0; 3];
    for i in 0..st.len() {
        let m = st.masses()[i];
        let g = st.comoving_acceleration(i).unwrap();
        for k in 0..3 {
            s[k] += m * g[k];
        }
    }
    (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt()
}

fn total_u_com(st: &ComovingState) -> f64 {
    compute_comoving_diagnostics(st)
        .unwrap()
        .comoving_potential_energy
}

#[test]
fn p4_pppm_matches_ewald_force_error_histogram_and_potential() {
    // 1. Random clustered 64-particle box with close pairs (eps = 0.01 L, unequal masses + test particle).
    let units = CodeUnits::with_unit_g(1.0, 1.0).unwrap();
    let mut rng = DeterministicRng::from_seed_u64(2026, 1);
    let n = 64usize;
    let mut ids = Vec::with_capacity(n);
    let mut kinds = Vec::with_capacity(n);
    let mut masses = Vec::with_capacity(n);
    let mut pos: Vec<[f64; 3]> = Vec::with_capacity(n);
    for i in 0..n {
        ids.push(ParticleId::new(i as u64));
        if i == n - 1 {
            kinds.push(MatterKind::TestParticle);
            masses.push(0.0);
        } else {
            kinds.push(MatterKind::CombinedMatter);
            masses.push(0.5 + rng.uniform_open01());
        }
        // Place particles with a couple of tight pairs (i=1 near i=0, i=3 near i=2).
        if i == 1 {
            pos.push([pos[0][0] + 0.012, pos[0][1] + 0.004, pos[0][2] + 0.003]);
        } else if i == 3 {
            pos.push([(pos[2][0] + 0.991) % 1.0, pos[2][1] + 0.006, pos[2][2]]);
        } else {
            pos.push([
                rng.uniform_open01(),
                rng.uniform_open01(),
                rng.uniform_open01(),
            ]);
        }
    }
    // Use unsoftened (eps = 0) first for exact alpha-independent comparison against Ewald!
    let base_st = ComovingState::from_code_units(
        units,
        1.0,
        ScaleFactor::PRESENT,
        StepCount::new(0),
        ids,
        kinds,
        masses,
        &pos,
        &vec![[0.0; 3]; n],
    )
    .unwrap();

    let ewald = EwaldPeriodicSolver::new(
        PlummerSoftening::unsoftened(),
        EwaldParams::high_precision(),
    );
    let mut ref_st = base_st.clone();
    ewald.evaluate(&mut ref_st).unwrap();
    let u_ref = total_u_com(&ref_st);

    for (label, params, max_med, max_p99, max_u) in [
        (
            "pppm-16-std(direct)",
            PppmParams::standard(16).unwrap(),
            5.0e-3,
            4.0e-2,
            1.2e-1,
        ),
        (
            "pppm-32-std(cell5)",
            PppmParams::standard(32).unwrap(),
            5.0e-3,
            6.0e-2,
            3.0e-2,
        ),
        (
            "pppm-32-hi(cell3)",
            PppmParams::high_precision(32).unwrap(),
            1.5e-3,
            1.0e-2,
            2.0e-2,
        ),
        (
            "pppm-32-fd4",
            PppmParams::new(32, 1.25, 4.5, PmGradient::FourthOrderFd).unwrap(),
            6.0e-3,
            6.0e-2,
            3.0e-2,
        ),
    ] {
        let solver = PppmPeriodicSolver::new(PlummerSoftening::unsoftened(), params).unwrap();
        let mut st = base_st.clone();
        solver.evaluate(&mut st).unwrap();
        let (med, p99, max) = force_error_stats(&ref_st, &st);
        let u_rel = (total_u_com(&st) - u_ref).abs() / u_ref.abs();
        let net = net_force_norm(&st);
        println!(
            "P4A N=64 clustered eps=0 {label:20}: med={med:.3e} p99={p99:.3e} max={max:.3e} |dU/U|={u_rel:.3e} |netF|={net:.3e}"
        );
        assert!(med <= max_med, "{label} med={med} > {max_med}");
        assert!(p99 <= max_p99, "{label} p99={p99} > {max_p99}");
        assert!(u_rel <= max_u, "{label} u_rel={u_rel} > {max_u}");
        assert!(net < 1.0e-11, "{label} net={net}");
    }

    // 2. Softened (eps = 0.005 L) matched 8^3 = 512 perturbed lattice vs Ewald::standard.
    let toml_512 = r#"
schema_version = 1
[universe]
name = "match_512"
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
box_size_mpc = 50.0
velocity_convention = "canonical_comoving"
[initial_conditions]
kind = "uniform_lattice_perturbed"
n_side = 8
seed = 99
displacement_sigma_grid = 0.25
"#;
    let (_, st512_base) = build_state_from_toml(toml_512);
    let eps_code = PlummerSoftening::new(0.005 * st512_base.box_size()).unwrap();
    let ewald512 = EwaldPeriodicSolver::new(eps_code, EwaldParams::standard());
    let mut ref512 = st512_base.clone();
    ewald512.evaluate(&mut ref512).unwrap();

    let pppm512 = PppmPeriodicSolver::new(eps_code, PppmParams::standard(32).unwrap()).unwrap();
    let mut test512 = st512_base.clone();
    pppm512.evaluate(&mut test512).unwrap();
    let (med, p99, max) = force_error_stats(&ref512, &test512);
    println!(
        "P4A N=512 perturbed eps=0.005L pppm-32-std vs ewald: med={med:.3e} p99={p99:.3e} max={max:.3e}"
    );
    // Small O(alpha^3 eps_u^2) softening-screening shift between alpha_ewald=3.2 and alpha_pppm=12.8 is ~5e-2;
    // with eps=0.005L, alpha_pppm^3 * eps_u^2 = 2097 * 2.5e-5 = 0.052, while force diff stays well under 1e-2 at typical pair dist ~0.1L.
    assert!(med < 1.0e-2, "512 pppm med={med}");
    assert!(p99 < 6.0e-2, "512 pppm p99={p99}");

    let pppm512_hi =
        PppmPeriodicSolver::new(eps_code, PppmParams::high_precision(32).unwrap()).unwrap();
    let mut test512_hi = st512_base.clone();
    pppm512_hi.evaluate(&mut test512_hi).unwrap();
    let (hmed, hp99, hmax) = force_error_stats(&ref512, &test512_hi);
    println!(
        "P4A N=512 perturbed eps=0.005L pppm-32-hi  vs ewald: med={hmed:.3e} p99={hp99:.3e} max={hmax:.3e}"
    );
    assert!(hmed < 3.0e-3, "512 pppm-hi med={hmed}");
    assert!(hp99 < 2.0e-2, "512 pppm-hi p99={hp99}");

    // Pure PM (64^3, fd4) vs Ewald on the same 512 perturbed lattice (grid spacing h = 0.0156L vs mean sep 0.125L).
    let pm512 = PmPeriodicSolver::new(PmParams::standard(64).unwrap()).unwrap();
    let mut pm_st = st512_base;
    pm512.evaluate(&mut pm_st).unwrap();
    let (pmed, pp99, pmax) = force_error_stats(&ref512, &pm_st);
    println!(
        "P4A N=512 perturbed eps=0.005L pm-64-fd4 vs ewald  : med={pmed:.3e} p99={pp99:.3e} max={pmax:.3e}"
    );
    assert!(pmed < 1.0e-1, "512 pm med={pmed}");
}

#[test]
fn p4_lattice_zero_force_shift_invariance_and_zeldovich_pancake() {
    let units = CodeUnits::with_unit_g(1.0, 1.0).unwrap();

    // 1. Uniform 4^3 = 64 lattice -> zero force on every particle for PM and P3M.
    let ns = 4usize;
    let mut ids = Vec::new();
    let mut pos = Vec::new();
    let dq = 1.0 / (ns as f64);
    for ix in 0..ns {
        for iy in 0..ns {
            for iz in 0..ns {
                ids.push(ParticleId::new(ids.len() as u64));
                pos.push([
                    (ix as f64 + 0.5) * dq,
                    (iy as f64 + 0.5) * dq,
                    (iz as f64 + 0.5) * dq,
                ]);
            }
        }
    }
    let lat = ComovingState::from_code_units(
        units,
        1.0,
        ScaleFactor::PRESENT,
        StepCount::new(0),
        ids,
        vec![MatterKind::CombinedMatter; 64],
        vec![1.0 / 64.0; 64],
        &pos,
        &vec![[0.0; 3]; 64],
    )
    .unwrap();

    for solver in [
        ComovingSolver::Pm(Box::new(
            PmPeriodicSolver::new(PmParams::new(16, PmGradient::Spectral, 0.0, false).unwrap())
                .unwrap(),
        )),
        ComovingSolver::Pm(Box::new(
            PmPeriodicSolver::new(PmParams::standard(16).unwrap()).unwrap(),
        )),
        ComovingSolver::Pppm(Box::new(
            PppmPeriodicSolver::new(
                PlummerSoftening::new(0.015).unwrap(),
                PppmParams::standard(16).unwrap(),
            )
            .unwrap(),
        )),
    ] {
        let mut st = lat.clone();
        let rep = solver.evaluate(&mut st).unwrap();
        let max_g = rep.max_acceleration.unwrap();
        assert!(
            max_g < 1.0e-12,
            "solver={} lattice max|g|={max_g}",
            solver.kind_label()
        );
    }

    // 2. 1D EdS Zel'dovich pancake (8^3 = 512, z=50 -> 1.5, a/a_cross=0.8, 30 dln_a steps)
    //    for both PM (32^3, fd4) and P3M (32^3, standard).
    let toml_z = r#"
schema_version = 1
[universe]
name = "zeld_512"
initial_condition_class = "analytic_benchmark"
[cosmology]
h0_km_s_mpc = 70.0
omega_m = 1.0
omega_r = 0.0
omega_lambda = 0.0
omega_k = 0.0
[timeline]
initial_redshift = 50.0
final_redshift = 1.5
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 10.0
velocity_convention = "canonical_comoving"
[initial_conditions]
kind = "zeldovich_pancake_1d"
n_side = 8
axis = "x"
mode = 1
crossing_scale_factor = 0.5
"#;
    let (eds, st_z_base) = build_state_from_toml(toml_z);
    let a_init = st_z_base.scale_factor();
    let a_end = ScaleFactor::new(0.4).unwrap(); // a/a_cross = 0.8 (z = 1.5)
    let n = st_z_base.len();

    let n_steps = 40usize;
    let dln_a = (a_end.get() / a_init.get()).ln() / (n_steps as f64);
    let k_wave = std::f64::consts::TAU / st_z_base.box_size();
    let amp = 0.8 / k_wave;
    let dq_z = st_z_base.box_size() / 8.0;

    for (label, solver, max_amp_err) in [
        (
            "pm-32-sm1",
            ComovingSolver::Pm(Box::new(
                PmPeriodicSolver::new(
                    PmParams::new(32, PmGradient::FourthOrderFd, 1.0, false).unwrap(),
                )
                .unwrap(),
            )),
            0.05,
        ),
        (
            "pppm-32-std",
            ComovingSolver::Pppm(Box::new(
                PppmPeriodicSolver::new(
                    PlummerSoftening::new(0.25 * dq_z).unwrap(),
                    PppmParams::standard(32).unwrap(),
                )
                .unwrap(),
            )),
            0.05,
        ),
    ] {
        let mut st = st_z_base.clone();
        let d0 = {
            solver.evaluate(&mut st).unwrap();
            compute_comoving_diagnostics(&st).unwrap()
        };
        let mut tracker = LayzerIrvineTracker::new(a_init, &d0);
        let mut max_li_du = 0.0_f64;
        for _ in 0..n_steps {
            let rep = step_kdk_comoving_dln_a(&mut st, dln_a, &eds, &solver).unwrap();
            let diag = compute_comoving_diagnostics(&st).unwrap();
            let li = tracker.update(rep.a_end, &diag).unwrap();
            if let Some(r) = li.relative_to_delta_u {
                max_li_du = max_li_du.max(r.abs());
            }
        }
        let mut max_dx = 0.0_f64;
        let box_l = st.box_size();
        for i in 0..n {
            let ix = i / 64;
            let q = (ix as f64 + 0.5) * dq_z;
            let x_exact = (q + amp * (k_wave * q).sin()).rem_euclid(box_l);
            let mut dx = st.position(i)[0] - x_exact;
            if dx >= 0.5 * box_l {
                dx -= box_l;
            } else if dx < -0.5 * box_l {
                dx += box_l;
            }
            max_dx = max_dx.max(dx.abs());
        }
        let d_end = compute_comoving_diagnostics(&st).unwrap();
        let p_drift = d_end.canonical_momentum_norm();
        println!(
            "P4A G9 Zel'dovich {label:12}: max|dx|/L={:.3e} max|dx|/A={:.3e} |P_can|={p_drift:.3e} max|LI/dU|={max_li_du:.3e}",
            max_dx / box_l,
            max_dx / amp
        );
        assert!(
            max_dx / amp < max_amp_err,
            "{label} max_dx/amp={} > {max_amp_err}",
            max_dx / amp
        );
        assert!(p_drift < 1.0e-12, "{label} p_drift={p_drift}");
    }
}

#[test]
fn p4_resume_0ulp_and_pppm_guards() {
    let toml = r#"
schema_version = 1
[universe]
name = "res_64"
initial_condition_class = "demonstration"
[cosmology]
h0_km_s_mpc = 67.4
omega_m = 0.315
omega_k = 0.0
t_cmb_0_k = 2.72548
n_eff = 3.046
omega_lambda = 0.6849079066487018
[timeline]
initial_redshift = 10.0
final_redshift = 0.0
[domain]
coordinate_frame = "comoving_periodic"
box_size_mpc = 20.0
velocity_convention = "canonical_comoving"
[initial_conditions]
kind = "uniform_lattice_perturbed"
n_side = 4
seed = 123
displacement_sigma_grid = 0.2
"#;
    let (cosmo, base) = build_state_from_toml(toml);
    let box_m = base.box_size() * base.units().length_m();

    for solver in [
        ComovingSolver::Pm(Box::new(
            PmPeriodicSolver::new(PmParams::standard(16).unwrap()).unwrap(),
        )),
        ComovingSolver::Pppm(Box::new(
            PppmPeriodicSolver::new(
                PlummerSoftening::new(0.01 * base.box_size()).unwrap(),
                PppmParams::standard(32).unwrap(),
            )
            .unwrap(),
        )),
    ] {
        let mut full = base.clone();
        for _ in 0..6 {
            step_kdk_comoving_dln_a(&mut full, 0.03, &cosmo, &solver).unwrap();
        }
        let mut p1 = base.clone();
        for _ in 0..3 {
            step_kdk_comoving_dln_a(&mut p1, 0.03, &cosmo, &solver).unwrap();
        }
        let si = p1.to_si().unwrap();
        let total_m: f64 = si.masses_kg.iter().copied().map(Mass::as_kg).sum();
        let units2 = CodeUnits::from_comoving_box_exact_roundtrip(box_m, total_m).unwrap();
        let mut p2 = ComovingState::from_si(
            units2,
            si.box_size_m,
            si.scale_factor,
            si.step,
            &si.ids,
            &si.kinds,
            &si.masses_kg,
            &si.positions_m,
            &si.canonical_momenta_m_s,
        )
        .unwrap();
        for _ in 0..3 {
            step_kdk_comoving_dln_a(&mut p2, 0.03, &cosmo, &solver).unwrap();
        }
        for i in 0..full.len() {
            for k in 0..3 {
                assert_eq!(
                    full.position(i)[k].to_bits(),
                    p2.position(i)[k].to_bits(),
                    "pos mismatch solver={} i={i} k={k}",
                    solver.kind_label()
                );
                assert_eq!(
                    full.canonical_momentum(i)[k].to_bits(),
                    p2.canonical_momentum(i)[k].to_bits(),
                    "mom mismatch solver={} i={i} k={k}",
                    solver.kind_label()
                );
            }
        }
    }

    // Guards: odd n_grid, eps/L >= r_cut/L, ZeroSeparation, softening breach detection.
    assert!(PmParams::standard(15).is_err());
    assert!(PmParams::standard(6).is_err());
    let units = CodeUnits::with_unit_g(1.0, 1.0).unwrap();
    let pppm_big_eps = PppmPeriodicSolver::new(
        PlummerSoftening::new(0.25).unwrap(), // >= r_cut_u = 0.1758 for n_grid=32
        PppmParams::standard(32).unwrap(),
    )
    .unwrap();
    let mut pair = ComovingState::from_code_units(
        units,
        1.0,
        ScaleFactor::PRESENT,
        StepCount::new(0),
        vec![ParticleId::new(0), ParticleId::new(1)],
        vec![MatterKind::CombinedMatter; 2],
        vec![1.0, 1.0],
        &[[0.1, 0.1, 0.1], [0.105, 0.1, 0.1]],
        &[[0.0; 3]; 2],
    )
    .unwrap();
    assert!(matches!(
        pppm_big_eps.evaluate(&mut pair),
        Err(GravityError::InvalidSoftening(_))
    ));

    let pppm_breach = PppmPeriodicSolver::new(
        PlummerSoftening::new(0.02).unwrap(),
        PppmParams::standard(32).unwrap(),
    )
    .unwrap();
    let rep = pppm_breach.evaluate(&mut pair).unwrap();
    assert!(rep.min_separation_below_softening);
    assert!((rep.min_pair_distance.unwrap() - 0.005).abs() < 1.0e-12);

    let mut zero = ComovingState::from_code_units(
        units,
        1.0,
        ScaleFactor::PRESENT,
        StepCount::new(0),
        vec![ParticleId::new(0), ParticleId::new(1)],
        vec![MatterKind::CombinedMatter; 2],
        vec![1.0, 1.0],
        &[[0.2, 0.2, 0.2], [0.2, 0.2, 0.2]],
        &[[0.0; 3]; 2],
    )
    .unwrap();
    let pppm_unsoft = PppmPeriodicSolver::new(
        PlummerSoftening::unsoftened(),
        PppmParams::standard(32).unwrap(),
    )
    .unwrap();
    assert!(matches!(
        pppm_unsoft.evaluate(&mut zero),
        Err(GravityError::ZeroSeparation { .. })
    ));
}

#[test]
#[ignore = "throughput benchmark; run with `cargo test --release -p cosmogenesis-gravity --test scalable_gravity -- --ignored --nocapture`"]
fn p4_scaling_benchmark_4096_and_32768() {
    for &n_side in &[8usize, 16, 32] {
        let toml = format!(
            r#"
schema_version = 1
[universe]
name = "bench_{n_side}"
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
box_size_mpc = 100.0
velocity_convention = "canonical_comoving"
[initial_conditions]
kind = "uniform_lattice_perturbed"
n_side = {n_side}
seed = 42
displacement_sigma_grid = 0.25
"#
        );
        let (_, base) = build_state_from_toml(&toml);
        let n = base.len();
        let eps = PlummerSoftening::new(0.05 * base.box_size() / (n_side as f64)).unwrap();

        let mut solvers: Vec<(&str, ComovingSolver)> = Vec::new();
        if n_side <= 16 {
            solvers.push((
                "ewald-std",
                ComovingSolver::Ewald(Box::new(EwaldPeriodicSolver::new(
                    eps,
                    EwaldParams::standard(),
                ))),
            ));
        }
        solvers.push((
            "pm-32-fd4",
            ComovingSolver::Pm(Box::new(
                PmPeriodicSolver::new(PmParams::standard(32).unwrap()).unwrap(),
            )),
        ));
        solvers.push((
            "pm-64-fd4",
            ComovingSolver::Pm(Box::new(
                PmPeriodicSolver::new(PmParams::standard(64).unwrap()).unwrap(),
            )),
        ));
        solvers.push((
            "pppm-32-std",
            ComovingSolver::Pppm(Box::new(
                PppmPeriodicSolver::new(eps, PppmParams::standard(32).unwrap()).unwrap(),
            )),
        ));
        solvers.push((
            "pppm-64-std",
            ComovingSolver::Pppm(Box::new(
                PppmPeriodicSolver::new(eps, PppmParams::standard(64).unwrap()).unwrap(),
            )),
        ));
        solvers.push((
            "pppm-64-fd4",
            ComovingSolver::Pppm(Box::new(
                PppmPeriodicSolver::new(
                    eps,
                    PppmParams::new(64, 1.25, 4.5, PmGradient::FourthOrderFd).unwrap(),
                )
                .unwrap(),
            )),
        ));

        for (label, solver) in solvers {
            let mut st = base.clone();
            // Warm up once (allocates/touches scratch).
            solver.evaluate(&mut st).unwrap();
            let iters = if label == "ewald-std" && n_side == 16 {
                1
            } else if n_side == 32 {
                3
            } else {
                5
            };
            let t0 = Instant::now();
            let mut last_pairs = 0u64;
            for _ in 0..iters {
                let rep = solver.evaluate(&mut st).unwrap();
                last_pairs = rep.pair_count;
            }
            let ms = t0.elapsed().as_secs_f64() * 1_000.0 / (iters as f64);
            println!(
                "BENCH N={n:5} ({n_side:2}^3) {label:12}: {ms:8.2} ms/eval  pairs={last_pairs:10}  |netF|={:.2e}",
                net_force_norm(&st)
            );
        }
    }
}
