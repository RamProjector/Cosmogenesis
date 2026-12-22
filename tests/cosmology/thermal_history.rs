//! Integration tests for Phase 5 Slice 5A thermal history: matter-component
//! conservation, `T_r` / `z_eq` analytic checks, Peebles (1968) hydrogen
//! recombination vs Saha freeze-out, and Compton-coupled baryon temperature.
//!
//! The TOML config → validated params path is exercised end-to-end by the CLI
//! `recombination` test in `tests/cosmology/cli_validation.rs` (this test
//! target cannot depend on `cosmogenesis-storage` without a dependency cycle).

use cosmogenesis_core::{DensityParameter, MassDensity, ScaleFactor, Temperature};
use cosmogenesis_cosmology::{
    CosmologyParams, PeeblesRecombinationOptions, critical_density, hubble_rate,
    matter_radiation_equality, radiation_temperature, redshift, saha_electron_fraction,
    solve_recombination,
};
use cosmogenesis_matter::{ComponentKind, MatterComponents, PrimordialComposition};

/// Planck 2018 flat reference cosmology with the `planck_lcdm_box.toml`
/// matter split (`omega_b = 0.0493`, `omega_c = 0.2657`).
fn planck_box_params() -> CosmologyParams {
    let params = CosmologyParams::planck_2018_flat_reference()
        .expect("Planck 2018 flat reference must construct");
    params
        .with_matter_split(
            Some(DensityParameter::non_negative(0.0493).unwrap()),
            Some(DensityParameter::non_negative(0.2657).unwrap()),
        )
        .expect("matter split must be consistent with omega_m = 0.315")
}

#[test]
fn planck_box_recombination_matches_reference_bands() {
    let params = planck_box_params();
    assert!(
        params.omega_b().is_some(),
        "params carry the omega_b/omega_c split"
    );
    let comp = PrimordialComposition::reference_bbn();

    // T_r and z_eq match analytic formulas (acceptance gate).
    let t0 = params.t_cmb_0().unwrap();
    let a_half = ScaleFactor::new(0.5).unwrap();
    assert_eq!(
        radiation_temperature(t0, a_half).unwrap().as_kelvin(),
        t0.as_kelvin() / 0.5
    );
    let a_eq = matter_radiation_equality(&params).unwrap().unwrap();
    let z_eq = redshift::from_scale_factor(a_eq).unwrap().get();
    let z_eq_analytic = params.omega_m().get() / params.omega_r().get() - 1.0;
    assert!((z_eq - z_eq_analytic).abs() <= 1.0e-12 * z_eq_analytic.max(1.0));

    let hist =
        solve_recombination(&params, &comp, &PeeblesRecombinationOptions::default()).unwrap();

    // Peebles residual ionization freeze-out x_e ~ 10^-4.
    assert!(
        hist.x_e_final > 1.0e-4 && hist.x_e_final < 6.0e-4,
        "x_e(z_final) = {}",
        hist.x_e_final
    );
    // Visibility-function decoupling peak z_* near 1090 (Planck 2018: 1089.9).
    assert!(
        hist.z_star > 1050.0 && hist.z_star < 1120.0,
        "z_star = {}",
        hist.z_star
    );
    // Recombination redshifts in the Peebles-model bands.
    let (z_half, z_x10, z_x100) = (
        hist.z_half.unwrap(),
        hist.z_x10.unwrap(),
        hist.z_x100.unwrap(),
    );
    assert!(z_half > 1230.0 && z_half < 1320.0, "z_half = {z_half}");
    assert!(z_x10 > 1010.0 && z_x10 < 1110.0, "z_x10 = {z_x10}");
    assert!(z_x100 > 830.0 && z_x100 < 930.0, "z_x100 = {z_x100}");
}

#[test]
fn peebles_freezes_out_where_saha_collapses() {
    let params = planck_box_params();
    let comp = PrimordialComposition::reference_bbn();
    let hist =
        solve_recombination(&params, &comp, &PeeblesRecombinationOptions::default()).unwrap();

    // Both start in Saha equilibrium at z_initial...
    let s_init = hist.sample_at(hist.z_grid[0]).unwrap();
    assert!((s_init.x_e - s_init.x_e_saha).abs() < 1.0e-3);

    // ...but the equilibrium (Saha) solution collapses exponentially while the
    // Peebles ODE freezes out near 10^-4. At z = 300 the difference is ~10^30.
    let s300 = hist.sample_at(300.0).unwrap();
    assert!(s300.x_e > 1.0e-4 && s300.x_e < 1.0e-3);
    assert!(s300.x_e_saha < 1.0e-30);
    // At z = 0 Saha underflows to exactly zero while Peebles retains x_e ~ 1e-4.
    let s0 = hist.sample_at(0.0).unwrap();
    assert_eq!(s0.x_e_saha, 0.0);
    assert!(s0.x_e > 1.0e-5);
    assert!(s0.x_e > 1.0e4 * s0.x_e_saha.max(1.0e-300));
}

#[test]
fn compton_temperature_locks_then_cools_adiabatically() {
    let params = planck_box_params();
    let comp = PrimordialComposition::reference_bbn();
    let hist =
        solve_recombination(&params, &comp, &PeeblesRecombinationOptions::default()).unwrap();

    // Early: Compton coupling locks T_b to T_r.
    let s = hist.sample_at(1500.0).unwrap();
    assert!((s.t_b_k - s.t_r_k).abs() / s.t_r_k < 1.0e-3);

    // Late: decoupled, adiabatic T_b ∝ a^-2.
    let s5 = hist.sample_at(5.0).unwrap();
    let s1 = hist.sample_at(1.0).unwrap();
    let s0 = hist.sample_at(0.0).unwrap();
    assert!(s5.t_b_k < s5.t_r_k && s0.t_b_k < s0.t_r_k);
    let r51 = s5.t_b_k / s1.t_b_k;
    // T_b ∝ a^-2: T_b(5)/T_b(1) = (6/2)^2 = 9 (within 15 % for residual coupling).
    assert!(
        (r51 - 9.0).abs() / 9.0 < 0.15,
        "T_b(5)/T_b(1) = {r51} (want 9)"
    );
    let r10 = s1.t_b_k / s0.t_b_k;
    assert!(
        (r10 - 4.0).abs() / 4.0 < 0.15,
        "T_b(1)/T_b(0) = {r10} (want 4)"
    );
}

#[test]
fn recombination_history_is_bitwise_deterministic_and_sampleable() {
    let params = planck_box_params();
    let comp = PrimordialComposition::reference_bbn();
    let opts = PeeblesRecombinationOptions::default();
    let h1 = solve_recombination(&params, &comp, &opts).unwrap();
    let h2 = solve_recombination(&params, &comp, &opts).unwrap();
    assert_eq!(h1.z_star.to_bits(), h2.z_star.to_bits());
    assert_eq!(h1.x_e_final.to_bits(), h2.x_e_final.to_bits());
    assert_eq!(h1.visibility_peak.to_bits(), h2.visibility_peak.to_bits());
    assert_eq!(h1.x_e, h2.x_e);
    assert_eq!(h1.visibility, h2.visibility);

    // sample_at is range-checked and monotone in x_e across recombination.
    assert!(h1.sample_at(h1.z_grid[0] + 1.0).is_err());
    assert!(h1.sample_at(-0.5).is_err());
    let a = h1.sample_at(1100.0).unwrap();
    let b = h1.sample_at(900.0).unwrap();
    assert!(a.x_e > b.x_e);
}

#[test]
fn matter_budget_conserves_and_reproduces_omegas_from_planck_box() {
    let params = planck_box_params();
    let h0 = hubble_rate(&params, ScaleFactor::PRESENT).unwrap();
    let rho_c = critical_density(h0).unwrap();
    let omega_b = params.omega_b().unwrap().get();
    let omega_c = params.omega_c().unwrap().get();
    let omega_r = params.omega_r().get();
    let omega_l = params.omega_lambda().get();

    let ledger = MatterComponents::from_density_parameters(
        MassDensity::from_kg_m3(rho_c.as_kg_m3()).unwrap(),
        omega_b,
        omega_c,
        omega_r,
        omega_l,
    )
    .unwrap();
    let budget = ledger.budget().unwrap();
    // Exact fraction conservation within ULP.
    assert!(budget.closure_residual().abs() <= 4.0 * f64::EPSILON);
    // Fractions reproduce the density parameters.
    let sum = omega_b + omega_c + omega_r + omega_l;
    for (f, w) in [
        (budget.baryon(), omega_b),
        (budget.cdm(), omega_c),
        (budget.radiation(), omega_r),
        (budget.dark_energy(), omega_l),
    ] {
        assert!((f - w / sum).abs() <= 8.0 * f64::EPSILON);
    }

    // Primordial composition conserves exactly and feeds the Saha relation.
    let comp = PrimordialComposition::reference_bbn();
    assert_eq!(comp.closure_residual(), 0.0);
    let rho_b = ledger.get(ComponentKind::Baryon);
    let (species, residual) = comp.species_mass_densities(rho_b).unwrap();
    assert!(residual.abs() <= 4.0 * f64::EPSILON * rho_b.as_kg_m3());
    assert!(species[0].as_kg_m3() > 0.0);

    // Saha equilibrium is well-defined on the baryon hydrogen density.
    let n_h = comp.hydrogen_number_density(rho_b).unwrap().as_m3();
    let x = saha_electron_fraction(n_h, Temperature::from_kelvin(3000.0).unwrap()).unwrap();
    assert!(x > 0.99);
}

#[test]
fn peebles_alpha_b_fudge_rate_sensitivity_band() {
    // The `alpha_b_fudge` diagnostic (RECFAST-style H fudge factor): raising it
    // from 1.0 to 1.125 increases case-B recombination rates by 12.5%, which
    // must (a) lower the freeze-out x_e by roughly 10% and (b) shift z_star by
    // well under one redshift unit — i.e. the freeze-out level is
    // rate-normalization sensitive while the visibility crossings are robust.
    let params = planck_box_params();
    let comp = PrimordialComposition::reference_bbn();
    let base =
        solve_recombination(&params, &comp, &PeeblesRecombinationOptions::default()).unwrap();
    let fudged = solve_recombination(
        &params,
        &comp,
        &PeeblesRecombinationOptions {
            alpha_b_fudge: 1.125,
            ..Default::default()
        },
    )
    .unwrap();
    let ratio = fudged.x_e_final / base.x_e_final;
    assert!(
        ratio > 0.75 && ratio < 0.97,
        "x_e(fudge)/x_e(base) = {ratio} (base={}, fudged={})",
        base.x_e_final,
        fudged.x_e_final
    );
    let dz = (fudged.z_star - base.z_star).abs();
    assert!(
        dz < 2.0,
        "z_star shift = {dz} (base={}, fudged={})",
        base.z_star,
        fudged.z_star
    );
}
