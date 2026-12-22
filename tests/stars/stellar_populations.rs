//! Phase 6 acceptance-gate tests for `cosmogenesis-stars`.
//!
//! Gate criteria (ROADMAP Phase 6): monotonic mass–lifetime scaling; mass
//! conservation (remnant + ejecta = initial mass); solar-mass calibration;
//! enrichment changes subsequent stellar metallicity `Z`; deterministic under
//! fixed seed.

use cosmogenesis_core::constants::NOMINAL_SOLAR_MASS_KG;
use cosmogenesis_stars::SOLAR_METALLICITY_Z;
use cosmogenesis_stars::formation::{
    FormationReadiness, GasReservoir, StarFormationParams, criteria_met, form_stars,
    free_fall_time_s, jeans_mass_kg,
};
use cosmogenesis_stars::imf::Imf;
use cosmogenesis_stars::population::StellarPopulation;
use cosmogenesis_stars::tracks::{
    SOLAR_TEFF_K, lifetime_ms_s, radius_rsun, remnant_mass_msun, zams_luminosity_lsun, zams_teff_k,
};
use cosmogenesis_stars::yields::{
    YieldChannel, channel_for, ejecta_composition_msun, type_ia_ejecta_msun,
};
use rand_chacha::{ChaCha20Rng, rand_core::SeedableRng};

fn rng(seed: u64) -> ChaCha20Rng {
    ChaCha20Rng::seed_from_u64(seed)
}

// ---------------------------------------------------------------------------
// Gate 1: monotonic mass–lifetime scaling
// ---------------------------------------------------------------------------
#[test]
fn p6a_mass_lifetime_scaling_is_monotonic() {
    // Strictly decreasing t_ms(M) at fixed Z over the validity domain.
    let mut prev = f64::INFINITY;
    for i in 0..=200 {
        let m = 0.1 * libm::pow(1000.0, i as f64 / 200.0); // log-spaced 0.1..100
        let t = lifetime_ms_s(m, SOLAR_METALLICITY_Z);
        assert!(t < prev, "t_ms not monotonic at M={m}: {t} vs {prev}");
        assert!(t.is_finite() && t > 0.0);
        prev = t;
    }
    // Metallicity dependence: higher Z -> shorter MS lifetime (opacity effect).
    let t_lowz = lifetime_ms_s(1.0, 0.001);
    let t_solar = lifetime_ms_s(1.0, SOLAR_METALLICITY_Z);
    let t_highz = lifetime_ms_s(1.0, 0.03);
    assert!(t_lowz > t_solar && t_solar > t_highz);
}

// ---------------------------------------------------------------------------
// Gate 2: mass conservation (remnant + ejecta = initial mass)
// ---------------------------------------------------------------------------
#[test]
fn p6b_mass_conservation_remnant_plus_ejecta() {
    for &(m, z) in &[
        (0.1, 0.0134),
        (0.5, 0.0134),
        (0.8, 0.0134),
        (1.0, 0.0134),
        (3.0, 0.0134),
        (7.9, 0.0134),
        (8.0, 0.02),
        (12.0, 0.02),
        (25.0, 0.02),
        (60.0, 0.001),
        (100.0, 0.02),
    ] {
        let remnant = remnant_mass_msun(m, z);
        let ejecta = ejecta_composition_msun(m, z);
        let ejecta_total: f64 = ejecta.iter().map(|(_, v)| v).sum();
        let total = remnant + ejecta_total;
        assert!(
            (total - m).abs() <= 1e-12 * m,
            "mass not conserved at M={m}: remnant {remnant} + ejecta {ejecta_total} != {m}"
        );
        assert!(
            remnant > 0.0 && remnant <= m + 1e-12,
            "remnant bounds at M={m}"
        );
        for (el, v) in ejecta {
            assert!(v >= 0.0, "negative ejecta of {el:?} at M={m}");
        }
    }
    // Type Ia: full Chandrasekhar-mass disruption is conserved within the event.
    let ia = type_ia_ejecta_msun();
    let ia_total: f64 = ia.iter().map(|(_, v)| v).sum();
    assert!(
        (ia_total - 1.4).abs() <= 1e-12,
        "Ia ejecta total {ia_total}"
    );
}

// ---------------------------------------------------------------------------
// Gate 3: solar-mass calibration
// ---------------------------------------------------------------------------
#[test]
fn p6c_solar_mass_calibration() {
    const GYR_S: f64 = 1.0e9 * 31_557_600.0;
    // t_ms(1 M⊙, Z⊙) = 10 Gyr exactly (construction anchor).
    let t = lifetime_ms_s(1.0, SOLAR_METALLICITY_Z);
    assert!((t - 10.0 * GYR_S).abs() <= 1e-12 * t);
    // L(1 M⊙) = 1 L⊙, T_eff(1) = 5772 K, R(1) = 1 R⊙ (Stefan–Boltzmann).
    let l = zams_luminosity_lsun(1.0);
    let teff = zams_teff_k(1.0);
    assert!((l - 1.0).abs() <= 1e-12);
    assert!((teff - SOLAR_TEFF_K).abs() <= 1e-12);
    assert!((radius_rsun(l, teff) - 1.0).abs() <= 1e-12);
    // External sanity anchor: 0.88 M⊙ ≈ 13.8 Gyr ≈ age of the Universe.
    let t088 = lifetime_ms_s(0.88, SOLAR_METALLICITY_Z) / GYR_S;
    assert!(
        (t088 - 13.8).abs() / 13.8 < 0.02,
        "0.88 M⊙ lifetime {t088} Gyr"
    );
}

// ---------------------------------------------------------------------------
// Gate 4: enrichment changes subsequent stellar metallicity Z
// ---------------------------------------------------------------------------
#[test]
fn p6d_enrichment_changes_subsequent_metallicity() {
    let mut reservoir = GasReservoir {
        mass_kg: 1.0e4 * NOMINAL_SOLAR_MASS_KG,
        metallicity_z: 0.0, // primordial
        temperature_k: 20.0,
        volume_m3: 1.0e51,
    };
    let params = StarFormationParams::default();
    let mut r = rng(42);

    // Generation 1: massive stars drawn from a fixed IMF stream.
    let mut gen1 = StellarPopulation::default();
    for (i, m) in [12.0, 20.0, 40.0, 3.0, 1.0].into_iter().enumerate() {
        gen1.stars.push(cosmogenesis_stars::population::Star::new(
            i as u64, m, 0.0, 0.0,
        ));
    }
    let z_before = reservoir.metallicity_z;
    assert_eq!(z_before, 0.0);

    // Evolve past the first massive deaths (60 Myr covers 40/20/12 M⊙).
    let report = gen1.return_deaths_to(&mut reservoir, 60.0e6 * 31_557_600.0);
    assert!(
        report.deaths >= 3,
        "massive stars must die first: {}",
        report.deaths
    );
    assert!(
        reservoir.metallicity_z > z_before,
        "enrichment must raise Z: {}",
        reservoir.metallicity_z
    );

    // Generation 2: forming at the new Z must produce stars with higher Z
    // than generation 1 (causal difference).
    let out = form_stars(&mut r, &reservoir, &params, 60.0e6 * 31_557_600.0, 100).unwrap();
    assert!(!out.population.stars.is_empty());
    for s in &out.population.stars {
        assert_eq!(
            s.metallicity_z, reservoir.metallicity_z,
            "gen-2 must inherit the enriched Z"
        );
        assert!(s.metallicity_z > z_before);
    }
}

// ---------------------------------------------------------------------------
// Gate 5: deterministic under fixed seed
// ---------------------------------------------------------------------------
#[test]
fn p6e_deterministic_under_fixed_seed() {
    let reservoir = GasReservoir {
        mass_kg: 5.0e3 * NOMINAL_SOLAR_MASS_KG,
        metallicity_z: 0.0134,
        temperature_k: 20.0,
        volume_m3: 1.0e51,
    };
    let params = StarFormationParams::default();
    let masses = |seed: u64| -> Vec<f64> {
        let mut r = rng(seed);
        let out = form_stars(&mut r, &reservoir, &params, 0.0, 0).unwrap();
        out.population
            .stars
            .iter()
            .map(|s| s.initial_mass_msun)
            .collect()
    };
    // Same seed -> bit-identical mass sequence.
    assert_eq!(masses(7), masses(7));
    assert_eq!(masses(7), masses(7));
    // Different seed -> different sequence (over the same budget).
    assert_ne!(masses(7), masses(8));
}

// ---------------------------------------------------------------------------
// Formation criteria: Jeans mass + density threshold
// ---------------------------------------------------------------------------
#[test]
fn p6f_star_formation_criteria_jeans_and_threshold() {
    let params = StarFormationParams::default();
    // Dense, Jeans-unstable reservoir qualifies.
    let ready = GasReservoir {
        mass_kg: 1.0e3 * NOMINAL_SOLAR_MASS_KG,
        metallicity_z: 0.01,
        temperature_k: 20.0,
        volume_m3: 1.0e50,
    };
    assert_eq!(criteria_met(&ready, &params), FormationReadiness::Ready);
    // Same mass, huge volume -> below density threshold.
    let diffuse = GasReservoir {
        volume_m3: 1.0e75,
        ..ready
    };
    assert_eq!(
        criteria_met(&diffuse, &params),
        FormationReadiness::BelowDensityThreshold
    );
    // Tiny mass in a small volume -> below Jeans/floor.
    let tiny = GasReservoir {
        mass_kg: 1.0e20,
        volume_m3: 1.0e36,
        ..ready
    };
    assert_eq!(
        criteria_met(&tiny, &params),
        FormationReadiness::BelowJeansMass
    );

    // Formula pins: Jeans mass scaling M_J ∝ T^(3/2) ρ^(−1/2); t_ff ∝ ρ^(−1/2).
    let m1 = jeans_mass_kg(100.0, 1.0e-18);
    let m2 = jeans_mass_kg(800.0, 1.0e-18);
    // M_J ∝ T^(3/2): temperature ratio 8 -> mass ratio 8^1.5 = 22.627.
    assert!(
        (m2 / m1 - 22.627416997969515).abs() < 1e-9,
        "Jeans T-scaling: {}",
        m2 / m1
    );
    let t1 = free_fall_time_s(1.0e-18);
    let t2 = free_fall_time_s(4.0e-18);
    assert!(
        (t1 / t2 - 2.0).abs() < 1e-9,
        "free-fall scaling: {}",
        t1 / t2
    );

    // Non-forming reservoir produces an empty population (no error).
    let mut r = rng(1);
    let out = form_stars(&mut r, &diffuse, &params, 0.0, 0).unwrap();
    assert!(out.population.stars.is_empty());
    assert_eq!(out.consumed_mass_kg, 0.0);
}

// ---------------------------------------------------------------------------
// IMF pins: slopes, continuity, quantile round-trip, channel boundaries
// ---------------------------------------------------------------------------
#[test]
fn p6g_imf_pdf_continuity_slopes_and_quantile() {
    let imf = Imf::with_bounds(cosmogenesis_stars::imf::ImfKind::Kroupa2001, 0.01, 100.0).unwrap();
    // Continuity of ξ at the breaks (k_i fixed by continuity with k₂ = 1).
    let eps = 1e-9;
    for &b in &[0.08, 0.5] {
        let left = imf.xi(b * (1.0 - eps));
        let right = imf.xi(b * (1.0 + eps));
        assert!(
            (left - right).abs() / left < 1e-6,
            "xi discontinuous at {b}: {left} vs {right}"
        );
    }
    // Local log-slopes match 0.3 / 1.3 / 2.3.
    for &(m, alpha) in &[(0.05, 0.3), (0.2, 1.3), (2.0, 2.3)] {
        let h = 1e-6;
        let slope = -(libm::log(imf.xi(m * (1.0 + h))) - libm::log(imf.xi(m * (1.0 - h))))
            / (libm::log(1.0 + h) - libm::log(1.0 - h));
        assert!(
            (slope - alpha).abs() < 1e-4,
            "slope at {m}: {slope} vs {alpha}"
        );
    }
    // CDF/quantile round-trip.
    for &x in &[0.0, 0.1, 0.5, 0.9, 1.0] {
        let m = imf.quantile(x);
        assert!((imf.cdf(m) - x).abs() < 1e-8, "quantile round-trip at {x}");
    }
    assert!((imf.cdf(imf.m_min_msun()) - 0.0).abs() < 1e-12);
    assert!((imf.cdf(imf.m_max_msun()) - 1.0).abs() < 1e-12);
    // Mean mass of the Kroupa 0.08..100 IMF is a low value (most stars dim).
    let mean = imf.mean_mass_msun();
    assert!(
        (0.15..0.5).contains(&mean),
        "Kroupa mean mass out of expected band: {mean}"
    );

    // Yield channel boundaries.
    assert_eq!(channel_for(7.99), YieldChannel::Agb);
    assert_eq!(channel_for(8.0), YieldChannel::CoreCollapse);
    assert_eq!(channel_for(120.0), YieldChannel::CoreCollapse);
}

// ---------------------------------------------------------------------------
// Population accounting: reservoir + remnants + living = conserved
// ---------------------------------------------------------------------------
#[test]
fn p6h_population_accounting_conserves_total_mass() {
    let mut reservoir = GasReservoir {
        mass_kg: 2.0e3 * NOMINAL_SOLAR_MASS_KG,
        metallicity_z: 0.01,
        temperature_k: 20.0,
        volume_m3: 1.0e51,
    };
    let params = StarFormationParams::default();
    let initial_total = reservoir.mass_kg;
    let mut r = rng(2024);
    let mut pop = StellarPopulation::default();
    let mut formed_kg = 0.0;
    for batch in 0..3 {
        let out = form_stars(&mut r, &reservoir, &params, 0.0, (batch * 1000) as u64).unwrap();
        formed_kg += out.consumed_mass_kg;
        reservoir.mass_kg -= out.consumed_mass_kg;
        pop.stars.extend(out.population.stars);
    }
    assert!(!pop.stars.is_empty());
    // Return everything: 1e6 Gyr outlives even 0.1 M⊙ (t_ms ≈ 3.3e3 Gyr).
    let report = pop.return_deaths_to(&mut reservoir, 1.0e15 * 31_557_600.0);
    assert_eq!(report.deaths, pop.stars.len());
    // Conservation: initial reservoir == final reservoir + remnants.
    let final_total = reservoir.mass_kg + pop.remnant_mass_kg();
    assert!(
        (final_total - initial_total).abs() <= 1e-9 * initial_total,
        "mass budget drifted: initial {initial_total}, final {final_total}"
    );
    // And formed mass left the reservoir exactly once.
    assert!(
        (report.returned_mass_kg + pop.remnant_mass_kg() - formed_kg).abs() <= 1e-6 * formed_kg
    );
}

// ---------------------------------------------------------------------------
// Audit/Research pass: hard-cap, CO Ia ejecta, Type Ia DTD, optimal sampling
// ---------------------------------------------------------------------------
#[test]
fn p6i_formation_never_overspends_reservoir() {
    // Reservoir just above the Jeans mass: the strict budget cap must keep
    // the residual gas at or above one Jeans mass for every seed (audit fix:
    // budget overshoot used to eat into the Jeans reserve / reservoir).
    let density = 4.0e-18; // kg m^-3
    let m_jeans = jeans_mass_kg(20.0, density);
    let reservoir = GasReservoir {
        mass_kg: 1.2 * m_jeans,
        metallicity_z: 0.01,
        temperature_k: 20.0,
        volume_m3: 1.2 * m_jeans / density,
    };
    let params = StarFormationParams::default();
    assert_eq!(criteria_met(&reservoir, &params), FormationReadiness::Ready);
    for seed in 0..50u64 {
        let mut r = rng(seed);
        let out = form_stars(&mut r, &reservoir, &params, 0.0, 0).unwrap();
        assert!(
            out.consumed_mass_kg <= reservoir.mass_kg + 1e-9 * reservoir.mass_kg,
            "seed {seed}: consumed {} > reservoir {}",
            out.consumed_mass_kg,
            reservoir.mass_kg
        );
        let residual = reservoir.mass_kg - out.consumed_mass_kg;
        assert!(
            residual >= m_jeans * (1.0 - 1e-12),
            "seed {seed}: residual {residual} dipped below one Jeans mass {m_jeans}"
        );
    }
}

#[test]
fn p6j_type_ia_ejecta_is_hydrogen_free_co_disruption() {
    // A disrupted CO white dwarf contains no H/He (audit bug: remainder was
    // bookkept as H/He for all channels).
    let ia = type_ia_ejecta_msun();
    for (el, m) in ia {
        assert!(m >= 0.0);
        if matches!(
            el,
            cosmogenesis_stars::yields::Element::H | cosmogenesis_stars::yields::Element::He
        ) {
            assert_eq!(m, 0.0, "Ia ejecta must be H/He-free, got {m} of {el:?}");
        }
    }
    let total: f64 = ia.iter().map(|(_, v)| v).sum();
    assert!((total - 1.4).abs() <= 1e-12);
}

#[test]
fn p6k_type_ia_dtd_matches_maoz_graur_2017() {
    use cosmogenesis_stars::yields::{
        TYPE_IA_DTD_MAX_DELAY_S, TYPE_IA_DTD_MIN_DELAY_S, expected_ia_count, type_ia_dtd_rate_per_s,
    };
    const YEAR: f64 = 31_557_600.0;
    // Zero outside [40 Myr, 13.7 Gyr].
    // Probe just outside the window (±1e-9 relative; +1.0 s is below the
    // f64 ULP at 4.3e17 s and would not actually leave the interval).
    assert_eq!(
        type_ia_dtd_rate_per_s(TYPE_IA_DTD_MIN_DELAY_S * (1.0 - 1.0e-9)),
        0.0
    );
    assert_eq!(
        type_ia_dtd_rate_per_s(TYPE_IA_DTD_MAX_DELAY_S * (1.0 + 1.0e-9)),
        0.0
    );
    // Hubble-integrated efficiency: exactly 1.3e-3 per formed M⊙.
    let n = expected_ia_count(1.0, -100.0 * YEAR, TYPE_IA_DTD_MAX_DELAY_S * (1.0 + 1.0e-9));
    assert!(
        (n - 1.3e-3).abs() <= 1e-12,
        "integrated Ia efficiency {n} != 1.3e-3"
    );
    // A 1e10 M⊙ burst produces ~1.3e7 SNe Ia over a Hubble time.
    let big = expected_ia_count(1.0e10, -1.0, TYPE_IA_DTD_MAX_DELAY_S);
    assert!((big / 1.3e7 - 1.0).abs() < 1e-6, "{big}");
    // Monotone accumulation in time and t^-1.1 shape pin at 1 Gyr vs 10 Gyr.
    let t1 = expected_ia_count(1.0, -0.5e9 * YEAR, 0.5e9 * YEAR); // delay 1 Gyr
    let t2 = expected_ia_count(1.0, -9.5e9 * YEAR, 0.5e9 * YEAR); // delay 10 Gyr
    assert!(t2 > t1);
    let r1 = type_ia_dtd_rate_per_s(1.0e9 * YEAR);
    let r10 = type_ia_dtd_rate_per_s(10.0e9 * YEAR);
    let ratio = r1 / r10;
    assert!(
        (ratio - libm::pow(10.0, 1.1)).abs() < 1e-9,
        "DTD slope pin: ratio {ratio} vs 10^1.1"
    );
}

#[test]
fn p6l_optimal_sampling_closes_mass_and_tracks_mmax_mecl() {
    use cosmogenesis_stars::imf::Imf;
    let imf = Imf::kroupa_2001();
    // Deterministic (pure function) and mass-closing.
    for &m_tot in &[10.0, 100.0, 1.0e3, 1.0e4] {
        let a = imf.sample_optimal_msun(m_tot);
        let b = imf.sample_optimal_msun(m_tot);
        assert_eq!(a, b);
        let sum: f64 = a.iter().sum();
        assert!(
            (sum - m_tot).abs() <= 1e-9 * m_tot,
            "mass closure at {m_tot}: {sum}"
        );
        assert!(
            a.iter()
                .all(|m| *m >= imf.m_min_msun() * 0.5 && *m <= imf.m_max_msun() * 1.5)
        );
    }
    // m_max–M_ecl behavior: a 100 M⊙ clump must not produce a 60+ M⊙ star;
    // a 1e4 M⊙ clump must produce one (>50 M⊙).
    let top = |m_tot: f64| -> f64 {
        imf.sample_optimal_msun(m_tot)
            .into_iter()
            .fold(0.0f64, f64::max)
    };
    assert!(top(100.0) < 40.0, "100 M⊙ clump drew {}", top(100.0));
    assert!(top(1.0e4) > 50.0, "1e4 M⊙ clump top was {}", top(1.0e4));
    // Empty input -> empty list.
    assert!(imf.sample_optimal_msun(0.0).is_empty());
}

#[test]
fn p6m_remnant_boundaries_depend_on_metallicity() {
    // Belczynski-anchored boundaries: at solar Z a 7.6 M⊙ star leaves a WD,
    // at 0.01 Z_sun the same star leaves a NS (weaker winds -> higher core).
    use cosmogenesis_stars::tracks::{
        RemnantKind, min_bh_progenitor_msun, min_ns_progenitor_msun, remnant_kind,
        remnant_mass_msun,
    };
    assert!(min_ns_progenitor_msun(0.02) > min_ns_progenitor_msun(0.0002));
    assert!(min_bh_progenitor_msun(0.02) > min_bh_progenitor_msun(0.0002));
    assert_eq!(remnant_kind(7.6, 0.02), RemnantKind::WhiteDwarf);
    assert_eq!(remnant_kind(7.6, 0.0002), RemnantKind::NeutronStar);
    assert_eq!(remnant_kind(19.0, 0.02), RemnantKind::NeutronStar);
    assert_eq!(remnant_kind(19.0, 0.0002), RemnantKind::BlackHole);
    // Wind scaling: lower-Z black holes are heavier (60 M⊙ progenitor).
    let bh_solar = remnant_mass_msun(60.0, 0.02);
    let bh_poor = remnant_mass_msun(60.0, 0.0002);
    assert!(bh_poor > bh_solar, "{bh_poor} vs {bh_solar}");
    assert!(bh_solar > 15.0 && bh_solar < 30.0);
}

#[test]
fn p6n_ia_event_delays_are_deterministic_and_dtd_shaped() {
    use cosmogenesis_stars::yields::{
        TYPE_IA_DTD_MAX_DELAY_S, TYPE_IA_DTD_MIN_DELAY_S, TYPE_IA_EFFICIENCY_PER_MSUN_CLUSTER,
        ia_event_delays_s, ia_event_delays_with_efficiency_s,
    };
    // 2e6 M⊙ population -> 2600 field SNe Ia (1.3e-3/M⊙), deterministic.
    let d1 = ia_event_delays_s(2.0e6);
    let d2 = ia_event_delays_s(2.0e6);
    assert_eq!(d1, d2);
    assert_eq!(d1.len(), 2600);
    // Sorted delays inside the DTD window.
    assert!(d1.windows(2).all(|w| w[0] < w[1]));
    assert!(d1[0] >= TYPE_IA_DTD_MIN_DELAY_S);
    assert!(*d1.last().unwrap() <= TYPE_IA_DTD_MAX_DELAY_S);
    // t^-1.1 shape: the [40 Myr, 0.5 Gyr] window holds more events than the
    // much wider [5, 13.7 Gyr] window (rate falls as t^-1.1).
    let early = d1.iter().filter(|&&t| t < 0.5e9 * 31_557_600.0).count();
    let late = d1.iter().filter(|&&t| t > 5.0e9 * 31_557_600.0).count();
    assert!(early > late, "early {early} vs late {late}");
    // Cluster efficiency scales the count.
    let dc = ia_event_delays_with_efficiency_s(2.0e6, TYPE_IA_EFFICIENCY_PER_MSUN_CLUSTER);
    assert_eq!(dc.len(), 10800);
    // Tiny populations round to few events.
    assert!(ia_event_delays_s(100.0).len() <= 1);
}
