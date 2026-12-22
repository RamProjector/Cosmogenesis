//! Phase 4 — Slice 4C validation tests for `cosmogenesis-structure`
//! (Friends-of-Friends halo finder, periodic unwrapping, gravitational binding,
//! determinism, and catalog integrity).

use std::{collections::BTreeMap, path::PathBuf};

use cosmogenesis_core::{
    CoordinateFrame, CosmicTime, HubbleRate, InitialConditionClass, Mass, MatterKind, ModelKind,
    ParticleId, ScaleFactor, StepCount, Vec3,
    constants::{GRAVITATIONAL_CONSTANT_SI, MEGAPARSEC_M, NOMINAL_SOLAR_MASS_KG},
};
use cosmogenesis_cosmology::CosmologyParams;
use cosmogenesis_initial_conditions::generate_initial_conditions;
use cosmogenesis_storage::{
    ParticleSetV1, RngStateV1, SnapshotEnvelopeV1, SnapshotMetadataV1, SnapshotPayloadV1,
    SnapshotStateV1, VelocityConventionV1, WritePolicy, load_and_validate_config,
};
use cosmogenesis_structure::{
    FofParams, StructureError, find_halos_in_snapshot, load_halo_catalog,
};

fn make_snapshot(
    frame: CoordinateFrame,
    box_size_m: Option<f64>,
    a: f64,
    vel_conv: VelocityConventionV1,
    cosmology: CosmologyParams,
    particles: ParticleSetV1,
) -> SnapshotEnvelopeV1 {
    let payload = SnapshotPayloadV1 {
        metadata: SnapshotMetadataV1 {
            subgrid_states: Vec::new(),
            subgrid_pending_s_bits: Vec::new(),
            universe_name: "fof_test".to_owned(),
            config_sha256: "0".repeat(64),
            initial_condition_class: InitialConditionClass::AnalyticBenchmark,
            model_kinds: BTreeMap::from([("gravity".to_owned(), ModelKind::Dynamical)]),
            notes: None,
        },
        cosmology,
        state: SnapshotStateV1 {
            step: StepCount::new(0),
            cosmic_time: Some(CosmicTime::from_seconds(1.0e17).unwrap()),
            scale_factor: ScaleFactor::new(a).unwrap(),
            coordinate_frame: frame,
            box_size_m,
            velocity_convention: vel_conv,
            code_units_si: None,
            softening_breach_active: false,
            softening_breach_steps: 0,
        },
        rng: RngStateV1::chacha20([0u8; 32], 0, 0, Some(0)),
        particles,
        events_state: Vec::new(),
    };
    SnapshotEnvelopeV1::seal(payload).unwrap()
}

fn eds_cosmo() -> CosmologyParams {
    CosmologyParams::einstein_de_sitter(HubbleRate::from_km_s_mpc(70.0).unwrap()).unwrap()
}

fn wrap(x: f64, l: f64) -> f64 {
    x.rem_euclid(l)
}

#[test]
fn s1_periodic_boundary_wrapping_filters_and_catalog_roundtrip() {
    let l_mpc = 100.0;
    let box_l = l_mpc * MEGAPARSEC_M;
    let m_part = 1.0e12 * NOMINAL_SOLAR_MASS_KG;

    let mut ids = Vec::new();
    let mut masses = Vec::new();
    let mut pos = Vec::new();
    let mut vel = Vec::new();
    let mut kinds = Vec::new();
    let mut next_id = 0u64;

    // Cluster A (12 particles, bound): straddles the (0, 0, 0) periodic corner!
    let center_a = [
        0.05 * MEGAPARSEC_M,
        -0.04 * MEGAPARSEC_M,
        0.02 * MEGAPARSEC_M,
    ];
    let v_bulk_a = [1.2e5, -0.8e5, 0.5e5];
    for ix in 0..3 {
        for iy in 0..2 {
            for iz in 0..2 {
                let ox = (ix as f64 - 1.0) * 0.12 * MEGAPARSEC_M;
                let oy = (iy as f64 - 0.5) * 0.12 * MEGAPARSEC_M;
                let oz = (iz as f64 - 0.5) * 0.12 * MEGAPARSEC_M;
                ids.push(ParticleId::new(next_id));
                next_id += 1;
                masses.push(Mass::from_kg(m_part).unwrap());
                pos.push(
                    Vec3::try_new(
                        wrap(center_a[0] + ox, box_l),
                        wrap(center_a[1] + oy, box_l),
                        wrap(center_a[2] + oz, box_l),
                    )
                    .unwrap(),
                );
                // Small thermal velocity so K << |U| (strongly bound).
                vel.push(
                    Vec3::try_new(
                        v_bulk_a[0] + 10.0 * (ix as f64 - 1.0),
                        v_bulk_a[1],
                        v_bulk_a[2],
                    )
                    .unwrap(),
                );
                kinds.push(MatterKind::CombinedMatter);
            }
        }
    }

    // Cluster B (8 particles, unbound due to huge peculiar velocities): near box center.
    let center_b = [
        50.0 * MEGAPARSEC_M,
        50.0 * MEGAPARSEC_M,
        50.0 * MEGAPARSEC_M,
    ];
    for ix in 0..2 {
        for iy in 0..2 {
            for iz in 0..2 {
                let s = if (ix + iy + iz) % 2 == 0 { 1.0 } else { -1.0 };
                ids.push(ParticleId::new(next_id));
                next_id += 1;
                masses.push(Mass::from_kg(m_part).unwrap());
                pos.push(
                    Vec3::try_new(
                        center_b[0] + (ix as f64 - 0.5) * 0.1 * MEGAPARSEC_M,
                        center_b[1] + (iy as f64 - 0.5) * 0.1 * MEGAPARSEC_M,
                        center_b[2] + (iz as f64 - 0.5) * 0.1 * MEGAPARSEC_M,
                    )
                    .unwrap(),
                );
                // 5,000 km/s dispersion >> escape velocity (~300 km/s) -> unbound!
                vel.push(Vec3::try_new(s * 5.0e6, -s * 5.0e6, s * 5.0e6).unwrap());
                kinds.push(MatterKind::CombinedMatter);
            }
        }
    }

    // 44 isolated background particles on a coarse far-apart 4x4x4 grid (excluding near A and B) + 2 test particles inside A.
    let mut bg = 0usize;
    for ix in 1..4 {
        for iy in 1..4 {
            for iz in 1..4 {
                if ix == 2 && iy == 2 && iz == 2 {
                    continue;
                }
                ids.push(ParticleId::new(next_id));
                next_id += 1;
                masses.push(Mass::from_kg(m_part).unwrap());
                pos.push(
                    Vec3::try_new(
                        (ix as f64) * 25.0 * MEGAPARSEC_M,
                        (iy as f64) * 25.0 * MEGAPARSEC_M,
                        (iz as f64) * 25.0 * MEGAPARSEC_M,
                    )
                    .unwrap(),
                );
                vel.push(Vec3::ZERO);
                kinds.push(MatterKind::CombinedMatter);
                bg += 1;
            }
        }
    }
    assert_eq!(bg, 26);

    // Zero-mass test particles right on top of Cluster A must be excluded from active FoF count/mass.
    for _ in 0..2 {
        ids.push(ParticleId::new(next_id));
        next_id += 1;
        masses.push(Mass::from_kg(0.0).unwrap());
        pos.push(
            Vec3::try_new(
                wrap(center_a[0], box_l),
                wrap(center_a[1], box_l),
                wrap(center_a[2], box_l),
            )
            .unwrap(),
        );
        vel.push(Vec3::ZERO);
        kinds.push(MatterKind::TestParticle);
    }

    let pset = ParticleSetV1::new(ids, masses, pos, vel, kinds, Some(box_l)).unwrap();
    let snap = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        1.0,
        VelocityConventionV1::Peculiar,
        eds_cosmo(),
        pset,
    );

    let params = FofParams {
        linking_length_b: 0.2,
        min_particles: 6,
        softening_m: 1.0e-3 * MEGAPARSEC_M,
        ..FofParams::default()
    };
    let cat = find_halos_in_snapshot(&snap, &params).unwrap();
    assert_eq!(cat.payload.total_particles, 12 + 8 + 26 + 2);
    assert_eq!(cat.payload.active_particles, 12 + 8 + 26);
    assert_eq!(cat.payload.halos.len(), 2);
    assert_eq!(cat.payload.bound_halo_count, 1);

    // Halo 0 must be Cluster A (12 particles > 8).
    let h0 = &cat.payload.halos[0];
    assert_eq!(h0.id.get(), 0);
    assert_eq!(h0.particle_count, 12);
    assert!((h0.mass_kg - 12.0 * m_part).abs() / (12.0 * m_part) < 1.0e-14);
    assert!(!h0.wraps_box);
    assert_eq!(h0.is_bound, Some(true));
    assert!(h0.total_energy_j.unwrap() < 0.0);
    let cm0 = h0.center_of_mass_m.to_array();
    let exp_cm0 = [
        wrap(center_a[0], box_l),
        wrap(center_a[1], box_l),
        wrap(center_a[2], box_l),
    ];
    for ax in 0..3 {
        let mut d = cm0[ax] - exp_cm0[ax];
        if d > 0.5 * box_l {
            d -= box_l;
        } else if d < -0.5 * box_l {
            d += box_l;
        }
        assert!(d.abs() < 1.0e-10 * MEGAPARSEC_M, "ax={ax} d={d}");
    }
    let vc0 = h0.bulk_peculiar_velocity_m_s.to_array();
    for ax in 0..3 {
        assert!((vc0[ax] - v_bulk_a[ax]).abs() < 1.0e-9);
    }
    assert!(h0.virial_radius_proxy_proper_m.unwrap() > 0.0);
    assert_eq!(h0.member_ids.as_ref().unwrap().len(), 12);

    // Halo 1 must be Cluster B (8 particles, unbound).
    let h1 = &cat.payload.halos[1];
    assert_eq!(h1.id.get(), 1);
    assert_eq!(h1.particle_count, 8);
    assert_eq!(h1.is_bound, Some(false));
    assert!(h1.total_energy_j.unwrap() > 0.0);

    // `bound_only = true` filters out Cluster B while preserving pre-filter count = 2.
    let mut bp = params.clone();
    bp.bound_only = true;
    let bcat = find_halos_in_snapshot(&snap, &bp).unwrap();
    assert_eq!(bcat.payload.total_fof_groups_before_bound_filter, 2);
    assert_eq!(bcat.payload.halos.len(), 1);
    assert_eq!(bcat.payload.halos[0].particle_count, 12);

    // `min_particles = 10` and `min_mass_kg = 10 * m_part` each keep only Cluster A.
    let mut mp = params.clone();
    mp.min_particles = 10;
    assert_eq!(
        find_halos_in_snapshot(&snap, &mp)
            .unwrap()
            .payload
            .halos
            .len(),
        1
    );
    let mut mm = params.clone();
    mm.min_mass_kg = 10.0 * m_part;
    assert_eq!(
        find_halos_in_snapshot(&snap, &mm)
            .unwrap()
            .payload
            .halos
            .len(),
        1
    );

    // Atomic save, verified load, and tamper rejection.
    let dir = std::env::temp_dir().join(format!("cg-fof-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("halos.json");
    cat.save_atomic(&path, WritePolicy::CreateNew, true)
        .unwrap();
    let reloaded = load_halo_catalog(&path).unwrap();
    assert_eq!(cat, reloaded);
    let mut raw = std::fs::read_to_string(&path).unwrap();
    raw = raw.replacen("\"particle_count\": 12", "\"particle_count\": 13", 1);
    std::fs::write(&path, raw).unwrap();
    assert!(matches!(
        load_halo_catalog(&path),
        Err(StructureError::ChecksumMismatch { .. })
    ));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn s2_virial_pair_exact_and_hubble_flow_unbinding() {
    // Two equal masses separated by r on circular orbit (isolated): v_rel = sqrt(G M / r),
    // each at ±v_rel/2 -> K = 2 * 0.5 * m * (G*2m/(4r)) = G m^2 / (2r), U = -G m^2 / r -> 2K/|U| = 1.
    let m = 1.0e12 * NOMINAL_SOLAR_MASS_KG;
    let r = 0.5 * MEGAPARSEC_M;
    let v_each = 0.5 * (GRAVITATIONAL_CONSTANT_SI * 2.0 * m / r).sqrt();
    let pset_iso = ParticleSetV1::new(
        vec![ParticleId::new(0), ParticleId::new(1)],
        vec![Mass::from_kg(m).unwrap(), Mass::from_kg(m).unwrap()],
        vec![
            Vec3::try_new(-0.5 * r, 0.0, 0.0).unwrap(),
            Vec3::try_new(0.5 * r, 0.0, 0.0).unwrap(),
        ],
        vec![
            Vec3::try_new(0.0, -v_each, 0.0).unwrap(),
            Vec3::try_new(0.0, v_each, 0.0).unwrap(),
        ],
        vec![MatterKind::CombinedMatter, MatterKind::CombinedMatter],
        None,
    )
    .unwrap();
    let snap_iso = make_snapshot(
        CoordinateFrame::IsolatedCartesian,
        None,
        1.0,
        VelocityConventionV1::Proper,
        eds_cosmo(),
        pset_iso,
    );
    let p_iso = FofParams {
        explicit_linking_length_m: Some(2.0 * r),
        min_particles: 2,
        ..FofParams::default()
    };
    let cat_iso = find_halos_in_snapshot(&snap_iso, &p_iso).unwrap();
    let h = &cat_iso.payload.halos[0];
    let u_exp = -GRAVITATIONAL_CONSTANT_SI * m * m / r;
    assert!((h.potential_energy_j.unwrap() - u_exp).abs() / u_exp.abs() < 1.0e-14);
    assert!((h.virial_ratio.unwrap() - 1.0).abs() < 1.0e-14);
    assert_eq!(h.is_bound, Some(true));
    assert_eq!(h.virial_radius_proxy_proper_m, None);

    // Comoving pair with v_pec = 0 at z = 9 (a = 0.1) in EdS (H(0.1) = 70 * 10^1.5 ≈ 2213.6 km/s/Mpc):
    // Huge Hubble flow across r_phys = 0.5 Mpc (u = H r ≈ 553 km/s each) makes a light pair UNBOUND.
    let a = 0.1;
    let r_com = r / a;
    let m_light = 1.0e10 * NOMINAL_SOLAR_MASS_KG;
    let box_l = 100.0 * MEGAPARSEC_M;
    let pset_com = ParticleSetV1::new(
        vec![ParticleId::new(0), ParticleId::new(1)],
        vec![
            Mass::from_kg(m_light).unwrap(),
            Mass::from_kg(m_light).unwrap(),
        ],
        vec![
            Vec3::try_new(
                10.0 * MEGAPARSEC_M,
                10.0 * MEGAPARSEC_M,
                10.0 * MEGAPARSEC_M,
            )
            .unwrap(),
            Vec3::try_new(
                10.0 * MEGAPARSEC_M + r_com,
                10.0 * MEGAPARSEC_M,
                10.0 * MEGAPARSEC_M,
            )
            .unwrap(),
        ],
        vec![Vec3::ZERO, Vec3::ZERO],
        vec![MatterKind::CombinedMatter, MatterKind::CombinedMatter],
        Some(box_l),
    )
    .unwrap();
    let snap_com = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        a,
        VelocityConventionV1::CanonicalComoving,
        eds_cosmo(),
        pset_com,
    );
    let p_com = FofParams {
        explicit_linking_length_m: Some(2.0 * r_com),
        min_particles: 2,
        ..FofParams::default()
    };
    let cat_com = find_halos_in_snapshot(&snap_com, &p_com).unwrap();
    let hc = &cat_com.payload.halos[0];
    assert_eq!(hc.velocity_dispersion_3d_m_s, 0.0);
    assert!(
        hc.kinetic_energy_j > 0.0,
        "Hubble flow must contribute K > 0"
    );
    assert_eq!(hc.is_bound, Some(false));
}

#[test]
fn s3_canonical_vs_peculiar_velocity_equivalence_and_determinism() {
    let a = 0.25;
    let box_l = 50.0 * MEGAPARSEC_M;
    let m = 5.0e11 * NOMINAL_SOLAR_MASS_KG;
    let v_pec = [
        [2.0e4, -1.0e4, 0.5e4],
        [-1.0e4, 3.0e4, -2.0e4],
        [0.0, -2.0e4, 1.5e4],
        [-1.0e4, 0.0, 0.0],
    ];
    let pos: Vec<Vec3> = (0..4)
        .map(|i| {
            Vec3::try_new(
                (10.0 + 0.05 * i as f64) * MEGAPARSEC_M,
                10.0 * MEGAPARSEC_M,
                10.0 * MEGAPARSEC_M,
            )
            .unwrap()
        })
        .collect();
    let ids: Vec<ParticleId> = (0..4).map(ParticleId::new).collect();
    let masses = vec![Mass::from_kg(m).unwrap(); 4];
    let kinds = vec![MatterKind::CombinedMatter; 4];

    let snap_pec = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        a,
        VelocityConventionV1::Peculiar,
        eds_cosmo(),
        ParticleSetV1::new(
            ids.clone(),
            masses.clone(),
            pos.clone(),
            v_pec
                .iter()
                .map(|v| Vec3::try_new(v[0], v[1], v[2]).unwrap())
                .collect(),
            kinds.clone(),
            Some(box_l),
        )
        .unwrap(),
    );
    // a = 0.25 is an exact power of 2, so p_can = a * v_pec is 0-ULP exact!
    let snap_can = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        a,
        VelocityConventionV1::CanonicalComoving,
        eds_cosmo(),
        ParticleSetV1::new(
            ids,
            masses,
            pos,
            v_pec
                .iter()
                .map(|v| Vec3::try_new(a * v[0], a * v[1], a * v[2]).unwrap())
                .collect(),
            kinds,
            Some(box_l),
        )
        .unwrap(),
    );
    let params = FofParams {
        linking_length_b: 0.2,
        min_particles: 4,
        ..FofParams::default()
    };
    let c1 = find_halos_in_snapshot(&snap_pec, &params).unwrap();
    let c2 = find_halos_in_snapshot(&snap_can, &params).unwrap();
    let c1_repeat = find_halos_in_snapshot(&snap_pec, &params).unwrap();
    assert_eq!(c1.catalog_sha256, c1_repeat.catalog_sha256);
    assert_eq!(c1.payload.halos, c2.payload.halos);
}

#[test]
fn s4_uniform_lattice_percolation_and_stage_b_linear_box_zero_halos() {
    // Uniform 8^3 lattice: nearest neighbor spacing = d_bar.
    let n = 8usize;
    let box_l = 80.0 * MEGAPARSEC_M;
    let dq = box_l / (n as f64);
    let m = 1.0e12 * NOMINAL_SOLAR_MASS_KG;
    let mut ids = Vec::with_capacity(n * n * n);
    let mut pos = Vec::with_capacity(n * n * n);
    let mut id = 0u64;
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                ids.push(ParticleId::new(id));
                id += 1;
                pos.push(
                    Vec3::try_new(
                        (ix as f64 + 0.5) * dq,
                        (iy as f64 + 0.5) * dq,
                        (iz as f64 + 0.5) * dq,
                    )
                    .unwrap(),
                );
            }
        }
    }
    let pset = ParticleSetV1::new(
        ids,
        vec![Mass::from_kg(m).unwrap(); n * n * n],
        pos,
        vec![Vec3::ZERO; n * n * n],
        vec![MatterKind::CombinedMatter; n * n * n],
        Some(box_l),
    )
    .unwrap();
    let snap = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        1.0,
        VelocityConventionV1::Peculiar,
        eds_cosmo(),
        pset,
    );
    // b = 0.2 and b = 0.99 must detect 0 halos.
    for &b in &[0.2, 0.99] {
        let p = FofParams {
            linking_length_b: b,
            min_particles: 2,
            ..FofParams::default()
        };
        assert_eq!(
            find_halos_in_snapshot(&snap, &p)
                .unwrap()
                .payload
                .halos
                .len(),
            0
        );
    }
    // b = 1.01 links the entire 8^3 torus into 1 percolating group with wraps_box = true!
    let p_perc = FofParams {
        linking_length_b: 1.01,
        min_particles: 2,
        binding_exact_limit: 100, // Also verifies exact binding cap yields None.
        ..FofParams::default()
    };
    let cp = find_halos_in_snapshot(&snap, &p_perc).unwrap();
    assert_eq!(cp.payload.halos.len(), 1);
    assert_eq!(cp.payload.halos[0].particle_count, 512);
    assert!(cp.payload.halos[0].wraps_box);
    assert_eq!(cp.payload.halos[0].is_bound, None);
    assert_eq!(cp.payload.unassessed_binding_count, 1);

    // Stage B Planck 2018 box at z = 50 (linear regime, max_disp = 0.096 dq) must yield 0 halos at b = 0.2.
    let cfg_path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../configs/planck_lcdm_box.toml");
    let cfg = load_and_validate_config(&cfg_path).unwrap();
    let init = generate_initial_conditions(&cfg).unwrap();
    let c_lin = find_halos_in_snapshot(&init.snapshot, &FofParams::default()).unwrap();
    assert_eq!(c_lin.payload.halos.len(), 0);
}

#[test]
fn s5_parameter_validation_guards() {
    let base = FofParams::default();
    let bad_cases = [
        FofParams {
            linking_length_b: 0.0,
            ..base.clone()
        },
        FofParams {
            linking_length_b: -0.2,
            ..base.clone()
        },
        FofParams {
            linking_length_b: 10.0,
            ..base.clone()
        },
        FofParams {
            min_particles: 1,
            ..base.clone()
        },
        FofParams {
            min_mass_kg: -1.0,
            ..base.clone()
        },
        FofParams {
            virial_overdensity: 0.0,
            ..base.clone()
        },
        FofParams {
            softening_m: -1.0,
            ..base.clone()
        },
        FofParams {
            explicit_linking_length_m: Some(0.0),
            ..base.clone()
        },
    ];
    for p in bad_cases {
        assert!(matches!(
            p.validate(),
            Err(StructureError::InvalidParameters(_))
        ));
    }
    // Isolated snapshot without explicit_linking_length_m must be rejected.
    let snap_iso = make_snapshot(
        CoordinateFrame::IsolatedCartesian,
        None,
        1.0,
        VelocityConventionV1::Proper,
        eds_cosmo(),
        ParticleSetV1::empty(),
    );
    assert!(matches!(
        find_halos_in_snapshot(&snap_iso, &base),
        Err(StructureError::InvalidParameters(_))
    ));
}

/// Independent brute-force O(N^2) FoF reference returning sorted vectors of member `ParticleId`s.
fn bruteforce_fof_groups(
    snap: &SnapshotEnvelopeV1,
    l_link: f64,
    min_particles: usize,
) -> Vec<Vec<u64>> {
    let box_l = snap.payload.state.box_size_m;
    let pset = &snap.payload.particles;
    let active: Vec<(u64, [f64; 3])> = (0..pset.len())
        .filter(|&i| pset.kinds[i] != MatterKind::TestParticle && pset.masses_kg[i].as_kg() > 0.0)
        .map(|i| (pset.ids[i].get(), pset.positions_m[i].to_array()))
        .collect();
    let n = active.len();
    let mut parent: Vec<usize> = (0..n).collect();
    let find = |parent: &mut Vec<usize>, mut x: usize| {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    };
    let l_sq = l_link * l_link;
    for i in 0..n {
        for j in (i + 1)..n {
            let mut d2 = 0.0;
            for ax in 0..3 {
                let mut d = active[j].1[ax] - active[i].1[ax];
                if let Some(l) = box_l {
                    d -= l * (d / l).round();
                }
                d2 += d * d;
            }
            if d2 <= l_sq {
                let ri = find(&mut parent, i);
                let rj = find(&mut parent, j);
                if ri != rj {
                    parent[rj.max(ri)] = ri.min(rj);
                }
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<u64>> = BTreeMap::new();
    for (i, &(id, _)) in active.iter().enumerate() {
        let r = find(&mut parent, i);
        groups.entry(r).or_default().push(id);
    }
    let mut out: Vec<Vec<u64>> = groups
        .into_values()
        .filter(|g| g.len() >= min_particles)
        .map(|mut g| {
            g.sort_unstable();
            g
        })
        .collect();
    out.sort();
    out
}

#[test]
fn s6_periodic_cells_matches_bruteforce_above_64() {
    use cosmogenesis_initial_conditions::DeterministicRng;

    let box_l = 100.0 * MEGAPARSEC_M;
    let m = 1.0e12 * NOMINAL_SOLAR_MASS_KG;
    let mut rng = DeterministicRng::from_seed_u64(44001, 0);
    let mut ids = Vec::new();
    let mut pos = Vec::new();
    let mut id = 0u64;

    // 5 dense clusters (sizes 18, 14, 12, 10, 9 = 63) including two straddling periodic faces.
    let centers = [
        [0.08, 99.95, 50.0],
        [99.92, 0.04, 99.96],
        [25.0, 40.0, 15.0],
        [62.0, 73.0, 31.0],
        [45.0, 18.0, 82.0],
    ];
    let sizes = [18usize, 14, 12, 10, 9];
    for (c, &sz) in centers.iter().zip(sizes.iter()) {
        for _ in 0..sz {
            let (gx, gy) = rng.standard_normal_pair();
            let (gz, _) = rng.standard_normal_pair();
            ids.push(ParticleId::new(id));
            id += 1;
            pos.push(
                Vec3::try_new(
                    wrap((c[0] + 0.55 * gx) * MEGAPARSEC_M, box_l),
                    wrap((c[1] + 0.55 * gy) * MEGAPARSEC_M, box_l),
                    wrap((c[2] + 0.55 * gz) * MEGAPARSEC_M, box_l),
                )
                .unwrap(),
            );
        }
    }
    // 150 uniform background particles -> total N = 213 > 64 (forces `link_periodic_cells`, nc ~ 29).
    for _ in 0..150 {
        let x = rng.uniform_open01() * box_l;
        let y = rng.uniform_open01() * box_l;
        let z = rng.uniform_open01() * box_l;
        ids.push(ParticleId::new(id));
        id += 1;
        pos.push(Vec3::try_new(x, y, z).unwrap());
    }
    let n = ids.len();
    assert!(n > 64);
    let snap = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        1.0,
        VelocityConventionV1::Peculiar,
        eds_cosmo(),
        ParticleSetV1::new(
            ids,
            vec![Mass::from_kg(m).unwrap(); n],
            pos,
            vec![Vec3::ZERO; n],
            vec![MatterKind::CombinedMatter; n],
            Some(box_l),
        )
        .unwrap(),
    );
    let params = FofParams {
        linking_length_b: 0.2,
        min_particles: 3,
        ..FofParams::default()
    };
    let cat = find_halos_in_snapshot(&snap, &params).unwrap();
    assert!(!cat.payload.halos.is_empty());
    let mut got: Vec<Vec<u64>> = cat
        .payload
        .halos
        .iter()
        .map(|h| {
            h.member_ids
                .as_ref()
                .unwrap()
                .iter()
                .map(|p| p.get())
                .collect()
        })
        .collect();
    got.sort();
    let expected = bruteforce_fof_groups(&snap, cat.payload.linking_length_m, 3);
    assert_eq!(got, expected);
}

#[test]
fn s7_isolated_cells_matches_bruteforce_above_64() {
    use cosmogenesis_initial_conditions::DeterministicRng;

    let m = 1.0e12 * NOMINAL_SOLAR_MASS_KG;
    let mut rng = DeterministicRng::from_seed_u64(44002, 0);
    let mut ids = Vec::new();
    let mut pos = Vec::new();
    let mut id = 0u64;
    let centers = [
        [-200.0, 50.0, 10.0],
        [120.0, -80.0, 300.0],
        [0.0, 0.0, -150.0],
    ];
    for c in &centers {
        for _ in 0..20 {
            let (gx, gy) = rng.standard_normal_pair();
            let (gz, _) = rng.standard_normal_pair();
            ids.push(ParticleId::new(id));
            id += 1;
            pos.push(
                Vec3::try_new(
                    (c[0] + 0.8 * gx) * MEGAPARSEC_M,
                    (c[1] + 0.8 * gy) * MEGAPARSEC_M,
                    (c[2] + 0.8 * gz) * MEGAPARSEC_M,
                )
                .unwrap(),
            );
        }
    }
    // 140 scattered isolated particles across [-500, 500] Mpc -> total N = 200 > 64 (`link_isolated_cells`).
    for _ in 0..140 {
        ids.push(ParticleId::new(id));
        id += 1;
        pos.push(
            Vec3::try_new(
                (rng.uniform_open01() - 0.5) * 1000.0 * MEGAPARSEC_M,
                (rng.uniform_open01() - 0.5) * 1000.0 * MEGAPARSEC_M,
                (rng.uniform_open01() - 0.5) * 1000.0 * MEGAPARSEC_M,
            )
            .unwrap(),
        );
    }
    let n = ids.len();
    let l_link = 2.5 * MEGAPARSEC_M;
    let snap = make_snapshot(
        CoordinateFrame::IsolatedCartesian,
        None,
        1.0,
        VelocityConventionV1::Proper,
        eds_cosmo(),
        ParticleSetV1::new(
            ids,
            vec![Mass::from_kg(m).unwrap(); n],
            pos,
            vec![Vec3::ZERO; n],
            vec![MatterKind::CombinedMatter; n],
            None,
        )
        .unwrap(),
    );
    let params = FofParams {
        explicit_linking_length_m: Some(l_link),
        min_particles: 4,
        ..FofParams::default()
    };
    let cat = find_halos_in_snapshot(&snap, &params).unwrap();
    assert_eq!(cat.payload.halos.len(), 3);
    let mut got: Vec<Vec<u64>> = cat
        .payload
        .halos
        .iter()
        .map(|h| {
            h.member_ids
                .as_ref()
                .unwrap()
                .iter()
                .map(|p| p.get())
                .collect()
        })
        .collect();
    got.sort();
    let expected = bruteforce_fof_groups(&snap, l_link, 4);
    assert_eq!(got, expected);
}

#[test]
fn s8_non_percolating_bfs_unwrap_across_boundary() {
    // Straight chain of 21 equal-mass particles spaced by 2.0 Mpc (span = 40 Mpc = 0.40 L)
    // in a 100 Mpc box, starting at x = 85 Mpc and ending at x = 125 Mpc ≡ 25 Mpc.
    // Anchor is particle 0 at x = 85 Mpc; farthest particle offset is 0.40 L >= 0.25 L,
    // so the BFS spanning-tree unwrapper is triggered, while span < 0.5 L => wraps_box = false.
    let box_l = 100.0 * MEGAPARSEC_M;
    let m = 1.0e12 * NOMINAL_SOLAR_MASS_KG;
    let k = 21usize;
    let ids: Vec<ParticleId> = (0..k as u64).map(ParticleId::new).collect();
    let pos: Vec<Vec3> = (0..k)
        .map(|i| {
            Vec3::try_new(
                wrap((85.0 + 2.0 * i as f64) * MEGAPARSEC_M, box_l),
                50.0 * MEGAPARSEC_M,
                50.0 * MEGAPARSEC_M,
            )
            .unwrap()
        })
        .collect();
    let snap = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        1.0,
        VelocityConventionV1::Peculiar,
        eds_cosmo(),
        ParticleSetV1::new(
            ids,
            vec![Mass::from_kg(m).unwrap(); k],
            pos,
            vec![Vec3::ZERO; k],
            vec![MatterKind::CombinedMatter; k],
            Some(box_l),
        )
        .unwrap(),
    );
    let params = FofParams {
        explicit_linking_length_m: Some(2.5 * MEGAPARSEC_M),
        min_particles: 10,
        ..FofParams::default()
    };
    let cat = find_halos_in_snapshot(&snap, &params).unwrap();
    assert_eq!(cat.payload.halos.len(), 1);
    let h = &cat.payload.halos[0];
    assert_eq!(h.particle_count, k);
    assert!(!h.wraps_box);
    // Exact COM = (85 + 125)/2 = 105 Mpc ≡ 5 Mpc; exact max_radius = 20 Mpc.
    assert!((h.center_of_mass_m.to_array()[0] / MEGAPARSEC_M - 5.0).abs() < 1.0e-12);
    assert!((h.max_radius_m / MEGAPARSEC_M - 20.0).abs() < 1.0e-12);

    // Now extend chain to 31 particles (span = 60 Mpc = 0.60 L, from 80 to 140 ≡ 40 Mpc).
    // Naive anchor-unwrap would fold the tail to the wrong side; BFS keeps exact 60 Mpc arc
    // (COM = 110 ≡ 10 Mpc, max_radius = 30 Mpc) and sets wraps_box = true (span >= 0.5 L).
    let k2 = 31usize;
    let ids2: Vec<ParticleId> = (0..k2 as u64).map(ParticleId::new).collect();
    let pos2: Vec<Vec3> = (0..k2)
        .map(|i| {
            Vec3::try_new(
                wrap((80.0 + 2.0 * i as f64) * MEGAPARSEC_M, box_l),
                50.0 * MEGAPARSEC_M,
                50.0 * MEGAPARSEC_M,
            )
            .unwrap()
        })
        .collect();
    let snap2 = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        1.0,
        VelocityConventionV1::Peculiar,
        eds_cosmo(),
        ParticleSetV1::new(
            ids2,
            vec![Mass::from_kg(m).unwrap(); k2],
            pos2,
            vec![Vec3::ZERO; k2],
            vec![MatterKind::CombinedMatter; k2],
            Some(box_l),
        )
        .unwrap(),
    );
    let cat2 = find_halos_in_snapshot(&snap2, &params).unwrap();
    let h2 = &cat2.payload.halos[0];
    assert!(h2.wraps_box);
    assert!((h2.center_of_mass_m.to_array()[0] / MEGAPARSEC_M - 10.0).abs() < 1.0e-12);
    assert!((h2.max_radius_m / MEGAPARSEC_M - 30.0).abs() < 1.0e-12);
}

#[test]
fn s9_power_spectrum_lattice_sine_stage_b_and_roundtrip() {
    use cosmogenesis_cosmology::linear_growth;
    use cosmogenesis_initial_conditions::{
        DeterministicRng, EisensteinHu98, GaussianZeldovich3DParams, LinearPowerSpectrum,
        TransferModel, generate_gaussian_zeldovich_3d,
    };
    use cosmogenesis_structure::{
        BinSpacing, PowerSpectrumParams, PowerSpectrumV1, compute_power_spectrum,
        load_power_spectrum,
    };

    // 1. Uniform 8^3 lattice on 16^3 mesh (exact cell centers) -> P_raw ≈ 0, cic_rms ≈ 0.
    let n_lat = 8usize;
    let box_mpc = 80.0;
    let box_l = box_mpc * MEGAPARSEC_M;
    let dq = box_l / (n_lat as f64);
    let m = 1.0e12 * NOMINAL_SOLAR_MASS_KG;
    let mut ids = Vec::new();
    let mut pos = Vec::new();
    let mut id = 0u64;
    for ix in 0..n_lat {
        for iy in 0..n_lat {
            for iz in 0..n_lat {
                ids.push(ParticleId::new(id));
                id += 1;
                pos.push(Vec3::try_new(ix as f64 * dq, iy as f64 * dq, iz as f64 * dq).unwrap());
            }
        }
    }
    let snap_lat = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        1.0,
        VelocityConventionV1::Peculiar,
        eds_cosmo(),
        ParticleSetV1::new(
            ids.clone(),
            vec![Mass::from_kg(m).unwrap(); n_lat * n_lat * n_lat],
            pos,
            vec![Vec3::ZERO; n_lat * n_lat * n_lat],
            vec![MatterKind::CombinedMatter; n_lat * n_lat * n_lat],
            Some(box_l),
        )
        .unwrap(),
    );
    let ps_params = PowerSpectrumParams {
        n_grid: 8,
        k_max_mpc_inv: None,
        n_bins: Some(4),
        spacing: BinSpacing::Linear,
        include_corner_modes: false,
        deconvolve_cic: true,
        interlaced: false,
    };
    let ps_lat = compute_power_spectrum(&snap_lat, &ps_params).unwrap();
    assert!(ps_lat.payload.cic_rms_overdensity < 1.0e-14);
    for b in &ps_lat.payload.bins {
        if let Some(pr) = b.power_raw_mpc3 {
            assert!(pr < 1.0e-22, "pr={pr}");
        }
    }
    let exp_shot = box_mpc.powi(3) / (n_lat as f64).powi(3);
    assert!((ps_lat.payload.shot_noise_mpc3 - exp_shot).abs() / exp_shot < 1.0e-14);

    // 2. Mass-modulated 1D cosine δ(x) = A cos(2π * 2 * x / L) on 8^3 grid -> exact P(±k_0) = (A^2 / 4) V.
    let amp = 0.25_f64;
    let mut pos_sin = Vec::new();
    let mut masses_sin = Vec::new();
    for ix in 0..n_lat {
        let phase = std::f64::consts::TAU * 2.0 * (ix as f64) / (n_lat as f64);
        let mi = m * (1.0 + amp * phase.cos());
        for iy in 0..n_lat {
            for iz in 0..n_lat {
                pos_sin
                    .push(Vec3::try_new(ix as f64 * dq, iy as f64 * dq, iz as f64 * dq).unwrap());
                masses_sin.push(Mass::from_kg(mi).unwrap());
            }
        }
    }
    let snap_sin = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        1.0,
        VelocityConventionV1::Peculiar,
        eds_cosmo(),
        ParticleSetV1::new(
            ids,
            masses_sin,
            pos_sin,
            vec![Vec3::ZERO; n_lat * n_lat * n_lat],
            vec![MatterKind::CombinedMatter; n_lat * n_lat * n_lat],
            Some(box_l),
        )
        .unwrap(),
    );
    let ps_sin = compute_power_spectrum(
        &snap_sin,
        &PowerSpectrumParams {
            n_grid: 8,
            n_bins: Some(20),
            deconvolve_cic: false,
            ..PowerSpectrumParams::default()
        },
    )
    .unwrap();
    let k_target = std::f64::consts::TAU * 2.0 / box_mpc;
    let bin = ps_sin
        .payload
        .bins
        .iter()
        .find(|b| b.mode_count > 0 && k_target >= b.k_min_mpc_inv && k_target <= b.k_max_mpc_inv)
        .unwrap();
    // 6 axis modes have |h| = 2 (±x, ±y, ±z); only the 2 ±x modes carry power (A^2/4)*V each.
    let exp_bin_p = (2.0 / bin.mode_count as f64) * (0.25 * amp * amp) * box_mpc.powi(3);
    assert!(
        (bin.power_raw_mpc3.unwrap() - exp_bin_p).abs() / exp_bin_p < 1.0e-12,
        "got={} exp={exp_bin_p}",
        bin.power_raw_mpc3.unwrap()
    );
    let log_spectrum = compute_power_spectrum(
        &snap_sin,
        &PowerSpectrumParams {
            n_grid: 8,
            k_max_mpc_inv: Some(0.3),
            n_bins: Some(6),
            spacing: BinSpacing::Log,
            deconvolve_cic: false,
            ..PowerSpectrumParams::default()
        },
    )
    .unwrap();
    log_spectrum.validate().unwrap();
    let auto_corner = compute_power_spectrum(
        &snap_sin,
        &PowerSpectrumParams {
            n_grid: 8,
            k_max_mpc_inv: Some(0.5),
            n_bins: Some(4),
            include_corner_modes: true,
            deconvolve_cic: false,
            ..PowerSpectrumParams::default()
        },
    )
    .unwrap();
    auto_corner.validate().unwrap();
    assert!(
        compute_power_spectrum(
            &snap_sin,
            &PowerSpectrumParams {
                n_grid: 8,
                k_max_mpc_inv: Some(0.5),
                n_bins: Some(4),
                deconvolve_cic: false,
                ..PowerSpectrumParams::default()
            },
        )
        .is_err(),
        "cutoff beyond Nyquist requires corner modes"
    );

    // 3. 16-seed Stage B Planck 2018 ensemble P(k) at z = 50 recovers input EH98 P(k, z=50) at low k
    //    (using raw power because Zel'dovich particles start on a quiet lattice with ~0 Poisson shot noise).
    let cfg_path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../configs/planck_lcdm_box.toml");
    let cfg = load_and_validate_config(&cfg_path).unwrap();
    let gr = linear_growth(&cfg.cosmology, cfg.a_init).unwrap();
    let tf = EisensteinHu98::from_cosmology(&cfg.cosmology).unwrap();
    let spec = LinearPowerSpectrum::new(
        tf,
        TransferModel::EisensteinHu98Bao,
        cfg.cosmology.h0().as_km_s_mpc() / 100.0,
        0.9649,
        0.811,
    )
    .unwrap();
    let gp = GaussianZeldovich3DParams {
        n_side: 16,
        box_size_m: 100.0 * MEGAPARSEC_M,
        n_s: 0.9649,
        sigma_8: 0.811,
        transfer_model: TransferModel::EisensteinHu98Bao,
        matter_kind: MatterKind::CombinedMatter,
        velocity_convention: VelocityConventionV1::CanonicalComoving,
        phase_matching: cosmogenesis_initial_conditions::zeldovich3d::PhaseMatching::Sequential,
    };
    let est = PowerSpectrumParams {
        n_grid: 16,
        k_max_mpc_inv: None,
        n_bins: Some(6),
        spacing: BinSpacing::Linear,
        include_corner_modes: false,
        deconvolve_cic: true,
        interlaced: false,
    };
    let mut sum_p = [0.0_f64; 6];
    let mut k_means = [0.0_f64; 6];
    let n_real = 16usize;
    let mut first_ps = None;
    for s in 0..n_real {
        let mut rng = DeterministicRng::from_seed_u64(51000 + s as u64, 0);
        let (pset, _) =
            generate_gaussian_zeldovich_3d(&cfg.cosmology, cfg.a_init, &gp, &mut rng).unwrap();
        let snap = make_snapshot(
            CoordinateFrame::ComovingPeriodic,
            Some(100.0 * MEGAPARSEC_M),
            cfg.a_init.get(),
            VelocityConventionV1::CanonicalComoving,
            cfg.cosmology,
            pset,
        );
        let ps = compute_power_spectrum(&snap, &est).unwrap();
        if s == 0 {
            let rep = compute_power_spectrum(&snap, &est).unwrap();
            assert_eq!(ps.spectrum_sha256, rep.spectrum_sha256);
            first_ps = Some(ps.clone());
        }
        for (i, b) in ps.payload.bins.iter().enumerate() {
            sum_p[i] += b.power_raw_mpc3.unwrap_or(0.0);
            k_means[i] = b.k_mean_mpc_inv;
        }
    }
    // Check well-sampled low-to-mid bins (k <= 0.55 k_Nyq; k_Nyq = pi*16/100 ≈ 0.503 Mpc^-1).
    for i in 0..3 {
        let p_emp = sum_p[i] / (n_real as f64);
        let p_th = spec.pk_at_growth(k_means[i], gr.d_norm);
        let rel = (p_emp - p_th).abs() / p_th;
        assert!(
            rel < 0.35,
            "bin {i} k={:.4} emp={p_emp:.4e} th={p_th:.4e} rel={rel:.3}",
            k_means[i]
        );
    }

    // Missing optional cutoff remains backward-compatible with pre-cutoff v1 parameter JSON.
    let legacy_params: PowerSpectrumParams = serde_json::from_str(
        r#"{"n_grid":8,"spacing":"linear","include_corner_modes":false,"deconvolve_cic":true,"interlaced":false}"#,
    )
    .unwrap();
    assert_eq!(legacy_params.k_max_mpc_inv, None);
    let legacy_json = serde_json::to_string(&legacy_params).unwrap();
    assert!(!legacy_json.contains("k_max_mpc_inv"));

    // 4. Atomic save/load + isolated & odd-grid rejection.
    let ps0 = first_ps.unwrap();
    let dir = std::env::temp_dir().join(format!("cg-pk-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("pk.json");
    ps0.save_atomic(&path, WritePolicy::CreateNew, true)
        .unwrap();
    assert_eq!(ps0, load_power_spectrum(&path).unwrap());
    let mut invalid_bins = ps0.payload.clone();
    invalid_bins.bins[0].k_mean_mpc_inv = f64::NAN;
    assert!(PowerSpectrumV1::seal(invalid_bins).is_err());
    let mut roundoff_edge = ps0.payload.clone();
    roundoff_edge.bins[0].k_mean_mpc_inv = roundoff_edge.bins[0].k_min_mpc_inv - 2.0e-17;
    assert!(PowerSpectrumV1::seal(roundoff_edge).is_ok());
    let mut shifted_edges = ps0.payload.clone();
    shifted_edges.bins[1].k_min_mpc_inv += 0.001;
    shifted_edges.bins[1].k_max_mpc_inv += 0.001;
    shifted_edges.bins[2].k_min_mpc_inv += 0.001;
    assert!(PowerSpectrumV1::seal(shifted_edges).is_err());
    let mut invalid_shot_subtraction = ps0.payload.clone();
    let populated = invalid_shot_subtraction
        .bins
        .iter_mut()
        .find(|bin| bin.mode_count > 0)
        .unwrap();
    populated.power_shot_subtracted_mpc3 = Some(123.0);
    assert!(PowerSpectrumV1::seal(invalid_shot_subtraction).is_err());
    let mut invalid_digest = ps0.payload.clone();
    invalid_digest.config_sha256 = "not-a-sha256".to_owned();
    assert!(PowerSpectrumV1::seal(invalid_digest).is_err());
    let mut inconsistent_epoch = ps0.payload.clone();
    inconsistent_epoch.redshift += 0.1;
    assert!(PowerSpectrumV1::seal(inconsistent_epoch).is_err());
    let mut impossible_particle_count = ps0.payload.clone();
    impossible_particle_count.active_particles = impossible_particle_count.total_particles + 1;
    assert!(PowerSpectrumV1::seal(impossible_particle_count).is_err());
    let mut inconsistent_grid = ps0.payload.clone();
    inconsistent_grid.k_nyquist_mpc_inv *= 1.01;
    assert!(PowerSpectrumV1::seal(inconsistent_grid).is_err());
    let _ = std::fs::remove_dir_all(&dir);

    assert!(matches!(
        PowerSpectrumParams {
            n_grid: 15,
            ..Default::default()
        }
        .validate(),
        Err(StructureError::InvalidParameters(_))
    ));
    let snap_iso = make_snapshot(
        CoordinateFrame::IsolatedCartesian,
        None,
        1.0,
        VelocityConventionV1::Proper,
        eds_cosmo(),
        ParticleSetV1::empty(),
    );
    assert!(matches!(
        compute_power_spectrum(&snap_iso, &est),
        Err(StructureError::InvalidParameters(_))
    ));
}

#[test]
fn s10_interlaced_paint_removes_odd_aliasing_images() {
    // 16³ jittered lattice painted on an 8³ mesh. Per-site mass modulation at
    // mode 5 has ALL its continuum images (5 + 16m) folding into the mesh
    // |h| = 3 bin with ODD image parity (5 → −3 needs one 8-cell fold);
    // interlaced painting (Sefusatti et al. 2016) removes odd images, so the
    // |h| = 3 bin must collapse to zero. Mode-3 modulation folds only with
    // EVEN parity (16 = 2 × 8) and must be identical in both modes — pinning
    // that interlacing preserves legitimate power.
    use cosmogenesis_structure::{
        BinSpacing, PowerSpectrumParams, PowerSpectrumV1, compute_power_spectrum,
    };

    let n_lat = 16usize;
    let box_mpc = 80.0;
    let box_l = box_mpc * MEGAPARSEC_M;
    let dq = box_l / (n_lat as f64);
    let m0 = 1.0e12 * NOMINAL_SOLAR_MASS_KG;
    let amp = 0.25_f64;
    // Uniform sub-cell translation keeps every particle off lattice special
    // points (cell centers/corners), where the deposition of the two
    // interlaced passes is not related by a pure phase, while preserving the
    // exact continuum mode structure of the lattice.
    let eps = [0.37_f64, 0.61_f64, 0.23_f64];
    let build = |mode: usize| {
        let mut ids = Vec::new();
        let mut pos = Vec::new();
        let mut masses = Vec::new();
        let mut id = 0u64;
        for ix in 0..n_lat {
            let phase = std::f64::consts::TAU * mode as f64 * (ix as f64) / (n_lat as f64);
            let mi = m0 * (1.0 + amp * phase.cos());
            for iy in 0..n_lat {
                for iz in 0..n_lat {
                    ids.push(ParticleId::new(id));
                    id += 1;
                    let x = (ix as f64 + eps[0]) * dq;
                    let y = (iy as f64 + eps[1]) * dq;
                    let z = (iz as f64 + eps[2]) * dq;
                    pos.push(Vec3::try_new(x, y, z).unwrap());
                    masses.push(Mass::from_kg(mi).unwrap());
                }
            }
        }
        let n_tot = ids.len();
        make_snapshot(
            CoordinateFrame::ComovingPeriodic,
            Some(box_l),
            1.0,
            VelocityConventionV1::Peculiar,
            eds_cosmo(),
            ParticleSetV1::new(
                ids,
                masses,
                pos,
                vec![Vec3::ZERO; n_tot],
                vec![MatterKind::CombinedMatter; n_tot],
                Some(box_l),
            )
            .unwrap(),
        )
    };
    let bin3 = |ps: &PowerSpectrumV1| -> f64 {
        let k_fund = std::f64::consts::TAU / box_mpc;
        ps.payload
            .bins
            .iter()
            .find(|b| {
                b.mode_count > 0
                    && 3.0 * k_fund >= b.k_min_mpc_inv
                    && 3.0 * k_fund <= b.k_max_mpc_inv
            })
            .unwrap()
            .power_raw_mpc3
            .unwrap()
    };
    let mk = |snap: &SnapshotEnvelopeV1, interlaced: bool| {
        compute_power_spectrum(
            snap,
            &PowerSpectrumParams {
                n_grid: 8,
                k_max_mpc_inv: None,
                n_bins: Some(12),
                spacing: BinSpacing::Linear,
                include_corner_modes: true,
                deconvolve_cic: true,
                interlaced,
            },
        )
        .unwrap()
    };
    let snap3 = build(3);
    let snap5 = build(5);
    let p3_plain = bin3(&mk(&snap3, false));
    let p3_inter = bin3(&mk(&snap3, true));
    let p5_plain = bin3(&mk(&snap5, false));
    let p5_inter = bin3(&mk(&snap5, true));
    // Mode-3 folds only with even image parity: both estimators must agree.
    assert!(p3_plain > 0.0);
    assert!(
        (p3_plain - p3_inter).abs() / p3_plain < 1.0e-12,
        "h=3 recovery differs: plain={p3_plain} interlaced={p3_inter}"
    );
    // Mode-5 folds into the same bin with odd parity: interlacing removes it.
    assert!(
        p5_plain > 1.0e-3 * p3_plain,
        "plain alias missing: {p5_plain}"
    );
    assert!(
        p5_inter < 1.0e-9 * p5_plain,
        "interlaced alias not removed: plain={p5_plain} interlaced={p5_inter}"
    );
}

#[test]
fn s11_percolation_advisory_flags_wrapping_groups() {
    // [Pass 2 / F1] `percolation_advisory` must fire exactly when a group has
    // `wraps_box = true` (research: Warren 2006 / More 2011 — percolating
    // groups bias the mass function at percent level).
    use cosmogenesis_structure::catalog::percolation_advisory;

    // 8^3 uniform lattice over an 80 Mpc box (the s4 torus-percolation case).
    let n = 8usize;
    let box_l = 80.0 * MEGAPARSEC_M;
    let dq = box_l / (n as f64);
    let m = 1.0e12 * NOMINAL_SOLAR_MASS_KG;
    let mut ids = Vec::new();
    let mut pos = Vec::new();
    let mut id = 0u64;
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                ids.push(ParticleId::new(id));
                id += 1;
                pos.push(
                    Vec3::try_new(
                        (ix as f64 + 0.5) * dq,
                        (iy as f64 + 0.5) * dq,
                        (iz as f64 + 0.5) * dq,
                    )
                    .unwrap(),
                );
            }
        }
    }
    let pset = ParticleSetV1::new(
        ids,
        vec![Mass::from_kg(m).unwrap(); n * n * n],
        pos,
        vec![Vec3::ZERO; n * n * n],
        vec![MatterKind::CombinedMatter; n * n * n],
        Some(box_l),
    )
    .unwrap();
    let snap = make_snapshot(
        CoordinateFrame::ComovingPeriodic,
        Some(box_l),
        1.0,
        VelocityConventionV1::Peculiar,
        eds_cosmo(),
        pset,
    );

    // b = 1.01 torus-percolates the lattice into one wrapping group.
    let cp = find_halos_in_snapshot(
        &snap,
        &FofParams {
            linking_length_b: 1.01,
            min_particles: 2,
            ..FofParams::default()
        },
    )
    .unwrap();
    assert_eq!(cp.payload.halos.len(), 1);
    assert!(cp.payload.halos[0].wraps_box);
    let warn = percolation_advisory(&cp).expect("wrapping catalog must advise");
    assert!(warn.contains("wraps_box"), "{warn}");

    // A normal catalog with no wrapping groups must stay silent.
    let clean = find_halos_in_snapshot(
        &snap,
        &FofParams {
            linking_length_b: 0.2,
            min_particles: 2,
            ..FofParams::default()
        },
    )
    .unwrap();
    assert!(percolation_advisory(&clean).is_none());
}

#[test]
fn cross_power_detects_phase_coherence_and_rejects_epoch_mismatch() {
    use cosmogenesis_structure::{
        BinSpacing, PowerSpectrumParams, compute_cross_power_spectrum,
        compute_cross_power_spectrum_payload, compute_power_spectrum_payload,
        load_cross_power_spectrum,
    };

    let n = 8usize;
    let l = 80.0 * MEGAPARSEC_M;
    let dq = l / n as f64;
    let mass = 1.0e12 * NOMINAL_SOLAR_MASS_KG;
    let ids: Vec<ParticleId> = (0..n.pow(3) as u64).map(ParticleId::new).collect();
    let mut positions = Vec::with_capacity(n.pow(3));
    let mut mass_a = Vec::with_capacity(n.pow(3));
    let mut mass_b = Vec::with_capacity(n.pow(3));
    let mut mass_c = Vec::with_capacity(n.pow(3));
    for ix in 0..n {
        let phase = std::f64::consts::TAU * 2.0 * ix as f64 / n as f64;
        for iy in 0..n {
            for iz in 0..n {
                positions
                    .push(Vec3::try_new(ix as f64 * dq, iy as f64 * dq, iz as f64 * dq).unwrap());
                mass_a.push(Mass::from_kg(mass * (1.0 + 0.25 * phase.cos())).unwrap());
                mass_b.push(Mass::from_kg(mass * (1.0 + 0.25 * phase.sin())).unwrap());
                mass_c.push(Mass::from_kg(mass * (1.0 + 0.5 * phase.cos())).unwrap());
            }
        }
    }
    let make = |masses: Vec<Mass>| {
        make_snapshot(
            CoordinateFrame::ComovingPeriodic,
            Some(l),
            1.0,
            VelocityConventionV1::Peculiar,
            eds_cosmo(),
            ParticleSetV1::new(
                ids.clone(),
                masses,
                positions.clone(),
                vec![Vec3::ZERO; n.pow(3)],
                vec![MatterKind::CombinedMatter; n.pow(3)],
                Some(l),
            )
            .unwrap(),
        )
    };
    let a = make(mass_a);
    let b = make(mass_b);
    let params = PowerSpectrumParams {
        n_grid: 8,
        n_bins: Some(100),
        deconvolve_cic: false,
        ..PowerSpectrumParams::default()
    };
    let bins = compute_cross_power_spectrum_payload(&a.payload, &b.payload, &params).unwrap();
    let common_k_max = 0.20;
    let grid8 = PowerSpectrumParams {
        n_grid: 8,
        n_bins: Some(4),
        k_max_mpc_inv: Some(common_k_max),
        ..params.clone()
    };
    let grid16 = PowerSpectrumParams {
        n_grid: 16,
        n_bins: Some(4),
        k_max_mpc_inv: Some(common_k_max),
        ..params.clone()
    };
    let coarse = compute_cross_power_spectrum_payload(&a.payload, &b.payload, &grid8).unwrap();
    let fine = compute_cross_power_spectrum_payload(&a.payload, &b.payload, &grid16).unwrap();
    for (left, right) in coarse.iter().zip(&fine) {
        assert_eq!(left.k_min_mpc_inv, right.k_min_mpc_inv);
        assert_eq!(left.k_max_mpc_inv, right.k_max_mpc_inv);
    }
    let cut_result = compute_cross_power_spectrum(&a, &b, &grid8).unwrap();
    assert_eq!(cut_result.payload.params.k_max_mpc_inv, Some(common_k_max));
    cut_result.validate().unwrap();
    let mut roundoff_edge = cut_result.payload.clone();
    roundoff_edge.bins[0].k_mean_mpc_inv = roundoff_edge.bins[0].k_min_mpc_inv - 2.0e-17;
    assert!(cosmogenesis_structure::CrossPowerSpectrumV1::seal(roundoff_edge).is_ok());
    let mut shifted_edges = cut_result.payload.clone();
    shifted_edges.bins[1].k_min_mpc_inv += 0.001;
    shifted_edges.bins[1].k_max_mpc_inv += 0.001;
    shifted_edges.bins[2].k_min_mpc_inv += 0.001;
    assert!(cosmogenesis_structure::CrossPowerSpectrumV1::seal(shifted_edges).is_err());
    let log8 = PowerSpectrumParams {
        spacing: BinSpacing::Log,
        ..grid8.clone()
    };
    let log16 = PowerSpectrumParams {
        n_grid: 16,
        spacing: BinSpacing::Log,
        ..grid16.clone()
    };
    let log_coarse = compute_cross_power_spectrum_payload(&a.payload, &b.payload, &log8).unwrap();
    let log_fine = compute_cross_power_spectrum_payload(&a.payload, &b.payload, &log16).unwrap();
    for (left, right) in log_coarse.iter().zip(&log_fine) {
        assert_eq!(left.k_min_mpc_inv, right.k_min_mpc_inv);
        assert_eq!(left.k_max_mpc_inv, right.k_max_mpc_inv);
    }
    let below_fundamental = PowerSpectrumParams {
        k_max_mpc_inv: Some(std::f64::consts::TAU / 80.0),
        ..grid8.clone()
    };
    assert!(
        compute_cross_power_spectrum_payload(&a.payload, &b.payload, &below_fundamental).is_err()
    );
    let beyond_grid = PowerSpectrumParams {
        k_max_mpc_inv: Some(0.4),
        ..grid8.clone()
    };
    assert!(compute_cross_power_spectrum_payload(&a.payload, &b.payload, &beyond_grid).is_err());
    let corner_cutoff = PowerSpectrumParams {
        include_corner_modes: true,
        k_max_mpc_inv: Some(0.5),
        ..grid8.clone()
    };
    let corner_bins =
        compute_cross_power_spectrum_payload(&a.payload, &b.payload, &corner_cutoff).unwrap();
    assert_eq!(corner_bins.last().unwrap().k_max_mpc_inv, 0.5);
    let k_mode = std::f64::consts::TAU * 2.0 / 80.0;
    let phase_bin = bins
        .iter()
        .find(|x| x.mode_count > 0 && k_mode >= x.k_min_mpc_inv && k_mode <= x.k_max_mpc_inv)
        .unwrap();
    assert!(phase_bin.power_a_mpc3.unwrap() > 0.0);
    assert!(phase_bin.power_b_mpc3.unwrap() > 0.0);
    assert!(
        phase_bin.correlation.unwrap().abs() < 1.0e-12,
        "quadrature fields should have zero cross-correlation: {:?}",
        phase_bin.correlation
    );

    // The two-grid path must preserve the same analytic phase relation.
    let interlaced = PowerSpectrumParams {
        interlaced: true,
        ..params.clone()
    };
    let interlaced_bins =
        compute_cross_power_spectrum_payload(&a.payload, &b.payload, &interlaced).unwrap();
    let interlaced_self =
        compute_cross_power_spectrum_payload(&a.payload, &a.payload, &interlaced).unwrap();
    let interlaced_auto =
        compute_power_spectrum_payload(&a.payload, &"0".repeat(64), &interlaced).unwrap();
    for (cross, auto) in interlaced_self.iter().zip(&interlaced_auto.payload.bins) {
        assert_eq!(cross.mode_count, auto.mode_count);
        if let (Some(px), Some(pa)) = (cross.power_a_mpc3, auto.power_raw_mpc3) {
            assert!((px - pa).abs() <= 1.0e-12 * pa.abs().max(1.0));
        }
    }
    let interlaced_phase_bin = interlaced_bins
        .iter()
        .find(|x| x.mode_count > 0 && k_mode >= x.k_min_mpc_inv && k_mode <= x.k_max_mpc_inv)
        .unwrap();
    assert!(interlaced_phase_bin.correlation.unwrap().abs() < 1.0e-12);

    let identical = compute_cross_power_spectrum_payload(&a.payload, &a.payload, &params).unwrap();
    let auto_a = compute_power_spectrum_payload(&a.payload, &"0".repeat(64), &params).unwrap();
    for (cross, auto) in identical.iter().zip(&auto_a.payload.bins) {
        assert_eq!(cross.mode_count, auto.mode_count);
        if let (Some(px), Some(pa)) = (cross.power_a_mpc3, auto.power_raw_mpc3) {
            assert!((px - pa).abs() <= 1.0e-12 * pa.abs().max(1.0));
        }
    }
    let same_bin = &identical[bins
        .iter()
        .position(|x| x.k_min_mpc_inv == phase_bin.k_min_mpc_inv)
        .unwrap()];
    assert!((same_bin.correlation.unwrap() - 1.0).abs() < 1.0e-12);

    // Doubling the density-mode amplitude must quadruple auto power and
    // double cross power while leaving the phase correlation at unity.
    let c = make(mass_c);
    let scaled = compute_cross_power_spectrum_payload(&a.payload, &c.payload, &params).unwrap();
    let scaled_bin = &scaled[bins
        .iter()
        .position(|x| x.k_min_mpc_inv == phase_bin.k_min_mpc_inv)
        .unwrap()];
    assert!(
        (scaled_bin.power_b_mpc3.unwrap() / scaled_bin.power_a_mpc3.unwrap() - 4.0).abs() < 1.0e-12
    );
    assert!(
        (scaled_bin.cross_power_mpc3.unwrap() / scaled_bin.power_a_mpc3.unwrap() - 2.0).abs()
            < 1.0e-12
    );
    assert!((scaled_bin.correlation.unwrap() - 1.0).abs() < 1.0e-12);

    let sealed = compute_cross_power_spectrum(&a, &c, &params).unwrap();
    sealed.validate().unwrap();
    let mut missing_source_identity = sealed.payload.clone();
    missing_source_identity.universe_a.clear();
    assert!(cosmogenesis_structure::CrossPowerSpectrumV1::seal(missing_source_identity).is_err());
    let mut impossible_zero_auto = sealed.payload.clone();
    let populated = impossible_zero_auto
        .bins
        .iter_mut()
        .find(|bin| bin.mode_count > 0)
        .unwrap();
    populated.power_a_mpc3 = Some(0.0);
    populated.correlation = None;
    populated.cross_power_mpc3 = Some(1.0);
    assert!(
        cosmogenesis_structure::CrossPowerSpectrumV1::seal(impossible_zero_auto).is_err(),
        "a nonzero cross power cannot coexist with an exactly zero auto power"
    );
    let out = std::env::temp_dir().join(format!("cg-cross-power-{}.json", std::process::id()));
    let _ = std::fs::remove_file(&out);
    sealed
        .save_atomic(&out, WritePolicy::CreateNew, false)
        .unwrap();
    assert_eq!(load_cross_power_spectrum(&out).unwrap(), sealed);
    std::fs::remove_file(out).unwrap();
    let mut tampered = sealed.clone();
    tampered.payload.bins[0].k_mean_mpc_inv += 0.001;
    assert!(
        tampered.validate().is_err(),
        "sealed cross-spectrum detects edits"
    );

    let mut later = b.payload.clone();
    later.state.scale_factor = ScaleFactor::new(0.5).unwrap();
    assert!(compute_cross_power_spectrum_payload(&a.payload, &later, &params).is_err());
}
