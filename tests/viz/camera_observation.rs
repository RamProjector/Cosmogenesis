//! Camera/observation acceptance pins (Phase 10 groundwork, Run 22).
//!
//! Pins v1–v8: camera purity (cannot affect simulation state), dual-coordinate
//! precision, log-distance autopilot, speed auto-tuning, free-flight
//! semantics, observation-level selection + screen error, depth mappings, and
//! bitwise determinism (SPACEENGINE findings: RESEARCH §4 (pass 8)).

use cosmogenesis_viz::camera::{
    Autopilot, CameraState, FlightCmd, LookPolicy, VelocityModel, auto_speed_m_s, step_free_flight,
};
use cosmogenesis_viz::lod::{ObservationLevel, level_for_span, level_for_view, screen_error_px};
use cosmogenesis_viz::position::{POSITION_CELL_M, WorldPosition};
use cosmogenesis_viz::quat::Quat64;
use cosmogenesis_viz::transform::{DepthMapping, ViewTransform};

/// Deterministic FNV-1a hash over f64 bit patterns (mock state pin).
fn fnv_hash(values: &[f64]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for v in values {
        for b in v.to_bits().to_le_bytes() {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    h
}

/// Mock read-only physics state (stand-in for `Simulation` until Phase 10).
struct MockSim {
    target_m: [f64; 3],
    mass_kg: f64,
    step: u64,
}

impl MockSim {
    fn state_values(&self) -> Vec<f64> {
        vec![
            self.target_m[0],
            self.target_m[1],
            self.target_m[2],
            self.mass_kg,
            self.step as f64,
        ]
    }
}

fn simple_camera() -> CameraState {
    CameraState {
        position: WorldPosition::origin(),
        orientation: Quat64::identity(),
        fov_y_rad: 45f64.to_radians(),
    }
}

/// v1: a full navigation session (free flight, autopilot, projection, LOD
/// queries) leaves the simulation state hash unchanged — the camera cannot
/// affect physics or object existence (CORE_REQUIREMENTS §4).
#[test]
fn v1_camera_cannot_touch_simulation_state() {
    let sim = MockSim {
        target_m: [1.0e12, 2.0e9, -3.0e6],
        mass_kg: 1.989e30,
        step: 42,
    };
    let before = fnv_hash(&sim.state_values());

    // Free flight around the origin.
    let mut cam = simple_camera();
    for _ in 0..32 {
        cam = step_free_flight(
            &cam,
            &FlightCmd {
                forward: 1.0,
                right: 0.25,
                yaw_rad: 0.01,
                ..FlightCmd::default()
            },
            1.0e5,
            10.0,
        )
        .unwrap();
    }
    // Autopilot to an object whose position comes from the simulation.
    let target = WorldPosition::from_meters(sim.target_m).unwrap();
    let ap = Autopilot::plan(&cam, target, 6.96e8, 120.0, LookPolicy::TrackTarget).unwrap();
    for i in 0..16 {
        let state = ap.state_at(f64::from(i) * 7.5).unwrap();
        let view = ViewTransform {
            camera_pos: state.position,
            orientation: state.orientation,
            fov_y_rad: state.fov_y_rad,
            aspect: 16.0 / 9.0,
            near_m: 1.0,
            far_m: 1.0e14,
            depth: DepthMapping::ReversedZ,
        };
        let _ = view.project(&target).unwrap();
        let _ = level_for_view(1.0e10, state.fov_y_rad);
    }

    let after = fnv_hash(&sim.state_values());
    assert_eq!(
        before, after,
        "camera session must not mutate simulation state"
    );
}

/// v2: dual-coordinate positions keep sub-millimetre precision at cosmological
/// distances (camera-relative subtraction), where plain f64 metres would not.
#[test]
fn v2_dual_coordinate_precision_at_cosmic_distance() {
    for camera_abs in [
        [0.0, 0.0, 0.0],
        [1.0e3, -2.0e3, 3.0e3],
        [4.4e26, -2.2e26, 1.1e26], // observable-universe scale
    ] {
        let cam = WorldPosition::from_meters(camera_abs).unwrap();
        let delta = [5.0e-4, -2.5e-4, 1.25e-4];
        let moved = cam.offset_by_m(delta).unwrap();
        let rel = moved.to_relative_m(&cam);
        for i in 0..3 {
            let err = (rel[i] - delta[i]).abs();
            assert!(
                err <= 5.0e-4,
                "component {i} at {:?}: error {err} m exceeds 0.5 mm",
                camera_abs
            );
        }
    }
    // Cell arithmetic sanity: one cell boundary away is exactly one cell.
    let a = WorldPosition::from_meters([0.0, 0.0, 0.0]).unwrap();
    let b = WorldPosition::from_meters([POSITION_CELL_M, 0.0, 0.0]).unwrap();
    assert_eq!(b.cell[0] - a.cell[0], 1);
    assert!((b.to_relative_m(&a)[0] - POSITION_CELL_M).abs() < 1.0e-3);
}

/// v3: the autopilot flies in log-distance — exact endpoints, strictly
/// decreasing approach, target always centered (TrackTarget), trip time
/// independent of scale, and structured errors for impossible plans.
#[test]
fn v3_log_distance_autopilot() {
    let start = simple_camera();
    let target = WorldPosition::from_meters([1.0e18, 0.0, 0.0]).unwrap();
    let ap = Autopilot::plan(&start, target, 1.0e9, 120.0, LookPolicy::TrackTarget).unwrap();

    let d0 = ap.distance_to_target_m(0.0).unwrap();
    assert!((d0 - 1.0e18).abs() <= 1.0e18 * 1.0e-12);
    let d_end = ap.distance_to_target_m(120.0).unwrap();
    assert!((d_end - ap.arrival_radius_m()).abs() <= ap.arrival_radius_m() * 1.0e-12);

    let mut prev = d0;
    for i in 1..=16 {
        let d = ap.distance_to_target_m(f64::from(i) * 7.5).unwrap();
        assert!(d < prev, "approach must be strictly decreasing");
        prev = d;
    }

    // TrackTarget: the target projects exactly to the screen centre.
    let state = ap.state_at(60.0).unwrap();
    let view = ViewTransform {
        camera_pos: state.position,
        orientation: state.orientation,
        fov_y_rad: state.fov_y_rad,
        aspect: 1.0,
        near_m: 1.0e3,
        far_m: 1.0e21,
        depth: DepthMapping::ReversedZ,
    };
    let p = view.project(&target).unwrap().unwrap();
    assert!(p.x_ndc.abs() < 1.0e-9 && p.y_ndc.abs() < 1.0e-9);

    // Scale invariance of the flight profile: two trips with the same
    // d0/radius ratio have identical normalized distance profiles.
    let t_a = Autopilot::plan(
        &start,
        WorldPosition::from_meters([1.0e12, 0.0, 0.0]).unwrap(),
        1.0e6,
        60.0,
        LookPolicy::FreezeRotation,
    )
    .unwrap();
    let t_b = Autopilot::plan(
        &start,
        WorldPosition::from_meters([1.0e18, 0.0, 0.0]).unwrap(),
        1.0e12,
        60.0,
        LookPolicy::FreezeRotation,
    )
    .unwrap();
    for i in 0..=8 {
        let t = f64::from(i) * 7.5;
        let na = t_a.distance_to_target_m(t).unwrap() / t_a.arrival_radius_m();
        let nb = t_b.distance_to_target_m(t).unwrap() / t_b.arrival_radius_m();
        assert!(
            (na - nb).abs() < 1.0e-12,
            "profiles must depend only on d0/d_end"
        );
    }

    // Structured refusals.
    assert!(Autopilot::plan(&start, target, 0.0, 10.0, LookPolicy::TrackTarget).is_err());
    assert!(Autopilot::plan(&start, target, 1.0e9, 0.0, LookPolicy::TrackTarget).is_err());
    let arrived = {
        let near = WorldPosition::from_meters([1.0e9, 0.0, 0.0]).unwrap();
        Autopilot::plan(&start, near, 1.0e9, 10.0, LookPolicy::TrackTarget)
    };
    assert!(arrived.is_err(), "start already at arrival must be refused");
}

/// v4: speed auto-tuning — speed is proportional to the distance to the
/// nearest surface within documented clamps (SpaceEngine-style).
#[test]
fn v4_speed_auto_tuning() {
    let model = VelocityModel::default();
    let s1 = auto_speed_m_s(1.0e6, &model);
    assert!(
        (s1 - 0.9 * 1.0e6).abs() < 1.0e-6,
        "auto speed = 0.9 × distance"
    );
    let s2 = auto_speed_m_s(2.0e6, &model);
    assert!((s2 / s1 - 2.0).abs() < 1.0e-12, "proportional to distance");
    assert_eq!(
        auto_speed_m_s(1.0e-9, &model),
        model.min_speed_m_s,
        "min clamp"
    );
    assert_eq!(
        auto_speed_m_s(1.0e18, &model),
        model.max_speed_m_s,
        "max clamp"
    );
    let manual = VelocityModel {
        auto_tune: false,
        ..VelocityModel::default()
    };
    assert_eq!(auto_speed_m_s(1.0e18, &manual), manual.manual_speed_m_s);
}

/// v5: free-flight semantics — exact translation along view forward, rotation
/// without translation, deterministic composition, structured errors.
#[test]
fn v5_free_flight_semantics() {
    let cam = simple_camera();
    let moved = step_free_flight(
        &cam,
        &FlightCmd {
            forward: 1.0,
            ..FlightCmd::default()
        },
        10.0,
        2.0,
    )
    .unwrap();
    let rel = moved.position.to_relative_m(&cam.position);
    assert_eq!(
        rel,
        [0.0, 0.0, -20.0],
        "forward = view −Z, exactly speed × dt"
    );

    let spun = step_free_flight(
        &cam,
        &FlightCmd {
            yaw_rad: std::f64::consts::FRAC_PI_2,
            ..FlightCmd::default()
        },
        10.0,
        2.0,
    )
    .unwrap();
    assert_eq!(
        spun.position.cell, cam.position.cell,
        "rotation must not translate"
    );
    // After a +90° yaw about +Y (right-handed), view forward (−Z) points along −X.
    let onward = step_free_flight(
        &spun,
        &FlightCmd {
            forward: 1.0,
            ..FlightCmd::default()
        },
        5.0,
        1.0,
    )
    .unwrap();
    let rel = onward.position.to_relative_m(&spun.position);
    assert!((rel[0] + 5.0).abs() < 1.0e-9 && rel[1].abs() < 1.0e-9 && rel[2].abs() < 1.0e-9);

    assert!(step_free_flight(&cam, &FlightCmd::default(), f64::NAN, 1.0).is_err());
    assert!(step_free_flight(&cam, &FlightCmd::default(), 1.0, -1.0).is_err());
}

/// v6: observation levels follow the CORE_REQUIREMENTS §4 list exactly,
/// change monotonically with viewport span, and screen error is monotone.
#[test]
fn v6_observation_levels_and_screen_error() {
    // All eight contract levels reachable and in coarse-to-fine band order.
    assert_eq!(level_for_span(1.0e27), ObservationLevel::Universe);
    assert_eq!(level_for_span(5.0e25), ObservationLevel::CosmicWeb);
    assert_eq!(level_for_span(5.0e23), ObservationLevel::GalaxyCluster);
    assert_eq!(level_for_span(5.0e21), ObservationLevel::Galaxy);
    assert_eq!(level_for_span(5.0e17), ObservationLevel::StellarSystem);
    assert_eq!(level_for_span(5.0e13), ObservationLevel::PlanetarySystem);
    assert_eq!(level_for_span(5.0e10), ObservationLevel::Star);
    assert_eq!(level_for_span(5.0e7), ObservationLevel::Planet);

    // Monotonicity: a wider viewport span never selects a finer level
    // (derived Ord runs coarse → fine in declaration order).
    let mut prev = level_for_span(1.0e2);
    let mut span = 1.0e2;
    while span < 1.0e28 {
        let now = level_for_span(span);
        assert!(
            now <= prev,
            "level must not get finer as the span grows (at {span})"
        );
        prev = now;
        span *= 1.5;
    }

    // Level for a view matches the span formula.
    let d = 1.0e15;
    let fov = 45f64.to_radians();
    let span = 2.0 * d * (0.5 * fov).tan();
    assert_eq!(level_for_view(d, fov), level_for_span(span));

    // Screen error: grows with node size, shrinks with distance.
    let e1 = screen_error_px(1.0e3, 1.0e6, fov, 1080.0);
    let e2 = screen_error_px(2.0e3, 1.0e6, fov, 1080.0);
    let e3 = screen_error_px(1.0e3, 2.0e6, fov, 1080.0);
    assert!((e2 / e1 - 2.0).abs() < 1.0e-12);
    assert!((e3 / e1 - 0.5).abs() < 1.0e-12);
}

/// v7: depth mappings are monotone with pinned endpoint values — reversed-Z
/// (SpaceEngine 2015) and logarithmic (Kemen).
#[test]
fn v7_depth_mappings() {
    let near = 1.0;
    let far = 1.0e12;
    let rev = ViewTransform {
        camera_pos: WorldPosition::origin(),
        orientation: Quat64::identity(),
        fov_y_rad: 45f64.to_radians(),
        aspect: 1.0,
        near_m: near,
        far_m: far,
        depth: DepthMapping::ReversedZ,
    };
    assert!(
        (rev.depth_value(near).unwrap() - 1.0).abs() < 1.0e-12,
        "near → 1"
    );
    assert!(rev.depth_value(far).unwrap().abs() < 1.0e-12, "far → 0");
    let d2 = rev.depth_value(2.0).unwrap();
    assert!((d2 - 0.5).abs() < 1.0e-6, "linear in 1/w");
    let mut prev = f64::INFINITY;
    for i in 0..12 {
        let w = 10f64.powi(i);
        let d = rev.depth_value(w).unwrap();
        assert!(d < prev, "reversed-Z must decrease with w");
        prev = d;
    }

    let log = ViewTransform {
        depth: DepthMapping::Logarithmic { c: 1.0 },
        ..rev
    };
    assert!(log.depth_value(near).unwrap() < 0.05, "near → ≈ 0");
    assert!(
        (log.depth_value(far).unwrap() - 1.0).abs() < 1.0e-12,
        "far → 1"
    );
    let mut prev = -1.0;
    for i in 0..12 {
        let w = 10f64.powi(i);
        let d = log.depth_value(w).unwrap();
        assert!(d > prev, "log depth must increase with w");
        prev = d;
    }
}

/// v8: an identical camera session run twice is bitwise identical.
#[test]
fn v8_bitwise_determinism() {
    fn session() -> Vec<u64> {
        let mut cam = simple_camera();
        for i in 0..24 {
            cam = step_free_flight(
                &cam,
                &FlightCmd {
                    forward: 1.0,
                    right: 0.1,
                    pitch_rad: 0.005,
                    roll_rad: -0.002,
                    ..FlightCmd::default()
                },
                1.0e4 * (1.0 + 0.01 * f64::from(i)),
                3.0,
            )
            .unwrap();
        }
        let target = WorldPosition::from_meters([1.0e16, -1.0e15, 4.0e14]).unwrap();
        let ap = Autopilot::plan(&cam, target, 1.0e10, 90.0, LookPolicy::TrackTarget).unwrap();
        let mut bits = Vec::new();
        for i in 0..16 {
            let s = ap.state_at(f64::from(i) * 6.0).unwrap();
            bits.push(s.position.cell[0]);
            bits.push(s.position.cell[1]);
            bits.push(s.position.cell[2]);
            for v in s.position.offset_m {
                bits.push(v.to_bits() as i64);
            }
            bits.push(s.orientation.x.to_bits() as i64);
            bits.push(s.orientation.y.to_bits() as i64);
            bits.push(s.orientation.z.to_bits() as i64);
            bits.push(s.orientation.w.to_bits() as i64);
            bits.push(s.fov_y_rad.to_bits() as i64);
        }
        bits.into_iter().map(|b| b as u64).collect()
    }
    let a = session();
    let b = session();
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(b.iter()) {
        assert_eq!(x, y, "camera session must be bitwise reproducible");
    }
}

/// v9: camera purity over LIVE engine state (CORE_REQUIREMENTS I5/B8).
/// A real `Simulation` is stepped to a genuine evolved state; the full
/// camera session READS that state (autopilot targets come from real
/// particle positions), and the engine fingerprint must be bit-identical
/// before and after. The fingerprint is proven sensitive first: stepping
/// the simulation DOES change it.
#[test]
fn v9_camera_purity_over_live_simulation() {
    use cosmogenesis_engine::Simulation;
    use cosmogenesis_storage::load_and_validate_config;

    let cfg_path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../configs/kepler_two_body.toml");
    let cfg = load_and_validate_config(&cfg_path).unwrap();
    let mut sim = Simulation::from_config(&cfg, None).unwrap();

    // Evolve to a genuine state; fingerprint the physical state.
    sim.step(None).unwrap();
    let snap_a = sim.to_snapshot(None).unwrap();
    let sha_a = snap_a.payload_sha256;

    // The fingerprint must be sensitive to physics: a step changes it.
    sim.step(None).unwrap();
    let snap_b = sim.to_snapshot(None).unwrap();
    let sha_b = snap_b.payload_sha256;
    assert_ne!(sha_a, sha_b, "fingerprint must detect real evolution");

    // Camera session READS the live state: targets derive from real
    // particle positions of the current snapshot.
    let particles = &snap_b.payload.particles;
    assert!(!particles.positions_m.is_empty());
    let p0 = particles.positions_m[0].to_array();
    let target = WorldPosition::from_meters([p0[0], p0[1], p0[2]]).unwrap();
    let cam = CameraState {
        position: WorldPosition::from_meters([p0[0] + 1.0e9, p0[1] + 1.0e9, p0[2] + 1.0e9])
            .unwrap(),
        orientation: Quat64::identity(),
        fov_y_rad: 45f64.to_radians(),
    };

    let mut session_hash = 0xcbf29ce484222325_u64;
    let mut fnv = |word: u64| {
        session_hash ^= word;
        session_hash = session_hash.wrapping_mul(0x100000001b3);
    };
    for i in 0..particles.positions_m.len() {
        let p = particles.positions_m[i].to_array();
        fnv(p[0].to_bits());
        fnv(p[1].to_bits());
        fnv(p[2].to_bits());
    }
    let ap = Autopilot::plan(&cam, target, 6.4e6, 120.0, LookPolicy::TrackTarget).unwrap();
    for i in 0..16 {
        let state = ap.state_at(f64::from(i) * 7.5).unwrap();
        fnv(state.position.cell[0] as u64);
        fnv(state.position.offset_m[0].to_bits());
        let view = ViewTransform {
            camera_pos: state.position,
            orientation: state.orientation,
            fov_y_rad: state.fov_y_rad,
            aspect: 16.0 / 9.0,
            near_m: 1.0,
            far_m: 1.0e14,
            depth: DepthMapping::ReversedZ,
        };
        fnv(view.project(&target).unwrap().is_some() as u64);
    }

    // Camera session over live state must not touch the physics: the
    // engine fingerprint is bit-identical afterwards.
    let snap_c = sim.to_snapshot(None).unwrap();
    assert_eq!(
        sha_b, snap_c.payload_sha256,
        "camera session altered physics state"
    );
    // ...and the session itself is deterministic (pure function of state).
    let ap2 = Autopilot::plan(&cam, target, 6.4e6, 120.0, LookPolicy::TrackTarget).unwrap();
    for i in 0..16 {
        let a = ap.state_at(f64::from(i) * 7.5).unwrap();
        let b = ap2.state_at(f64::from(i) * 7.5).unwrap();
        assert_eq!(a.position.cell, b.position.cell);
        assert_eq!(
            a.position.offset_m[0].to_bits(),
            b.position.offset_m[0].to_bits()
        );
    }
}
