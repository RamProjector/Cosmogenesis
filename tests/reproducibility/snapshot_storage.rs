//! Integration tests for `cosmogenesis-storage` covering roadmap benchmarks
//! `R4` (snapshot DTO bit-exact round-trip; live `ChaCha20Rng` 1,000-draw
//! continuation is added in Slice 2B alongside `rand_chacha`) and `R5`
//! (version, checksum, corruption rejection, and crash-safe atomic writes).

use std::{
    collections::BTreeMap,
    f64::consts::{E, FRAC_1_PI, LN_2, PI, SQRT_2},
    fs,
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

use cosmogenesis_core::{
    CoordinateFrame, HubbleRate, InitialConditionClass, Mass, MatterKind, ModelKind, ParticleId,
    ScaleFactor, StepCount, Vec3,
};
use cosmogenesis_cosmology::{CosmologyParams, cosmic_age};
use cosmogenesis_storage::{
    ParticleSetV1, RngStateV1, SNAPSHOT_FORMAT_VERSION, SnapshotEnvelopeV1, SnapshotMetadataV1,
    SnapshotPayloadV1, SnapshotStateV1, StorageError, VelocityConventionV1, WritePolicy,
    backup_path_for, canonical_json_bytes, is_valid_sha256_hex, load_and_validate_config,
    load_snapshot, parse_and_verify_snapshot, save_snapshot, sha256_hex,
};

static DIR_COUNTER: AtomicU64 = AtomicU64::new(0);

struct TempDir {
    path: PathBuf,
}

impl TempDir {
    fn new(label: &str) -> Self {
        let id = DIR_COUNTER.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "cosmogenesis-storage-test-{label}-{}-{id}",
            std::process::id()
        ));
        fs::create_dir_all(&path).unwrap();
        Self { path }
    }

    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

fn sample_comoving_payload(step: u64, note: Option<&str>) -> SnapshotPayloadV1 {
    let cosmology = CosmologyParams::planck_2018_flat_reference().unwrap();
    let a = ScaleFactor::new(1.0 / 51.0).unwrap();
    let t = cosmic_age(&cosmology, a).unwrap();
    let box_l = 10.0 * cosmogenesis_core::constants::MEGAPARSEC_M;

    let mut model_kinds = BTreeMap::new();
    model_kinds.insert("cosmology".to_owned(), ModelKind::Dynamical);
    model_kinds.insert("gravity".to_owned(), ModelKind::Demonstration);

    let particles = ParticleSetV1::new(
        vec![ParticleId::new(0), ParticleId::new(1), ParticleId::new(7)],
        vec![
            Mass::from_kg(1.988_41e40).unwrap(),
            Mass::from_kg(PI * 1.0e39).unwrap(),
            Mass::from_kg(-0.0).unwrap(), // normalized to +0.0 for TestParticle
        ],
        vec![
            Vec3::try_new(-0.0, box_l * (1.0 / 3.0), box_l * FRAC_1_PI).unwrap(),
            Vec3::try_new(box_l * LN_2, box_l * 0.5, box_l * (SQRT_2 - 1.0)).unwrap(),
            Vec3::try_new(1.234_567_890_123_456_7e15, 0.0, box_l * 0.999_999_999_9).unwrap(),
        ],
        vec![
            Vec3::try_new(-1.234_567_890_123_456_7e4, E * 1e3, -0.0).unwrap(),
            Vec3::try_new(9.876_543_210_987_654e2, -SQRT_2 * 1e5, 42.125).unwrap(),
            Vec3::ZERO,
        ],
        vec![
            MatterKind::DarkMatter,
            MatterKind::Baryonic,
            MatterKind::TestParticle,
        ],
        Some(box_l),
    )
    .unwrap();

    let mut seed = [0u8; 32];
    for (i, byte) in seed.iter_mut().enumerate() {
        *byte = (i as u8).wrapping_mul(17).wrapping_add(3);
    }

    SnapshotPayloadV1 {
        metadata: SnapshotMetadataV1 {
            subgrid_states: Vec::new(),
            subgrid_pending_s_bits: Vec::new(),
            universe_name: "planck_2018_storage_test".to_owned(),
            config_sha256: sha256_hex(b"sample-config"),
            initial_condition_class: InitialConditionClass::Demonstration,
            model_kinds,
            notes: note.map(str::to_owned),
        },
        cosmology,
        state: SnapshotStateV1 {
            step: StepCount::new(step),
            cosmic_time: Some(t),
            scale_factor: a,
            coordinate_frame: CoordinateFrame::ComovingPeriodic,
            box_size_m: Some(box_l),
            velocity_convention: VelocityConventionV1::CanonicalComoving,
            code_units_si: None,
            softening_breach_active: false,
            softening_breach_steps: 0,
        },
        rng: RngStateV1::chacha20(seed, 0x0123_4567_89ab_cdef, u128::MAX - 7, Some(42)),
        particles,
        events_state: Vec::new(),
    }
}

fn assert_payload_bit_identical(a: &SnapshotPayloadV1, b: &SnapshotPayloadV1) {
    assert_eq!(a.metadata, b.metadata);
    assert_eq!(a.rng, b.rng);
    assert_eq!(a.state.step, b.state.step);
    assert_eq!(a.state.coordinate_frame, b.state.coordinate_frame);
    assert_eq!(a.state.velocity_convention, b.state.velocity_convention);
    assert_eq!(
        a.state.scale_factor.get().to_bits(),
        b.state.scale_factor.get().to_bits()
    );
    assert_eq!(
        a.state.cosmic_time.map(|t| t.as_seconds().to_bits()),
        b.state.cosmic_time.map(|t| t.as_seconds().to_bits())
    );
    assert_eq!(
        a.state.box_size_m.map(f64::to_bits),
        b.state.box_size_m.map(f64::to_bits)
    );
    assert_eq!(
        a.cosmology.h0().as_inv_seconds().to_bits(),
        b.cosmology.h0().as_inv_seconds().to_bits()
    );
    assert_eq!(
        a.cosmology.omega_r().get().to_bits(),
        b.cosmology.omega_r().get().to_bits()
    );
    assert_eq!(
        a.cosmology.omega_lambda().get().to_bits(),
        b.cosmology.omega_lambda().get().to_bits()
    );

    assert_eq!(a.particles.ids, b.particles.ids);
    assert_eq!(a.particles.kinds, b.particles.kinds);
    for (ma, mb) in a
        .particles
        .masses_kg
        .iter()
        .zip(b.particles.masses_kg.iter())
    {
        assert_eq!(ma.as_kg().to_bits(), mb.as_kg().to_bits());
    }
    for (pa, pb) in a
        .particles
        .positions_m
        .iter()
        .zip(b.particles.positions_m.iter())
    {
        for axis in 0..3 {
            assert_eq!(pa.to_array()[axis].to_bits(), pb.to_array()[axis].to_bits());
        }
    }
    for (va, vb) in a
        .particles
        .velocities_m_s
        .iter()
        .zip(b.particles.velocities_m_s.iter())
    {
        for axis in 0..3 {
            assert_eq!(va.to_array()[axis].to_bits(), vb.to_array()[axis].to_bits());
        }
    }
}

fn list_entries(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

#[test]
fn r4_bit_exact_snapshot_round_trip_pretty_and_compact() {
    let dir = TempDir::new("r4-roundtrip");
    let payload = sample_comoving_payload(12, Some("initial checkpoint"));
    let envelope = SnapshotEnvelopeV1::seal(payload.clone()).unwrap();
    assert_eq!(envelope.format_version, SNAPSHOT_FORMAT_VERSION);
    assert!(is_valid_sha256_hex(&envelope.payload_sha256));

    // Confirm payload digest matches direct SHA-256 of compact canonical JSON.
    let canonical = canonical_json_bytes(&payload, "test").unwrap();
    assert_eq!(envelope.payload_sha256, sha256_hex(&canonical));

    let pretty_path = dir.path().join("snap_pretty.json");
    let compact_path = dir.path().join("snap_compact.json");

    let out_p = save_snapshot(&pretty_path, &envelope, WritePolicy::CreateNew, true).unwrap();
    let out_c = save_snapshot(&compact_path, &envelope, WritePolicy::CreateNew, false).unwrap();
    assert_eq!(out_p.payload_sha256, out_c.payload_sha256);
    assert!(out_p.bytes_written > out_c.bytes_written);
    assert!(out_p.backup_path.is_none());

    let loaded_p = load_snapshot(&pretty_path).unwrap();
    let loaded_c = load_snapshot(&compact_path).unwrap();
    assert_payload_bit_identical(&payload, &loaded_p.payload);
    assert_payload_bit_identical(&payload, &loaded_c.payload);
    assert_eq!(loaded_p, loaded_c);

    // Check RNG parts decoded losslessly including u128 word_pos and stream.
    let (seed, stream, word_pos) = loaded_p.payload.rng.to_chacha20_parts().unwrap();
    assert_eq!(stream, 0x0123_4567_89ab_cdef);
    assert_eq!(word_pos, u128::MAX - 7);
    assert_eq!(seed[0], 3);
    assert_eq!(seed[31], 31u8.wrapping_mul(17).wrapping_add(3));
}

#[test]
fn r4_isolated_and_de_sitter_none_cosmic_time() {
    let h0 = HubbleRate::positive_km_s_mpc(70.0).unwrap();
    let cosmology = CosmologyParams::de_sitter(h0).unwrap();
    let payload = SnapshotPayloadV1 {
        metadata: SnapshotMetadataV1 {
            subgrid_states: Vec::new(),
            subgrid_pending_s_bits: Vec::new(),
            universe_name: "empty_de_sitter".to_owned(),
            config_sha256: sha256_hex(b"ds"),
            initial_condition_class: InitialConditionClass::AnalyticBenchmark,
            model_kinds: BTreeMap::new(),
            notes: None,
        },
        cosmology,
        state: SnapshotStateV1 {
            step: StepCount::new(0),
            cosmic_time: None,
            scale_factor: ScaleFactor::PRESENT,
            coordinate_frame: CoordinateFrame::IsolatedCartesian,
            box_size_m: None,
            velocity_convention: VelocityConventionV1::Proper,
            code_units_si: None,
            softening_breach_active: false,
            softening_breach_steps: 0,
        },
        rng: RngStateV1::chacha20([0u8; 32], 0, 0, None),
        particles: ParticleSetV1::empty(),
        events_state: Vec::new(),
    };
    let env = SnapshotEnvelopeV1::seal(payload.clone()).unwrap();
    let raw = serde_json::to_string_pretty(&env).unwrap();
    let loaded = parse_and_verify_snapshot(&raw).unwrap();
    assert_eq!(loaded.payload, payload);
    assert!(loaded.payload.particles.is_empty());
    assert_eq!(loaded.payload.particles.total_mass_kg(), 0.0);
}

#[test]
fn r5_rejects_version_checksum_and_corruption() {
    let env = SnapshotEnvelopeV1::seal(sample_comoving_payload(3, None)).unwrap();
    let raw = serde_json::to_string_pretty(&env).unwrap();

    // 1. Future format_version with an unknown extra field yields UnsupportedSnapshotVersion first.
    let v2 = raw
        .replacen("\"format_version\": 1", "\"format_version\": 2", 1)
        .replacen(
            "\"software_version\":",
            "\"future_v2_field\": true,\n  \"software_version\":",
            1,
        );
    assert!(matches!(
        parse_and_verify_snapshot(&v2),
        Err(StorageError::UnsupportedSnapshotVersion {
            found: 2,
            expected: 1
        })
    ));

    // 2. Single-character payload modification triggers ChecksumMismatch.
    let tampered = raw.replacen("planck_2018_storage_test", "planck_2018_storage_tesT", 1);
    assert!(matches!(
        parse_and_verify_snapshot(&tampered),
        Err(StorageError::ChecksumMismatch { .. })
    ));

    // 3. Modifying a numeric particle coordinate outside the box also reports ChecksumMismatch first.
    let tampered_coord = raw.replacen("42.125", "42.12500000000001", 1);
    assert!(matches!(
        parse_and_verify_snapshot(&tampered_coord),
        Err(StorageError::ChecksumMismatch { .. })
    ));

    // 4. Flipping one hex digit in payload_sha256 triggers ChecksumMismatch.
    let mut bad_hash = env.payload_sha256.clone();
    let replacement = if bad_hash.starts_with('0') { "1" } else { "0" };
    bad_hash.replace_range(0..1, replacement);
    let flipped = raw.replacen(&env.payload_sha256, &bad_hash, 1);
    assert!(matches!(
        parse_and_verify_snapshot(&flipped),
        Err(StorageError::ChecksumMismatch { .. })
    ));

    // 5. Uppercase or truncated checksum triggers InvalidChecksumFormat.
    let upper = raw.replacen(&env.payload_sha256, &env.payload_sha256.to_uppercase(), 1);
    assert!(matches!(
        parse_and_verify_snapshot(&upper),
        Err(StorageError::InvalidChecksumFormat {
            field: "payload_sha256"
        })
    ));

    // 6. Wrong checksum algorithm.
    let bad_alg = raw.replacen("\"sha256\"", "\"md5\"", 1);
    assert!(matches!(
        parse_and_verify_snapshot(&bad_alg),
        Err(StorageError::UnsupportedChecksumAlgorithm { .. })
    ));

    // 7. NaN literal in JSON.
    let with_nan = raw.replacen("42.125", "NaN", 1);
    assert!(matches!(
        parse_and_verify_snapshot(&with_nan),
        Err(StorageError::SnapshotParse(_))
    ));

    // 8. Unknown field in strict v1 envelope.
    let extra = raw.replacen(
        "\"software_version\":",
        "\"unexpected_key\": 123,\n  \"software_version\":",
        1,
    );
    assert!(matches!(
        parse_and_verify_snapshot(&extra),
        Err(StorageError::SnapshotParse(_))
    ));

    // 9. Truncated JSON.
    assert!(matches!(
        parse_and_verify_snapshot(&raw[..raw.len() / 2]),
        Err(StorageError::SnapshotParse(_))
    ));

    // 10. Inconsistent t_cmb_0 vs omega_r (rejected during serde deserialization via TryFrom before checksum check).
    let bad_cmb_raw = raw.replacen("2.72548", "3.0", 1);
    assert!(matches!(
        parse_and_verify_snapshot(&bad_cmb_raw),
        Err(StorageError::SnapshotParse(_))
    ));
}

#[test]
fn r5_rejects_semantic_payload_violations_even_with_valid_checksum() {
    fn round_trip_forged(payload: &SnapshotPayloadV1) -> Result<SnapshotEnvelopeV1, StorageError> {
        let digest = sha256_hex(&canonical_json_bytes(payload, "forged").unwrap());
        let env = SnapshotEnvelopeV1 {
            format_version: SNAPSHOT_FORMAT_VERSION,
            software_version: "0.1.0".to_owned(),
            checksum_algorithm: "sha256".to_owned(),
            payload_sha256: digest,
            payload: payload.clone(),
        };
        let raw = serde_json::to_string(&env).unwrap();
        parse_and_verify_snapshot(&raw)
    }

    // Mismatched array lengths.
    let mut p = sample_comoving_payload(0, None);
    p.particles.kinds.pop();
    assert!(SnapshotEnvelopeV1::seal(p.clone()).is_err());
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidSnapshotPayload(_))
    ));

    // Duplicate ID.
    let mut p = sample_comoving_payload(0, None);
    p.particles.ids[1] = ParticleId::new(0);
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidSnapshotPayload(_))
    ));

    // Unsorted ID.
    let mut p = sample_comoving_payload(0, None);
    p.particles.ids.swap(1, 2);
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidSnapshotPayload(_))
    ));

    // Zero-mass DarkMatter.
    let mut p = sample_comoving_payload(0, None);
    p.particles.masses_kg[0] = Mass::from_kg(0.0).unwrap();
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidSnapshotPayload(_))
    ));

    // Non-zero-mass TestParticle.
    let mut p = sample_comoving_payload(0, None);
    p.particles.masses_kg[2] = Mass::from_kg(1.0).unwrap();
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidSnapshotPayload(_))
    ));

    // Out-of-box comoving position (x == L and x < 0).
    let mut p = sample_comoving_payload(0, None);
    let box_l = p.state.box_size_m.unwrap();
    p.particles.positions_m[0] = Vec3::try_new(box_l, 0.0, 0.0).unwrap();
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidSnapshotPayload(_))
    ));
    p.particles.positions_m[0] = Vec3::try_new(-1.0, 0.0, 0.0).unwrap();
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidSnapshotPayload(_))
    ));

    // Missing box_size_m for ComovingPeriodic.
    let mut p = sample_comoving_payload(0, None);
    p.state.box_size_m = None;
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidSnapshotPayload(_))
    ));

    // Wrong velocity convention for ComovingPeriodic.
    let mut p = sample_comoving_payload(0, None);
    p.state.velocity_convention = VelocityConventionV1::Proper;
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidSnapshotPayload(_))
    ));

    // Unexpected box_size_m for IsolatedCartesian.
    let mut p = sample_comoving_payload(0, None);
    p.state.coordinate_frame = CoordinateFrame::IsolatedCartesian;
    p.state.velocity_convention = VelocityConventionV1::Proper;
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidSnapshotPayload(_))
    ));

    // Empty universe name.
    let mut p = sample_comoving_payload(0, None);
    p.metadata.universe_name = "   ".to_owned();
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::EmptyUniverseName)
    ));

    // Invalid RNG seed_hex (uppercase / short) and non-canonical word_pos.
    let mut p = sample_comoving_payload(0, None);
    p.rng = RngStateV1::ChaCha20 {
        seed_hex: "AB".repeat(32),
        stream: 0,
        word_pos: "0".to_owned(),
        seed_u64: None,
    };
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidRngState(_))
    ));

    let mut p = sample_comoving_payload(0, None);
    p.rng = RngStateV1::ChaCha20 {
        seed_hex: "00".repeat(32),
        stream: 0,
        word_pos: "007".to_owned(),
        seed_u64: None,
    };
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::InvalidRngState(_))
    ));

    // Forbidden turnaround epoch E(a)^2 <= 0 (closed matter-only, a_turn = 2.0, query a = 2.5).
    let mut p = sample_comoving_payload(0, None);
    let h0 = HubbleRate::positive_km_s_mpc(70.0).unwrap();
    p.cosmology = CosmologyParams::new(
        h0,
        cosmogenesis_core::DensityParameter::ZERO,
        cosmogenesis_core::DensityParameter::non_negative(2.0).unwrap(),
        cosmogenesis_core::DensityParameter::new(-1.0).unwrap(),
        cosmogenesis_core::DensityParameter::ZERO,
        1e-6,
    )
    .unwrap();
    p.state.scale_factor = ScaleFactor::new(2.5).unwrap();
    p.state.cosmic_time = None;
    assert!(matches!(
        round_trip_forged(&p),
        Err(StorageError::Cosmology(_))
    ));
}

#[test]
fn r5_atomic_write_policies_and_backup_safety() {
    let dir = TempDir::new("r5-atomic");
    let snap_path = dir.path().join("checkpoint.json");
    let bak_path = backup_path_for(&snap_path);
    assert_eq!(bak_path, dir.path().join("checkpoint.json.bak"));

    let env1 = SnapshotEnvelopeV1::seal(sample_comoving_payload(1, Some("v1"))).unwrap();
    let env2 = SnapshotEnvelopeV1::seal(sample_comoving_payload(2, Some("v2"))).unwrap();
    let env3 = SnapshotEnvelopeV1::seal(sample_comoving_payload(3, Some("v3"))).unwrap();

    // 1. CreateNew succeeds once, then rejects overwrite without altering bytes or leaving temps.
    let o1 = save_snapshot(&snap_path, &env1, WritePolicy::CreateNew, true).unwrap();
    assert!(o1.backup_path.is_none());
    let bytes1 = fs::read(&snap_path).unwrap();

    let err = save_snapshot(&snap_path, &env2, WritePolicy::CreateNew, true).unwrap_err();
    assert!(matches!(err, StorageError::SnapshotAlreadyExists { .. }));
    assert_eq!(fs::read(&snap_path).unwrap(), bytes1);
    assert!(!bak_path.exists());
    assert_eq!(list_entries(dir.path()), vec!["checkpoint.json"]);

    // 2. OverwriteWithBackup rotates exact previous bytes into .bak and updates target.
    let o2 = save_snapshot(&snap_path, &env2, WritePolicy::OverwriteWithBackup, true).unwrap();
    assert_eq!(o2.backup_path.as_deref(), Some(bak_path.as_path()));
    assert_eq!(fs::read(&bak_path).unwrap(), bytes1);
    assert_eq!(load_snapshot(&snap_path).unwrap(), env2);
    assert_eq!(load_snapshot(&bak_path).unwrap(), env1);
    assert_eq!(
        list_entries(dir.path()),
        vec!["checkpoint.json", "checkpoint.json.bak"]
    );
    let bytes2 = fs::read(&snap_path).unwrap();

    // 3. Failed write (invalid checksum / invalid payload) leaves both target and .bak untouched.
    let mut bad_env = env3.clone();
    bad_env.payload_sha256 = "0".repeat(64);
    let err =
        save_snapshot(&snap_path, &bad_env, WritePolicy::OverwriteWithBackup, true).unwrap_err();
    assert!(matches!(err, StorageError::ChecksumMismatch { .. }));
    assert_eq!(fs::read(&snap_path).unwrap(), bytes2);
    assert_eq!(fs::read(&bak_path).unwrap(), bytes1);
    assert_eq!(
        list_entries(dir.path()),
        vec!["checkpoint.json", "checkpoint.json.bak"]
    );

    // 4. Overwrite replaces target without altering existing .bak.
    let o3 = save_snapshot(&snap_path, &env3, WritePolicy::Overwrite, false).unwrap();
    assert!(o3.backup_path.is_none());
    assert_eq!(load_snapshot(&snap_path).unwrap(), env3);
    assert_eq!(fs::read(&bak_path).unwrap(), bytes1);

    // 5. Directory destination and nonexistent parent fail cleanly.
    assert!(save_snapshot(dir.path(), &env3, WritePolicy::Overwrite, true).is_err());
    let missing_parent = dir.path().join("no_such_dir").join("snap.json");
    assert!(matches!(
        save_snapshot(&missing_parent, &env3, WritePolicy::CreateNew, true),
        Err(StorageError::Io { .. })
    ));
}

#[test]
fn r5_default_universe_config_loads_and_hashes_deterministically() {
    let cfg_path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../configs/default_universe.toml");
    let v1 = load_and_validate_config(&cfg_path).unwrap();
    let v2 = load_and_validate_config(&cfg_path).unwrap();
    assert!(is_valid_sha256_hex(&v1.config_sha256));
    assert_eq!(v1.config_sha256, v2.config_sha256);
    assert_eq!(v1.metadata.name, "planck_2018_flat_lcdm_reference");
}
