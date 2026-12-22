//! Snapshot summary statistics (`cosmogenesis stats`) and atomic export
//! (`cosmogenesis export`) helpers.

use std::{fmt::Write as _, path::Path};

use cosmogenesis_core::{CoordinateFrame, InitialConditionClass, MatterKind};
use cosmogenesis_cosmology::{
    deceleration_parameter, density_parameters_at, dimensionless_hubble, hubble_rate, redshift,
};
use cosmogenesis_gravity::{
    CodeUnits, ComovingState, GravState, IsolatedDirectSolver, PlummerSoftening,
    compute_comoving_diagnostics, compute_isolated_diagnostics, vec3_norm,
};
use cosmogenesis_storage::{
    SnapshotEnvelopeV1, VelocityConventionV1, WritePolicy, write_bytes_atomic,
};
use serde::Serialize;

use crate::{
    ComovingSolverConfig, EngineError, SofteningSpec, diagnostics::compute_ngp_rms_overdensity,
};

/// Supported output formats for [`export_snapshot`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ExportFormat {
    /// CSV table of all particles in canonical SI units.
    ParticlesCsv,
    /// Pretty-printed JSON summary computed by [`compute_snapshot_stats`].
    SummaryJson,
    /// Compact canonical or pretty-printed verified JSON snapshot envelope.
    SnapshotJson {
        /// Whether to indent JSON output.
        pretty: bool,
    },
}

/// Optional gravity-potential evaluation parameters for [`compute_snapshot_stats`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StatsGravityOptions {
    /// Plummer softening specification.
    pub softening: SofteningSpec,
    /// Periodic comoving gravity solver (used for `ComovingPeriodic`).
    pub comoving_solver: ComovingSolverConfig,
}

/// Serializable summary statistics computed from a verified [`SnapshotEnvelopeV1`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SnapshotStats {
    /// Universe/run name from metadata.
    pub universe_name: String,
    /// Snapshot `payload_sha256`.
    pub payload_sha256: String,
    /// Originating `config_sha256`.
    pub config_sha256: String,
    /// Initial-condition provenance class.
    pub initial_condition_class: InitialConditionClass,
    /// Discrete step count.
    pub step: u64,
    /// Scale factor `a`.
    pub scale_factor: f64,
    /// Redshift `z`.
    pub redshift: f64,
    /// Cosmic (or simulation) time in seconds (`None` if undefined).
    pub cosmic_time_s: Option<f64>,
    /// Cosmic time in Gyr (`None` if undefined).
    pub cosmic_time_gyr: Option<f64>,
    /// Dimensionless Hubble rate `E(a)`.
    pub dimensionless_hubble: f64,
    /// Hubble rate `H(a)` in `km s⁻¹ Mpc⁻¹`.
    pub hubble_km_s_mpc: f64,
    /// Deceleration parameter `q(a)`.
    pub deceleration_parameter: f64,
    /// Dominant FLRW background component.
    pub dominant_component: String,
    /// `Ω_r(a)`.
    pub omega_r: f64,
    /// `Ω_m(a)`.
    pub omega_m: f64,
    /// `Ω_k(a)`.
    pub omega_k: f64,
    /// `Ω_Λ(a)`.
    pub omega_lambda: f64,
    /// Coordinate frame.
    pub coordinate_frame: CoordinateFrame,
    /// Stored velocity convention.
    pub velocity_convention: VelocityConventionV1,
    /// Periodic box side length in meters (`Some` iff comoving periodic).
    pub box_size_m: Option<f64>,
    /// Number of particles.
    pub particle_count: usize,
    /// Total mass in `kg`.
    pub total_mass_kg: f64,
    /// Count of particles per [`MatterKind`] (`[dark_matter, baryonic, combined_matter, test_particle]`).
    pub kind_counts: [usize; 4],
    /// Euclidean norm of total linear momentum `|P|` (isolated) or canonical
    /// momentum `|P_can|` (comoving) in `kg m s⁻¹`.
    pub momentum_norm_kg_m_s: f64,
    /// Kinetic energy `K` (isolated) or peculiar `K_pec` (comoving) in `J`.
    pub kinetic_energy_j: f64,
    /// Angular momentum norm `|L|` in `kg m² s⁻¹` (isolated only).
    pub angular_momentum_norm_kg_m2_s: Option<f64>,
    /// NGP RMS overdensity `σ_δ` (comoving only).
    pub rms_overdensity: Option<f64>,
    /// Grid resolution per side used for `rms_overdensity`.
    pub overdensity_grid_n: Option<usize>,
    /// Optional potential energy `U` (or `U_phys`) in `J` (when `gravity` requested).
    pub potential_energy_j: Option<f64>,
    /// Optional total energy `K + U` (or `K_pec + U_phys`) in `J`.
    pub total_energy_j: Option<f64>,
    /// Optional virial ratio `2 K / |U|`.
    pub virial_ratio: Option<f64>,
}

/// Computes physical and cosmological statistics for a verified snapshot.
///
/// Gravity potential evaluation (`O(N²)`) is performed only when `gravity` is
/// `Some`, keeping default `stats` calls `O(N)`.
pub fn compute_snapshot_stats(
    envelope: &SnapshotEnvelopeV1,
    gravity: Option<StatsGravityOptions>,
) -> Result<SnapshotStats, EngineError> {
    envelope.validate()?;
    let p = &envelope.payload;
    let s = &p.state;
    let c = &p.cosmology;
    let a = s.scale_factor;
    let z = redshift::from_scale_factor(a)?;
    let e_a = dimensionless_hubble(c, a)?;
    let h_a = hubble_rate(c, a)?;
    let q_a = deceleration_parameter(c, a)?;
    let om = density_parameters_at(c, a)?;

    let mut kind_counts = [0usize; 4];
    let mut p_vec = [0.0_f64; 3];
    let mut l_vec = [0.0_f64; 3];
    let mut k_j = 0.0_f64;
    let inv_a = a.get().recip();

    for i in 0..p.particles.len() {
        match p.particles.kinds[i] {
            MatterKind::DarkMatter => kind_counts[0] += 1,
            MatterKind::Baryonic => kind_counts[1] += 1,
            MatterKind::CombinedMatter => kind_counts[2] += 1,
            MatterKind::TestParticle => kind_counts[3] += 1,
        }
        let m = p.particles.masses_kg[i].as_kg();
        if m == 0.0 {
            continue;
        }
        let r = p.particles.positions_m[i].to_array();
        let v = p.particles.velocities_m_s[i].to_array();
        match (s.coordinate_frame, s.velocity_convention) {
            (CoordinateFrame::IsolatedCartesian, _) => {
                for k in 0..3 {
                    p_vec[k] += m * v[k];
                }
                l_vec[0] += m * (r[1] * v[2] - r[2] * v[1]);
                l_vec[1] += m * (r[2] * v[0] - r[0] * v[2]);
                l_vec[2] += m * (r[0] * v[1] - r[1] * v[0]);
                k_j += 0.5 * m * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
            }
            (CoordinateFrame::ComovingPeriodic, VelocityConventionV1::CanonicalComoving) => {
                for k in 0..3 {
                    p_vec[k] += m * v[k];
                }
                let vx = v[0] * inv_a;
                let vy = v[1] * inv_a;
                let vz = v[2] * inv_a;
                k_j += 0.5 * m * (vx * vx + vy * vy + vz * vz);
            }
            (CoordinateFrame::ComovingPeriodic, VelocityConventionV1::Peculiar) => {
                let a_val = a.get();
                for k in 0..3 {
                    p_vec[k] += m * (a_val * v[k]);
                }
                k_j += 0.5 * m * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
            }
            (CoordinateFrame::ComovingPeriodic, VelocityConventionV1::Proper) => {
                unreachable!("validated above")
            }
        }
    }

    let (rms_overdensity, overdensity_grid_n) = if let (
        CoordinateFrame::ComovingPeriodic,
        Some(box_m),
    ) = (s.coordinate_frame, s.box_size_m)
    {
        match compute_ngp_rms_overdensity(
            box_m,
            p.particles.len(),
            p.particles
                .masses_kg
                .iter()
                .zip(&p.particles.positions_m)
                .map(|(m, pos)| (m.as_kg(), pos.to_array())),
        ) {
            Some((sig, ng)) => (Some(sig), Some(ng)),
            None => (None, None),
        }
    } else {
        (None, None)
    };

    let (potential_energy_j, total_energy_j, virial_ratio) = if let Some(gopt) = gravity {
        let eps_m = gopt.softening.resolve_meters(
            s.coordinate_frame,
            s.box_size_m,
            p.particles.len(),
            p.metadata.initial_condition_class,
        )?;
        match s.coordinate_frame {
            CoordinateFrame::IsolatedCartesian => {
                let units = match s.code_units_si {
                    Some([l, m, t]) => CodeUnits::new(l, m, t)?,
                    None => CodeUnits::from_si_particles_exact_roundtrip(
                        &p.particles.masses_kg,
                        &p.particles.positions_m,
                    )?,
                };
                let t = s.cosmic_time.unwrap_or(cosmogenesis_core::CosmicTime::ZERO);
                let mut st = GravState::from_si(
                    units,
                    t,
                    s.step,
                    &p.particles.ids,
                    &p.particles.kinds,
                    &p.particles.masses_kg,
                    &p.particles.positions_m,
                    &p.particles.velocities_m_s,
                )?;
                let solver =
                    IsolatedDirectSolver::new(PlummerSoftening::from_meters(eps_m, &units)?);
                solver.evaluate(&mut st)?;
                let d = compute_isolated_diagnostics(&st)?;
                let e_scale = units.energy_j();
                (
                    Some(d.potential_energy * e_scale),
                    Some(d.total_energy * e_scale),
                    d.virial_ratio,
                )
            }
            CoordinateFrame::ComovingPeriodic => {
                let box_m = s.box_size_m.expect("validated comoving box_size_m");
                let units = match s.code_units_si {
                    Some([l, m, t]) => CodeUnits::new(l, m, t)?,
                    None => CodeUnits::from_comoving_box_exact_roundtrip(
                        box_m,
                        p.particles.total_mass_kg(),
                    )?,
                };
                let mut st = match s.velocity_convention {
                    VelocityConventionV1::CanonicalComoving => ComovingState::from_si(
                        units,
                        box_m,
                        a,
                        s.step,
                        &p.particles.ids,
                        &p.particles.kinds,
                        &p.particles.masses_kg,
                        &p.particles.positions_m,
                        &p.particles.velocities_m_s,
                    )?,
                    VelocityConventionV1::Peculiar => ComovingState::from_si_peculiar(
                        units,
                        box_m,
                        a,
                        s.step,
                        &p.particles.ids,
                        &p.particles.kinds,
                        &p.particles.masses_kg,
                        &p.particles.positions_m,
                        &p.particles.velocities_m_s,
                    )?,
                    VelocityConventionV1::Proper => unreachable!("validated above"),
                };
                let solver = gopt
                    .comoving_solver
                    .build(PlummerSoftening::from_meters(eps_m, &units)?)?;
                solver.evaluate(&mut st)?;
                let d = compute_comoving_diagnostics(&st)?;
                let e_scale = units.energy_j();
                let u_j = d.physical_potential_energy * e_scale;
                let tot_j = (d.peculiar_kinetic_energy + d.physical_potential_energy) * e_scale;
                (Some(u_j), Some(tot_j), d.virial_ratio)
            }
        }
    } else {
        (None, None, None)
    };

    Ok(SnapshotStats {
        universe_name: p.metadata.universe_name.clone(),
        payload_sha256: envelope.payload_sha256.clone(),
        config_sha256: p.metadata.config_sha256.clone(),
        initial_condition_class: p.metadata.initial_condition_class,
        step: s.step.get(),
        scale_factor: a.get(),
        redshift: z.get(),
        cosmic_time_s: s.cosmic_time.map(|t| t.as_seconds()),
        cosmic_time_gyr: s.cosmic_time.map(|t| t.as_gyr()),
        dimensionless_hubble: e_a,
        hubble_km_s_mpc: h_a.as_km_s_mpc(),
        deceleration_parameter: q_a,
        dominant_component: om.dominant().to_string(),
        omega_r: om.omega_r,
        omega_m: om.omega_m,
        omega_k: om.omega_k,
        omega_lambda: om.omega_lambda,
        coordinate_frame: s.coordinate_frame,
        velocity_convention: s.velocity_convention,
        box_size_m: s.box_size_m,
        particle_count: p.particles.len(),
        total_mass_kg: p.particles.total_mass_kg(),
        kind_counts,
        momentum_norm_kg_m_s: vec3_norm(p_vec),
        kinetic_energy_j: k_j,
        angular_momentum_norm_kg_m2_s: (s.coordinate_frame == CoordinateFrame::IsolatedCartesian)
            .then(|| vec3_norm(l_vec)),
        rms_overdensity,
        overdensity_grid_n,
        potential_energy_j,
        total_energy_j,
        virial_ratio,
    })
}

fn matter_kind_str(kind: MatterKind) -> &'static str {
    match kind {
        MatterKind::DarkMatter => "dark_matter",
        MatterKind::Baryonic => "baryonic",
        MatterKind::CombinedMatter => "combined_matter",
        MatterKind::TestParticle => "test_particle",
    }
}

/// Atomically exports a verified snapshot to `output_path` in `format`.
pub fn export_snapshot(
    envelope: &SnapshotEnvelopeV1,
    output_path: &Path,
    format: ExportFormat,
    policy: WritePolicy,
    gravity_for_summary: Option<StatsGravityOptions>,
) -> Result<usize, EngineError> {
    envelope.validate()?;
    let bytes = match format {
        ExportFormat::ParticlesCsv => {
            let parts = &envelope.payload.particles;
            let vel_tag = match envelope.payload.state.velocity_convention {
                VelocityConventionV1::Proper => "proper",
                VelocityConventionV1::Peculiar => "peculiar",
                VelocityConventionV1::CanonicalComoving => "canonical_comoving",
            };
            let mut buf = String::with_capacity(128 + parts.len().saturating_mul(160));
            let _ = writeln!(
                buf,
                "id,kind,mass_kg,x_m,y_m,z_m,vx_m_s_{vel_tag},vy_m_s_{vel_tag},vz_m_s_{vel_tag}"
            );
            for i in 0..parts.len() {
                let r = parts.positions_m[i].to_array();
                let v = parts.velocities_m_s[i].to_array();
                let _ = writeln!(
                    buf,
                    "{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                    parts.ids[i].get(),
                    matter_kind_str(parts.kinds[i]),
                    parts.masses_kg[i].as_kg(),
                    r[0],
                    r[1],
                    r[2],
                    v[0],
                    v[1],
                    v[2],
                );
            }
            buf.into_bytes()
        }
        ExportFormat::SummaryJson => {
            let stats = compute_snapshot_stats(envelope, gravity_for_summary)?;
            let mut b =
                serde_json::to_vec_pretty(&stats).map_err(|source| EngineError::Serialize {
                    context: "snapshot stats",
                    source,
                })?;
            b.push(b'\n');
            b
        }
        ExportFormat::SnapshotJson { pretty } => {
            let mut b = if pretty {
                serde_json::to_vec_pretty(envelope)
            } else {
                serde_json::to_vec(envelope)
            }
            .map_err(|source| EngineError::Serialize {
                context: "snapshot envelope",
                source,
            })?;
            if pretty {
                b.push(b'\n');
            }
            b
        }
    };
    write_bytes_atomic(output_path, &bytes, policy)?;
    Ok(bytes.len())
}
