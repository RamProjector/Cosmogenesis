//! Explicit small-`N` particle-list initial conditions (e.g., two-body Kepler
//! orbits, radial free-fall, and symmetric Ewald lattice tests).

use cosmogenesis_core::{
    Mass, ParticleId, Vec3,
    constants::{
        ASTRONOMICAL_UNIT_M, KILOPARSEC_M, MEGAPARSEC_M, METERS_PER_KILOMETER,
        NOMINAL_SOLAR_MASS_KG,
    },
};
use cosmogenesis_storage::{
    ExplicitParticleSpec, LengthUnit, MAX_CONFIG_PARTICLES, MassUnit, ParticleSetV1, VelocityUnit,
};

use crate::{GenerationDiagnostics, InitialConditionError};

/// Converts an explicit particle list into canonical SI [`ParticleSetV1`].
///
/// Positions are **not** silently wrapped when `box_size_m` is `Some`; any
/// out-of-box coordinate fails validation via [`ParticleSetV1::new`].
pub fn generate_explicit_particles(
    specs: &[ExplicitParticleSpec],
    mass_unit: MassUnit,
    length_unit: LengthUnit,
    velocity_unit: VelocityUnit,
    box_size_m: Option<f64>,
) -> Result<(ParticleSetV1, GenerationDiagnostics), InitialConditionError> {
    if specs.len() > MAX_CONFIG_PARTICLES {
        return Err(InitialConditionError::InvalidParameters(format!(
            "explicit_particles length {} exceeds MAX_CONFIG_PARTICLES ({MAX_CONFIG_PARTICLES})",
            specs.len()
        )));
    }
    let any_id = specs.iter().any(|s| s.id.is_some());
    let all_id = specs.iter().all(|s| s.id.is_some());
    if any_id && !all_id {
        return Err(InitialConditionError::InvalidParameters(
            "explicit_particles must specify `id` for either all particles or none".to_owned(),
        ));
    }

    let m_scale = match mass_unit {
        MassUnit::Kg => 1.0,
        MassUnit::SolarMass => NOMINAL_SOLAR_MASS_KG,
    };
    let l_scale = match length_unit {
        LengthUnit::M => 1.0,
        LengthUnit::Au => ASTRONOMICAL_UNIT_M,
        LengthUnit::Kpc => KILOPARSEC_M,
        LengthUnit::Mpc => MEGAPARSEC_M,
    };
    let v_scale = match velocity_unit {
        VelocityUnit::MS => 1.0,
        VelocityUnit::KmS => METERS_PER_KILOMETER,
    };

    let mut ids = Vec::with_capacity(specs.len());
    let mut masses_kg = Vec::with_capacity(specs.len());
    let mut positions_m = Vec::with_capacity(specs.len());
    let mut velocities_m_s = Vec::with_capacity(specs.len());
    let mut kinds = Vec::with_capacity(specs.len());

    for (i, spec) in specs.iter().enumerate() {
        let id = spec.id.unwrap_or(i as u64);
        let mass_val = spec.mass * m_scale;
        if !mass_val.is_finite() {
            return Err(InitialConditionError::NumericalOverflow {
                context: "explicit particle mass conversion to kg",
            });
        }
        let pos_arr = [
            spec.position[0] * l_scale,
            spec.position[1] * l_scale,
            spec.position[2] * l_scale,
        ];
        if pos_arr.iter().any(|v| !v.is_finite()) {
            return Err(InitialConditionError::NumericalOverflow {
                context: "explicit particle position conversion to m",
            });
        }
        let vel_arr = [
            spec.velocity[0] * v_scale,
            spec.velocity[1] * v_scale,
            spec.velocity[2] * v_scale,
        ];
        if vel_arr.iter().any(|v| !v.is_finite()) {
            return Err(InitialConditionError::NumericalOverflow {
                context: "explicit particle velocity conversion to m/s",
            });
        }

        ids.push(ParticleId::new(id));
        masses_kg.push(Mass::from_kg(mass_val)?);
        positions_m.push(Vec3::from_array(pos_arr)?);
        velocities_m_s.push(Vec3::from_array(vel_arr)?);
        kinds.push(spec.kind);
    }

    let particles = ParticleSetV1::new(
        ids,
        masses_kg,
        positions_m,
        velocities_m_s,
        kinds,
        box_size_m,
    )?;
    let actual_total_mass_kg = particles.total_mass_kg();
    Ok((
        particles,
        GenerationDiagnostics {
            target_total_mass_kg: None,
            actual_total_mass_kg,
            mean_displacement_m: None,
            max_displacement_grid: None,
            rms_displacement_grid: None,
            growth_factor_init: None,
            growth_rate_init: None,
            sound_horizon_mpc: None,
        },
    ))
}
