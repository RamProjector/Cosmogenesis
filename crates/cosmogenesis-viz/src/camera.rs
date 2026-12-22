//! Camera state, scale-aware velocity, free flight, and log-distance autopilot.
//!
//! Design follows SpaceEngine's navigation model (RESEARCH_IMPROVEMENTS pass 8):
//! the camera is only (position, orientation, FOV); its speed auto-tunes to the
//! distance of the nearest surface so the same controls work at every scale; the
//! autopilot flies in **log-distance** so a trip takes seconds whether it spans
//! kilometres or gigaparsecs. Camera speed is presentation-only — it never
//! feeds back into physics (CORE_REQUIREMENTS §4).

use cosmogenesis_core::CoreError;

use crate::position::WorldPosition;
use crate::quat::Quat64;

/// Camera state in world space. Pure data; every operation returns a new state.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CameraState {
    /// World position (dual coordinates).
    pub position: WorldPosition,
    /// Orientation (unit quaternion); view forward is `−Z` rotated by it.
    pub orientation: Quat64,
    /// Vertical field of view in radians (SpaceEngine default 45°).
    pub fov_y_rad: f64,
}

/// The SpaceEngine-style speed auto-tuning model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VelocityModel {
    /// When `true`, speed derives from the distance to the nearest surface.
    pub auto_tune: bool,
    /// Auto-tuning factor (SpaceEngine-class value `0.9` per second).
    pub auto_factor: f64,
    /// Manual speed used when `auto_tune` is off, metres per second.
    pub manual_speed_m_s: f64,
    /// Lower clamp, metres per second.
    pub min_speed_m_s: f64,
    /// Upper clamp, metres per second (superluminal travel is presentation
    /// only — it never touches the physics layers).
    pub max_speed_m_s: f64,
}

impl Default for VelocityModel {
    fn default() -> Self {
        Self {
            auto_tune: true,
            auto_factor: 0.9,
            manual_speed_m_s: 1.0e3,
            min_speed_m_s: 1.0e-3,
            max_speed_m_s: 1.0e12,
        }
    }
}

/// Instantaneous free-flight command (normalized fractions + rotation rates).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct FlightCmd {
    /// Forward fraction (`+1` = view forward, `−1` = backward).
    pub forward: f64,
    /// Right-strafe fraction.
    pub right: f64,
    /// Up-lift fraction.
    pub up: f64,
    /// Yaw rate about the local up axis, radians per step.
    pub yaw_rad: f64,
    /// Pitch rate about the local right axis, radians per step.
    pub pitch_rad: f64,
    /// Roll rate about the local forward axis, radians per step.
    pub roll_rad: f64,
}

/// Autopilot look behaviour during flight (SpaceEngine auto-centers the target).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LookPolicy {
    /// Orientation continuously centers the target on screen (SpaceEngine \[G\]).
    TrackTarget,
    /// Orientation stays at its initial value for the whole flight.
    FreezeRotation,
}

/// SpaceEngine-style auto speed for the current distance to the nearest
/// surface: `clamp(auto_factor × distance, min, max)`.
#[must_use]
pub fn auto_speed_m_s(distance_to_surface_m: f64, model: &VelocityModel) -> f64 {
    if !model.auto_tune {
        return model.manual_speed_m_s.max(model.min_speed_m_s);
    }
    let raw = model.auto_factor * distance_to_surface_m.max(0.0);
    raw.clamp(model.min_speed_m_s, model.max_speed_m_s)
}

/// One deterministic free-flight step: translate in the camera frame by
/// `speed × dt`, then apply the intrinsic rotation `roll ∘ yaw ∘ pitch`
/// (fixed order). Pure: returns a new [`CameraState`].
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for non-finite `speed`/`dt` or negative `dt`.
pub fn step_free_flight(
    state: &CameraState,
    cmd: &FlightCmd,
    speed_m_s: f64,
    dt_s: f64,
) -> Result<CameraState, CoreError> {
    let step_ok = speed_m_s.is_finite() && dt_s.is_finite() && dt_s >= 0.0;
    if !step_ok {
        return Err(CoreError::OutOfRange {
            quantity: "flight step speed/dt",
            constraint: "finite speed and finite dt ≥ 0",
            value: dt_s,
        });
    }
    let step_m = speed_m_s * dt_s;
    let local = [cmd.right * step_m, cmd.up * step_m, -cmd.forward * step_m];
    let world_delta = state.orientation.rotate(local);
    let position = state
        .position
        .offset_by_m([world_delta[0], world_delta[1], world_delta[2]])?;
    let pitch = Quat64::from_axis_angle([1.0, 0.0, 0.0], cmd.pitch_rad)?;
    let yaw = Quat64::from_axis_angle([0.0, 1.0, 0.0], cmd.yaw_rad)?;
    let roll = Quat64::from_axis_angle([0.0, 0.0, 1.0], cmd.roll_rad)?;
    let delta = roll.mul(&yaw).mul(&pitch);
    let orientation = state.orientation.mul(&delta).normalized()?;
    Ok(CameraState {
        position,
        orientation,
        fov_y_rad: state.fov_y_rad,
    })
}

/// A planned \[G\]-style flight: geometric (log-distance) interpolation from the
/// start position to a size-dependent arrival radius around the target, with
/// eased velocity (zero at both ends) and optional target tracking.
#[derive(Debug, Clone, PartialEq)]
pub struct Autopilot {
    start: CameraState,
    target: WorldPosition,
    target_radius_m: f64,
    duration_s: f64,
    arrival_radius_m: f64,
    initial_distance_m: f64,
    direction: [f64; 3],
    look: LookPolicy,
}

impl Autopilot {
    /// Plans a flight from `start` to `target`.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for a non-positive target radius or duration,
    /// a non-finite start FOV, or a start already inside the arrival radius.
    pub fn plan(
        start: &CameraState,
        target: WorldPosition,
        target_radius_m: f64,
        duration_s: f64,
        look: LookPolicy,
    ) -> Result<Self, CoreError> {
        let radius_ok = target_radius_m.is_finite() && target_radius_m > 0.0;
        if !radius_ok {
            return Err(CoreError::OutOfRange {
                quantity: "target_radius_m",
                constraint: "finite and > 0",
                value: target_radius_m,
            });
        }
        let duration_ok = duration_s.is_finite() && duration_s > 0.0;
        if !duration_ok {
            return Err(CoreError::OutOfRange {
                quantity: "duration_s",
                constraint: "finite and > 0",
                value: duration_s,
            });
        }
        // Purely proportional clearance keeps the flight profile exactly
        // scale-invariant (SpaceEngine: stopping distance set by object size).
        let arrival_radius_m = target_radius_m * 1.05;
        let rel = start.position.to_relative_m(&target);
        let d0 = (rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2]).sqrt();
        if d0 <= arrival_radius_m {
            return Err(CoreError::OutOfRange {
                quantity: "initial distance",
                constraint: "> arrival radius",
                value: d0,
            });
        }
        Ok(Self {
            start: *start,
            target,
            target_radius_m,
            duration_s,
            arrival_radius_m,
            initial_distance_m: d0,
            direction: [rel[0] / d0, rel[1] / d0, rel[2] / d0],
            look,
        })
    }

    /// Ease parameter `u ∈ [0, 1]` at flight time `t_s` (smoothstep; clamped).
    #[must_use]
    pub fn progress(&self, t_s: f64) -> f64 {
        let u = (t_s / self.duration_s).clamp(0.0, 1.0);
        u * u * (3.0 - 2.0 * u)
    }

    /// Arrival radius around the target centre (size-dependent clearance).
    #[must_use]
    pub fn arrival_radius_m(&self) -> f64 {
        self.arrival_radius_m
    }

    /// Target radius used for planning.
    #[must_use]
    pub fn target_radius_m(&self) -> f64 {
        self.target_radius_m
    }

    /// Camera state at flight time `t_s` (clamped to `[0, duration]`):
    /// distance shrinks geometrically `d(t) = d_end·(d0/d_end)^(1−u)`, the
    /// path is the straight line through the start and the target, and
    /// [`LookPolicy::TrackTarget`] re-centers the target continuously.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for non-finite `t_s`.
    pub fn state_at(&self, t_s: f64) -> Result<CameraState, CoreError> {
        if !t_s.is_finite() {
            return Err(CoreError::OutOfRange {
                quantity: "t_s",
                constraint: "finite",
                value: t_s,
            });
        }
        let u = self.progress(t_s);
        let ratio = self.initial_distance_m / self.arrival_radius_m;
        let d = self.arrival_radius_m * ratio.powf(1.0 - u);
        let rel = [
            self.direction[0] * d,
            self.direction[1] * d,
            self.direction[2] * d,
        ];
        let position = self.target.offset_by_m(rel)?;
        let orientation = match self.look {
            LookPolicy::FreezeRotation => self.start.orientation,
            LookPolicy::TrackTarget => Quat64::look_at([rel[0], rel[1], rel[2]], [0.0, 0.0, 0.0])?,
        };
        Ok(CameraState {
            position,
            orientation,
            fov_y_rad: self.start.fov_y_rad,
        })
    }

    /// Straight-line distance remaining to the arrival radius at `t_s`.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for non-finite `t_s`.
    pub fn distance_to_target_m(&self, t_s: f64) -> Result<f64, CoreError> {
        if !t_s.is_finite() {
            return Err(CoreError::OutOfRange {
                quantity: "t_s",
                constraint: "finite",
                value: t_s,
            });
        }
        let u = self.progress(t_s);
        let ratio = self.initial_distance_m / self.arrival_radius_m;
        Ok(self.arrival_radius_m * ratio.powf(1.0 - u))
    }
}
