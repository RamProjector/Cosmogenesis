//! Interactive camera controller (Stage C interaction layer).
//!
//! Pure view state over the existing floating-origin
//! [`WorldPosition`]/[`Quat64`] modules: free flight, mouse look, pan,
//! smooth dolly zoom, adjustable speed, reset, focus/approach selected
//! objects, and return-to-previous. Camera movement NEVER touches the
//! simulation (verified by the `w` purity pins).

use cosmogenesis_viz::position::WorldPosition;
use cosmogenesis_viz::quat::Quat64;

/// Persistent interactive camera.
#[derive(Debug, Clone, PartialEq)]
pub struct CameraController {
    /// Absolute camera position (floating-origin stable).
    pub position: WorldPosition,
    /// Yaw (about +Y), radians.
    pub yaw: f64,
    /// Pitch (about +X), radians.
    pub pitch: f64,
    /// Vertical field of view, radians.
    pub fov_y_rad: f64,
    /// Movement speed, meters per second (adjustable across many scales).
    pub speed_m: f64,
    /// Initial state for reset.
    initial: Box<CameraSnapshot>,
    /// History of prior states (return-to-previous).
    history: Vec<CameraSnapshot>,
}

#[derive(Debug, Clone, PartialEq)]
struct CameraSnapshot {
    position: WorldPosition,
    yaw: f64,
    pitch: f64,
    speed_m: f64,
}

impl CameraController {
    /// Builds a camera at `position_m` looking along −Z (identity yaw/pitch).
    #[must_use]
    pub fn new(position_m: [f64; 3], speed_m: f64) -> Self {
        let position =
            WorldPosition::from_meters(position_m).unwrap_or_else(|_| WorldPosition::origin());
        let initial = Box::new(CameraSnapshot {
            position,
            yaw: 0.0,
            pitch: 0.0,
            speed_m,
        });
        Self {
            position,
            yaw: 0.0,
            pitch: 0.0,
            fov_y_rad: 1.0,
            speed_m,
            initial,
            history: Vec::new(),
        }
    }

    /// Camera orientation quaternion from yaw/pitch (yaw ∘ pitch).
    #[must_use]
    pub fn orientation(&self) -> Quat64 {
        let yaw = Quat64::from_axis_angle([0.0, 1.0, 0.0], self.yaw)
            .unwrap_or_else(|_| Quat64::identity());
        let pitch = Quat64::from_axis_angle([1.0, 0.0, 0.0], self.pitch)
            .unwrap_or_else(|_| Quat64::identity());
        yaw.mul(&pitch)
    }

    /// Unit forward vector (the direction the camera looks).
    #[must_use]
    pub fn forward(&self) -> [f64; 3] {
        self.orientation().rotate([0.0, 0.0, -1.0])
    }

    /// Unit right vector.
    #[must_use]
    pub fn right(&self) -> [f64; 3] {
        self.orientation().rotate([1.0, 0.0, 0.0])
    }

    /// Unit up vector.
    #[must_use]
    pub fn up(&self) -> [f64; 3] {
        self.orientation().rotate([0.0, 1.0, 0.0])
    }

    fn snapshot(&self) -> CameraSnapshot {
        CameraSnapshot {
            position: self.position,
            yaw: self.yaw,
            pitch: self.pitch,
            speed_m: self.speed_m,
        }
    }

    fn push_history(&mut self) {
        self.history.push(self.snapshot());
        if self.history.len() > 64 {
            self.history.remove(0);
        }
    }

    /// Applies mouse-look deltas (radians).
    pub fn look(&mut self, dyaw: f64, dpitch: f64) {
        const LIMIT: f64 = std::f64::consts::FRAC_PI_2 - 1.0e-3;
        self.yaw = (self.yaw + dyaw).rem_euclid(std::f64::consts::TAU);
        self.pitch = (self.pitch + dpitch).clamp(-LIMIT, LIMIT);
    }

    /// Flies by `(forward, right, up)` fractions of `dt * speed`.
    pub fn fly(&mut self, forward: f64, right: f64, up: f64, dt: f64) {
        let d = dt * self.speed_m;
        let f = self.forward();
        let r = self.right();
        let u = self.up();
        let delta = [
            (f[0] * forward + r[0] * right + u[0] * up) * d,
            (f[1] * forward + r[1] * right + u[1] * up) * d,
            (f[2] * forward + r[2] * right + u[2] * up) * d,
        ];
        self.translate(delta);
    }

    /// Translates by an absolute delta (meters).
    pub fn translate(&mut self, delta_m: [f64; 3]) {
        self.position = self.position.offset_by_m(delta_m).unwrap_or(self.position);
    }

    /// Screen-space pan (drag): moves along camera right/up.
    pub fn pan(&mut self, dx_px: f64, dy_px: f64, viewport_height_px: f64) {
        let meters_per_px = 2.0 * (0.5 * self.fov_y_rad).tan() / viewport_height_px.max(1.0);
        // Pan is distance-proportional for smoothness across scales.
        let dist = self.speed_m.max(1.0);
        let k = dist * meters_per_px * 60.0;
        let r = self.right();
        let u = self.up();
        self.translate([
            (-r[0] * dx_px + u[0] * dy_px) * k,
            (-r[1] * dx_px + u[1] * dy_px) * k,
            (-r[2] * dx_px + u[2] * dy_px) * k,
        ]);
    }

    /// Smooth dolly zoom (positive = toward the view direction).
    pub fn dolly(&mut self, amount: f64) {
        let f = self.forward();
        let d = amount * self.speed_m;
        self.translate([f[0] * d, f[1] * d, f[2] * d]);
    }

    /// Multiplies the movement speed (e.g. `1.2` up, `1/1.2` down).
    pub fn scale_speed(&mut self, factor: f64) {
        const MIN: f64 = 1.0e-9;
        const MAX: f64 = 1.0e30;
        self.speed_m = (self.speed_m * factor).clamp(MIN, MAX);
    }

    /// Sets the travel speed absolutely (Stage D §6). The caller supplies
    /// domain-appropriate bounds; this only enforces positivity.
    pub fn set_speed(&mut self, speed_m: f64) {
        self.speed_m = speed_m.max(1.0e-12);
    }

    /// Focuses a selected object: orients toward it and frames it at a
    /// distance derived from its radius (history pushed first).
    pub fn focus(&mut self, target_m: [f64; 3], radius_m: f64) {
        self.push_history();
        let rel = relative(&self.position, target_m);
        let dist = (rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2]).sqrt();
        if dist > 0.0 {
            // Aim: convert the target direction into yaw/pitch.
            let f = [rel[0] / dist, rel[1] / dist, rel[2] / dist];
            self.yaw = f64::atan2(-f[0], -f[2]).rem_euclid(std::f64::consts::TAU);
            self.pitch = f64::asin(f[1].clamp(-1.0, 1.0));
        }
        // Frame: stand off at 2.5 × the angular fit distance.
        let fit = if radius_m > 0.0 {
            (radius_m / (0.5 * self.fov_y_rad).tan()).max(1.0) * 2.5
        } else {
            dist.max(1.0)
        };
        let f = self.forward();
        let target = relative(&WorldPosition::origin(), target_m);
        self.position = WorldPosition::from_meters([
            target[0] - f[0] * fit,
            target[1] - f[1] * fit,
            target[2] - f[2] * fit,
        ])
        .unwrap_or(self.position);
    }

    /// Moves toward a target by one speed-scaled step (continuous approach
    /// while the key/button is held).
    pub fn approach(&mut self, target_m: [f64; 3], dt: f64) {
        let rel = relative(&self.position, target_m);
        let dist = (rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2]).sqrt();
        if dist > 1.0e-9 {
            let step = (dt * self.speed_m).min(dist);
            self.translate([
                rel[0] / dist * step,
                rel[1] / dist * step,
                rel[2] / dist * step,
            ]);
        }
    }

    /// Resets to the initial state (history pushed first).
    pub fn reset(&mut self) {
        self.push_history();
        self.position = self.initial.position;
        self.yaw = self.initial.yaw;
        self.pitch = self.initial.pitch;
        self.speed_m = self.initial.speed_m;
    }

    /// Returns to the previous camera state (no-op when empty).
    pub fn return_to_previous(&mut self) {
        if let Some(s) = self.history.pop() {
            self.position = s.position;
            self.yaw = s.yaw;
            self.pitch = s.pitch;
            self.speed_m = s.speed_m;
        }
    }
}

fn relative(origin: &WorldPosition, target_m: [f64; 3]) -> [f64; 3] {
    let o = origin.to_relative_m(&WorldPosition::origin());
    [target_m[0] - o[0], target_m[1] - o[1], target_m[2] - o[2]]
}
