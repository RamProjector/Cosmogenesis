//! Camera-relative view transform, pinhole projection, and depth mappings.
//!
//! Rendering is camera-relative (floating origin): only `world − camera`
//! reaches the GPU. Depth precision across planetary-to-cosmological ranges
//! uses either the **reversed floating-point depth buffer** (SpaceEngine,
//! 2015 dev blog) or the **logarithmic depth** mapping of Kemen
//! (`log(Cw+1)/log(C·far+1)`), both pinned numerically (`v7`).

use cosmogenesis_core::CoreError;

use crate::position::WorldPosition;
use crate::quat::Quat64;

/// Depth-buffer mapping choice.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DepthMapping {
    /// Reversed-Z with a floating-point depth buffer: `near → 1`, `far → 0`,
    /// linear in `1/w` (SpaceEngine 2015).
    ReversedZ,
    /// Logarithmic depth `log(C·w + 1) / log(C·far + 1)` (Kemen); `near → ≈0`,
    /// `far → 1`. `c` is the near-resolution constant.
    Logarithmic { c: f64 },
}

/// Result of projecting one world point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Projected {
    /// Normalized device x (`−1 … 1`, aspect-corrected).
    pub x_ndc: f64,
    /// Normalized device y (`−1 … 1`).
    pub y_ndc: f64,
    /// Depth value in the configured [`DepthMapping`].
    pub depth: f64,
    /// Distance along the view forward axis (positive metres).
    pub depth_m: f64,
}

/// The observation-side view: camera pose + projection + depth policy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ViewTransform {
    /// Camera world position.
    pub camera_pos: WorldPosition,
    /// Camera orientation (view forward `−Z`).
    pub orientation: Quat64,
    /// Vertical field of view, radians.
    pub fov_y_rad: f64,
    /// Width / height of the viewport.
    pub aspect: f64,
    /// Near plane, metres (must be > 0).
    pub near_m: f64,
    /// Far plane, metres (must be > near).
    pub far_m: f64,
    /// Depth mapping policy.
    pub depth: DepthMapping,
}

impl ViewTransform {
    /// Validates the projection parameters.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for non-positive near, `far ≤ near`, a
    /// non-finite/non-positive FOV or aspect, or a non-finite log constant.
    pub fn validate(&self) -> Result<(), CoreError> {
        if !(self.near_m.is_finite() && self.near_m > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "near_m",
                constraint: "finite and > 0",
                value: self.near_m,
            });
        }
        if !(self.far_m.is_finite() && self.far_m > self.near_m) {
            return Err(CoreError::OutOfRange {
                quantity: "far_m",
                constraint: "finite and > near_m",
                value: self.far_m,
            });
        }
        if !(self.fov_y_rad.is_finite() && self.fov_y_rad > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "fov_y_rad",
                constraint: "finite and > 0",
                value: self.fov_y_rad,
            });
        }
        if !(self.aspect.is_finite() && self.aspect > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "aspect",
                constraint: "finite and > 0",
                value: self.aspect,
            });
        }
        if let DepthMapping::Logarithmic { c } = self.depth {
            if !(c.is_finite() && c > 0.0) {
                return Err(CoreError::OutOfRange {
                    quantity: "log depth constant",
                    constraint: "finite and > 0",
                    value: c,
                });
            }
        }
        Ok(())
    }

    /// Camera-relative position of a world point (floating origin).
    #[must_use]
    pub fn camera_relative(&self, world: &WorldPosition) -> [f64; 3] {
        world.to_relative_m(&self.camera_pos)
    }

    /// View-space coordinates (`+X` right, `+Y` up, `−Z` forward).
    #[must_use]
    pub fn view_space(&self, world: &WorldPosition) -> [f64; 3] {
        let rel = self.camera_relative(world);
        self.orientation.inverse_rotate(rel)
    }

    /// Depth value for a forward-axis distance `w_m` under the chosen mapping.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for `w_m` outside `(0, …)` or non-finite.
    pub fn depth_value(&self, w_m: f64) -> Result<f64, CoreError> {
        if !(w_m.is_finite() && w_m > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "depth w_m",
                constraint: "finite and > 0",
                value: w_m,
            });
        }
        Ok(match self.depth {
            DepthMapping::ReversedZ => {
                (1.0 / w_m - 1.0 / self.far_m) / (1.0 / self.near_m - 1.0 / self.far_m)
            }
            DepthMapping::Logarithmic { c } => (c * w_m + 1.0).ln() / (c * self.far_m + 1.0).ln(),
        })
    }

    /// Projects one world point; `None` when the point is behind or inside the
    /// near plane. Pure read of camera + position data.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] propagated from [`Self::validate`].
    pub fn project(&self, world: &WorldPosition) -> Result<Option<Projected>, CoreError> {
        self.validate()?;
        let view = self.view_space(world);
        let w = -view[2];
        if w < self.near_m {
            return Ok(None);
        }
        let f = 1.0 / (0.5 * self.fov_y_rad).tan();
        Ok(Some(Projected {
            x_ndc: f / self.aspect * view[0] / w,
            y_ndc: f * view[1] / w,
            depth: self.depth_value(w)?,
            depth_m: w,
        }))
    }
}
