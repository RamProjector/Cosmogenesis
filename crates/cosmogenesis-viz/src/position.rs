//! Dual-coordinate world positions: 2⁴⁰ m integer cells + f64 offsets.
//!
//! Plain f64 metres lose millimetre precision at cosmological distances
//! (f64 resolution at 10²⁶ m is ≈ 16 m). Following the dual-coordinate scheme
//! used by SpaceEngine-class applications (RESEARCH_IMPROVEMENTS pass 8), a
//! position is stored as an integer cell index per axis plus a f64 offset
//! inside `[0, 2⁴⁰)`; camera-relative subtraction then keeps **sub-millimetre**
//! precision anywhere in the observable volume (`v2`).

use cosmogenesis_core::CoreError;

/// Cell edge length in metres (`2⁴⁰ m ≈ 7.35 AU` — a power of two keeps the
/// cell term exact in f64 for cell differences up to `2¹³`).
pub const POSITION_CELL_M: f64 = 1_099_511_627_776.0; // 2^40

/// A world position: integer cell per axis + f64 offset inside the cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WorldPosition {
    /// Cell indices (units of [`POSITION_CELL_M`]).
    pub cell: [i64; 3],
    /// Offsets inside the cell, metres, each in `[0, POSITION_CELL_M)`.
    pub offset_m: [f64; 3],
}

impl WorldPosition {
    /// The origin.
    #[must_use]
    pub fn origin() -> Self {
        Self {
            cell: [0; 3],
            offset_m: [0.0; 3],
        }
    }

    /// Builds a position from absolute metres (floor-division into cells).
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] when any coordinate is non-finite or
    /// exceeds the representable cell range.
    pub fn from_meters(p_m: [f64; 3]) -> Result<Self, CoreError> {
        let mut cell = [0_i64; 3];
        let mut offset_m = [0.0_f64; 3];
        for ((cell_slot, offset_slot), v) in
            cell.iter_mut().zip(offset_m.iter_mut()).zip(p_m.iter())
        {
            if !v.is_finite() {
                return Err(CoreError::OutOfRange {
                    quantity: "world position component",
                    constraint: "finite metres",
                    value: *v,
                });
            }
            let c = (v / POSITION_CELL_M).floor();
            if !(-9.0e18..=9.0e18).contains(&c) {
                return Err(CoreError::OutOfRange {
                    quantity: "world position component",
                    constraint: "within ±2⁶³ cells",
                    value: *v,
                });
            }
            *cell_slot = c as i64;
            *offset_slot = *v - c * POSITION_CELL_M;
            // f64 rounding can land the offset exactly on the upper boundary
            // (e.g. a tiny negative coordinate): carry it into the next cell.
            if *offset_slot >= POSITION_CELL_M {
                *offset_slot -= POSITION_CELL_M;
                *cell_slot += 1;
            }
            if !(0.0..POSITION_CELL_M).contains(offset_slot) {
                return Err(CoreError::OutOfRange {
                    quantity: "world position offset",
                    constraint: "in [0, 2⁴⁰) m",
                    value: *offset_slot,
                });
            }
        }
        Ok(Self { cell, offset_m })
    }

    /// Camera-relative vector `self − origin` in metres (the quantity a
    /// renderer consumes; accurate to sub-millimetre at any distance).
    #[must_use]
    pub fn to_relative_m(&self, origin: &Self) -> [f64; 3] {
        let mut out = [0.0_f64; 3];
        for ((o, sc), oc) in out
            .iter_mut()
            .zip(self.cell.iter().zip(self.offset_m.iter()))
            .zip(origin.cell.iter().zip(origin.offset_m.iter()))
        {
            let cell_delta = sc.0 - oc.0; // exact in i64
            *o = cell_delta as f64 * POSITION_CELL_M + (sc.1 - oc.1);
        }
        out
    }

    /// Translates the position by `delta_m` and re-normalizes into cells.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for non-finite deltas.
    pub fn offset_by_m(&self, delta_m: [f64; 3]) -> Result<Self, CoreError> {
        for d in delta_m {
            if !d.is_finite() {
                return Err(CoreError::OutOfRange {
                    quantity: "position delta",
                    constraint: "finite metres",
                    value: d,
                });
            }
        }
        let abs = [
            self.offset_m[0] + delta_m[0],
            self.offset_m[1] + delta_m[1],
            self.offset_m[2] + delta_m[2],
        ];
        // Rebuild through absolute metres relative to the cell grid: the
        // offsets stay within ±POSITION_CELL_M of the cell, so one floor
        // re-normalization suffices for navigation-scale deltas.
        let mut out = *self;
        for ((cell_slot, offset_slot), a) in out
            .cell
            .iter_mut()
            .zip(out.offset_m.iter_mut())
            .zip(abs.iter())
        {
            let carry = (a / POSITION_CELL_M).floor();
            if carry != 0.0 {
                *cell_slot += carry as i64;
                *offset_slot = *a - carry * POSITION_CELL_M;
            } else {
                *offset_slot = *a;
            }
            // Rounding can land the offset exactly on the upper boundary
            // (tiny negative deltas): carry it into the next cell.
            if *offset_slot >= POSITION_CELL_M {
                *offset_slot -= POSITION_CELL_M;
                *cell_slot += 1;
            }
            if !(0.0..POSITION_CELL_M).contains(offset_slot) {
                return Err(CoreError::OutOfRange {
                    quantity: "world position offset",
                    constraint: "in [0, 2⁴⁰) m after re-normalization",
                    value: *offset_slot,
                });
            }
        }
        Ok(out)
    }

    /// Euclidean distance to another position in metres.
    #[must_use]
    pub fn distance_m(&self, other: &Self) -> f64 {
        let d = self.to_relative_m(other);
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
    }
}
