//! Deterministic read-only renderer: a [`RenderFrame`] is a pure function
//! of (catalog, octree, view) — every draw carries its exact [`RecordRef`]
//! (Phase 10 gate: 1 rendered object ↔ 1 real record; criterion 10).
//!
//! The SVG backend is deliberately minimal and deterministic (fixed
//! formatting, no randomness, no external resources): it is a view of real
//! records, never a generative scene.

use crate::catalog::{CatalogObject, Geometry, ObservationCatalog, RecordRef};
use crate::lod::ObservationLevel;
use crate::octree::{LodParams, SceneOctree};
use crate::position::WorldPosition;
use crate::transform::ViewTransform;

/// One drawn object: the projected view of exactly one source record.
#[derive(Debug, Clone, PartialEq)]
pub struct DrawCmd {
    /// Observation level of the record.
    pub level: ObservationLevel,
    /// Screen x in pixels.
    pub x_px: f64,
    /// Screen y in pixels.
    pub y_px: f64,
    /// Drawn radius in pixels (sub-pixel records draw at `MIN_R_PX`).
    pub r_px: f64,
    /// Camera distance in meters (painter ordering).
    pub depth_m: f64,
    /// Exact source record (1:1).
    pub source: RecordRef,
    /// Stable provenance class label (`provenance_label`).
    pub provenance: String,
    /// Projected wireframe corners (8×2 px) for domain-boundary objects;
    /// empty for celestial circles. The domain is never a filled circle.
    pub wireframe_px: Vec<[f64; 2]>,
}

/// Minimum drawn radius in pixels for sub-pixel records (raster size only;
/// the underlying record radius is unchanged).
pub const MIN_R_PX: f64 = 0.5;

/// A complete rendered frame: deterministic draws, each with provenance.
#[derive(Debug, Clone, PartialEq)]
pub struct RenderFrame {
    /// Viewport width in pixels.
    pub width_px: f64,
    /// Viewport height in pixels.
    pub height_px: f64,
    /// Draw commands in deterministic order (depth-descending).
    pub draws: Vec<DrawCmd>,
    /// Notes about spatially unresolved records (rendered as an SVG footer;
    /// the renderer communicates unresolvable records instead of inventing
    /// positions). Deterministic order.
    pub unplaced_notes: Vec<String>,
}

impl RenderFrame {
    /// Counts draws per level (diagnostics).
    #[must_use]
    pub fn count_at_level(&self, level: ObservationLevel) -> usize {
        self.draws.iter().filter(|d| d.level == level).count()
    }
}

/// Render viewport parameters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Viewport {
    /// Width in pixels.
    pub width_px: f64,
    /// Height in pixels.
    pub height_px: f64,
    /// Vertical field of view in radians.
    pub fov_y_rad: f64,
    /// Sub-pixel error budget `τ` for LOD selection.
    pub tau_px: f64,
    /// Density-weighted per-node object cap.
    pub cap_objects_per_node: usize,
}

impl Default for Viewport {
    fn default() -> Self {
        Self {
            width_px: 1280.0,
            height_px: 720.0,
            fov_y_rad: 1.0,
            tau_px: 1.0,
            cap_objects_per_node: 4096,
        }
    }
}

/// Renders `catalog` through `octree` for `view`: a pure read. Objects
/// outside the frustum are omitted from the frame (view concern only).
///
/// # Errors
///
/// Propagates projection errors from the view transform.
pub fn render_frame(
    catalog: &ObservationCatalog,
    octree: &SceneOctree,
    view: &ViewTransform,
    viewport: &Viewport,
) -> Result<RenderFrame, cosmogenesis_core::CoreError> {
    let lod = LodParams {
        tau_px: viewport.tau_px,
        viewport_height_px: viewport.height_px,
        fov_y_rad: viewport.fov_y_rad,
        cap_objects_per_node: viewport.cap_objects_per_node,
    };
    let selected = octree.select(view, &lod);
    let mut draws = Vec::new();
    for index in selected {
        let obj: &CatalogObject = &catalog.objects[index as usize];
        let Some(p) = view.project(&obj.position)? else {
            continue;
        };
        let rel = view.camera_relative(&obj.position);
        let dist = (rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2])
            .sqrt()
            .max(1.0);
        let pixels_per_radian = 0.5 * viewport.height_px / (0.5 * viewport.fov_y_rad).tan();
        let r_px = if obj.radius_m > 0.0 {
            (obj.radius_m / dist * pixels_per_radian).max(MIN_R_PX)
        } else {
            MIN_R_PX
        };
        // Domain boundaries render as a wireframe box (all 8 corners
        // projected), never as a filled circle over the universe (§6).
        let mut wireframe_px = Vec::new();
        if let Geometry::DomainBoundary { half_extent_m } = obj.geometry {
            if half_extent_m > 0.0 {
                let origin = WorldPosition::origin();
                let center = obj.position.to_relative_m(&origin);
                for corner in [
                    [-1.0, -1.0, -1.0],
                    [1.0, -1.0, -1.0],
                    [-1.0, 1.0, -1.0],
                    [1.0, 1.0, -1.0],
                    [-1.0, -1.0, 1.0],
                    [1.0, -1.0, 1.0],
                    [-1.0, 1.0, 1.0],
                    [1.0, 1.0, 1.0],
                ] {
                    let pos = WorldPosition::from_meters([
                        center[0] + corner[0] * half_extent_m,
                        center[1] + corner[1] * half_extent_m,
                        center[2] + corner[2] * half_extent_m,
                    ])?;
                    if let Some(cp) = view.project(&pos)? {
                        wireframe_px.push([
                            0.5 * (cp.x_ndc + 1.0) * viewport.width_px,
                            0.5 * (1.0 - cp.y_ndc) * viewport.height_px,
                        ]);
                    }
                }
            }
        }
        draws.push(DrawCmd {
            level: obj.level,
            x_px: 0.5 * (p.x_ndc + 1.0) * viewport.width_px,
            y_px: 0.5 * (1.0 - p.y_ndc) * viewport.height_px,
            r_px,
            depth_m: p.depth_m,
            source: obj.source,
            provenance: provenance_label(obj.source).to_owned(),
            wireframe_px,
        });
    }
    draws.sort_by(|a, b| {
        b.depth_m
            .total_cmp(&a.depth_m)
            .then(a.source.cmp(&b.source))
    });
    Ok(RenderFrame {
        width_px: viewport.width_px,
        height_px: viewport.height_px,
        draws,
        unplaced_notes: Vec::new(),
    })
}

/// Serializes a frame to a deterministic SVG document. Each element's
/// `data-source` attribute names its exact source record.
#[must_use]
pub fn render_svg(frame: &RenderFrame) -> String {
    let mut s = String::new();
    s.push_str(&format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{}" height="{}" viewBox="0 0 {} {}">"#,
        frame.width_px, frame.height_px, frame.width_px, frame.height_px
    ));
    s.push_str(r##"<rect width="100%" height="100%" fill="#05060a"/>"##);
    // Domain boundary: a wireframe box at the Universe level, never a
    // filled circle covering the universe (Stage B §6).
    for d in &frame.draws {
        if !d.wireframe_px.is_empty() {
            s.push_str(&format!(
                r#"<g data-level="{}" data-source="{}" data-provenance="{}" data-geometry="domain_boundary">"#,
                level_name(d.level),
                source_label(d.source),
                d.provenance,
            ));
            for &(a, b) in &[
                (0, 1),
                (1, 3),
                (3, 2),
                (2, 0),
                (4, 5),
                (5, 7),
                (7, 6),
                (6, 4),
                (0, 4),
                (1, 5),
                (2, 6),
                (3, 7),
            ] {
                if let (Some(p), Some(q)) = (d.wireframe_px.get(a), d.wireframe_px.get(b)) {
                    s.push_str(&format!(
                        r#"<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="{}" stroke-width="1"/>"#,
                        p[0],
                        p[1],
                        q[0],
                        q[1],
                        level_color(d.level)
                    ));
                }
            }
            s.push_str(&format!(
                r#"<text x="{}" y="{}" fill="{}" font-size="12">domain boundary ({})</text>"#,
                d.x_px,
                d.y_px,
                level_color(d.level),
                source_label(d.source),
            ));
            s.push_str("</g>");
        }
    }
    for d in &frame.draws {
        if !d.wireframe_px.is_empty() {
            continue;
        }
        s.push_str(&format!(
            r#"<circle cx="{}" cy="{}" r="{}" fill="{}" data-level="{}" data-source="{}" data-provenance="{}"/>"#,
            d.x_px,
            d.y_px,
            d.r_px,
            level_color(d.level),
            level_name(d.level),
            source_label(d.source),
            d.provenance,
        ));
    }
    if !frame.unplaced_notes.is_empty() {
        s.push_str(r#"<g data-unplaced="true">"#);
        let mut y = frame.height_px - 12.0 - 14.0 * frame.unplaced_notes.len() as f64;
        for note in &frame.unplaced_notes {
            s.push_str(&format!(
                r##"<text x="8" y="{}" fill="#8a8fa3" font-size="12">{}</text>"##,
                y, note
            ));
            y += 14.0;
        }
        s.push_str("</g>");
    }
    s.push_str("</svg>");
    s
}

/// Stable provenance class label of a source record (directive §9).
#[must_use]
pub const fn provenance_label(source: RecordRef) -> &'static str {
    match source {
        RecordRef::Background => "domain_boundary_metadata",
        RecordRef::Particle { .. } | RecordRef::Halo { .. } => "directly_calculated",
        RecordRef::Galaxy { .. }
        | RecordRef::StellarSystem { .. }
        | RecordRef::PlanetarySystem { .. }
        | RecordRef::Planet { .. } => "model_derived",
        RecordRef::StarView { .. } => "statistically_synthesized",
    }
}

/// Stable machine-readable level name.
#[must_use]
pub const fn level_name(level: ObservationLevel) -> &'static str {
    match level {
        ObservationLevel::Universe => "universe",
        ObservationLevel::CosmicWeb => "cosmic_web",
        ObservationLevel::GalaxyCluster => "galaxy_cluster",
        ObservationLevel::Galaxy => "galaxy",
        ObservationLevel::StellarSystem => "stellar_system",
        ObservationLevel::PlanetarySystem => "planetary_system",
        ObservationLevel::Star => "star",
        ObservationLevel::Planet => "planet",
    }
}

/// Stable source label for provenance attributes.
#[must_use]
pub fn source_label(source: RecordRef) -> String {
    match source {
        RecordRef::Background => "background".to_owned(),
        RecordRef::Particle { index } => format!("particle:{index}"),
        RecordRef::Halo { id } => format!("halo:{id}"),
        RecordRef::Galaxy { id } => format!("galaxy:{id}"),
        RecordRef::StellarSystem { id } => format!("system:{id}"),
        RecordRef::PlanetarySystem { id } => format!("psys:{id}"),
        RecordRef::StarView {
            synthesis_id,
            index,
        } => format!("star_view:{synthesis_id}:{index}"),
        RecordRef::Planet { id } => format!("planet:{id}"),
    }
}

pub(crate) fn level_color(level: ObservationLevel) -> &'static str {
    match level {
        ObservationLevel::Universe => "#e8e8f0",
        ObservationLevel::CosmicWeb => "#7ea8ff",
        ObservationLevel::GalaxyCluster => "#57d0c4",
        ObservationLevel::Galaxy => "#ffd166",
        ObservationLevel::StellarSystem => "#ff9f5a",
        ObservationLevel::Star => "#fff4c2",
        ObservationLevel::PlanetarySystem => "#9ae6a0",
        ObservationLevel::Planet => "#d38cff",
    }
}
