//! Stage C CPU-rasterizer pins (directive §13): perspective projection,
//! camera transformations, depth ordering, near/far clipping,
//! large-coordinate stability, framebuffer correctness, point/line/triangle
//! primitives, deterministic rendering, and catalog visibility/purity.
//!
//! Pins v22–v30. Diagnostics only.

use cosmogenesis_viz::catalog::{
    CatalogObject, Geometry, ObservationCatalog, RecordRef, StellarSystemRecord,
};
use cosmogenesis_viz::lod::ObservationLevel;
use cosmogenesis_viz::position::WorldPosition;
use cosmogenesis_viz::quat::Quat64;
use cosmogenesis_viz::raster::{
    Framebuffer, RasterOptions, clip_and_project_segment, render_catalog_cpu,
};
use cosmogenesis_viz::transform::{DepthMapping, ViewTransform};

#[test]
fn catalog_opt_in_parallel_point_tiles_match_serial_catalog_renderer() {
    let objects = (0..2_050_u64).map(|i| {
        let x = ((i % 64) as f64 - 32.0) * 0.01;
        let y = (((i / 64) % 32) as f64 - 16.0) * 0.01;
        obj(ObservationLevel::Star, [x, y, -10.0 - (i % 9) as f64], 0.0, RecordRef::Particle { index: i })
    }).collect();
    let catalog = ObservationCatalog { objects };
    let view = view_at([0.0, 0.0, 0.0]);
    let mut serial = Framebuffer::new(64, 64);
    let mut parallel = Framebuffer::new(64, 64);
    let _ = render_catalog_cpu(&catalog, &view, &mut serial, &RasterOptions::default());
    let mut opts = RasterOptions::default();
    opts.parallel_point_workers = 3;
    opts.tile_size_px = 16;
    let _ = render_catalog_cpu(&catalog, &view, &mut parallel, &opts);
    assert_eq!(parallel, serial);
}

#[test]
fn catalog_opt_in_parallel_triangle_tiles_match_serial_halo_billboards() {
    let catalog = ObservationCatalog {
        objects: (0..2_048_u64).map(|id| obj(ObservationLevel::GalaxyCluster, [0.0, 0.0, -10.0], 1.0, RecordRef::Halo { id })).collect(),
    };
    let view = view_at([0.0, 0.0, 0.0]);
    let mut serial = Framebuffer::new(64, 64);
    let mut parallel = Framebuffer::new(64, 64);
    let _ = render_catalog_cpu(&catalog, &view, &mut serial, &RasterOptions::default());
    let mut opts = RasterOptions::default();
    opts.parallel_triangle_workers = 3;
    opts.tile_size_px = 16;
    let _ = render_catalog_cpu(&catalog, &view, &mut parallel, &opts);
    assert_eq!(parallel, serial);
}

#[test]
fn native_tiled_triangle_and_line_reference_budget_fallbacks_match_serial() {
    use cosmogenesis_viz::raster::{RasterLine, RasterTriangle};
    let tri = [RasterTriangle {
        vertices: [[2.0, 3.0, 5.0], [90.0, 5.0, 5.0], [32.0, 68.0, 5.0]],
        rgba: [90, 140, 220, 255], pick_id: 77,
    }];
    let line = [RasterLine {
        endpoints: [[1.0, 1.0, 4.0], [92.0, 69.0, 4.0]], rgba: [200, 80, 30, 255], pick_id: 88,
    }];
    // The wrapper intentionally clears before each operation; check each
    // bounded-reference fallback independently against its serial primitive.
    let mut tri_actual = Framebuffer::new(97, 71);
    tri_actual.raster_triangles_tiled_parallel(&tri, 16, 4, 0);
    let mut tri_expected = Framebuffer::new(97, 71);
    tri_expected.clear([6, 8, 16, 255]);
    tri_expected.fill_triangle_pick(tri[0].vertices[0], tri[0].vertices[1], tri[0].vertices[2], tri[0].rgba, tri[0].pick_id);
    assert_eq!(tri_actual, tri_expected);
    let mut line_actual = Framebuffer::new(97, 71);
    line_actual.raster_lines_tiled_parallel(&line, 16, 4, 0);
    let mut line_expected = Framebuffer::new(97, 71);
    line_expected.clear([6, 8, 16, 255]);
    line_expected.draw_line_3d_pick(line[0].endpoints[0], line[0].endpoints[1], line[0].rgba, line[0].pick_id);
    assert_eq!(line_actual, line_expected);
}

#[test]
fn catalog_opt_in_parallel_line_tiles_match_serial_all_framebuffer_planes() {
    let catalog = ObservationCatalog {
        objects: (0..200).map(|i| CatalogObject {
            level: ObservationLevel::Universe,
            position: WorldPosition::from_meters([(i as f64 % 5.0) * 0.1, 0.0, 0.0]).unwrap(),
            radius_m: 0.0,
            geometry: Geometry::DomainBoundary { half_extent_m: 3.0 },
            source: RecordRef::Background,
        }).collect(),
    };
    let view = view_at([0.0, 0.0, 12.0]);
    let mut serial = Framebuffer::new(64, 64);
    let mut parallel = Framebuffer::new(64, 64);
    let _ = render_catalog_cpu(&catalog, &view, &mut serial, &RasterOptions::default());
    let mut opts = RasterOptions::default();
    opts.parallel_line_workers = 3;
    opts.tile_size_px = 16;
    let _ = render_catalog_cpu(&catalog, &view, &mut parallel, &opts);
    assert_eq!(parallel, serial);
}

#[test]
fn native_parallel_line_tiles_match_serial_framebuffer_for_cross_band_segments() {
    use cosmogenesis_viz::raster::RasterLine;
    let mut lines = vec![
        RasterLine { endpoints: [[-10.0, 4.0, 8.0], [95.0, 66.0, 4.0]], rgba: [210, 20, 30, 255], pick_id: 2 },
        RasterLine { endpoints: [[5.0, 62.0, 3.0], [88.0, 3.0, 3.0]], rgba: [10, 180, 60, 255], pick_id: 7 },
        RasterLine { endpoints: [[4.0, 4.0, 9.0], [90.0, 4.0, 9.0]], rgba: [20, 30, 220, 255], pick_id: 11 },
    ];
    for i in 0..96_usize {
        let x0 = ((i * 37) % 120) as f64 - 12.0;
        let y0 = ((i * 19) % 95) as f64 - 10.0;
        let x1 = ((i * 53 + 17) % 120) as f64 - 12.0;
        let y1 = ((i * 29 + 31) % 95) as f64 - 10.0;
        let z = if i % 4 == 0 { 6.0 } else { 4.0 + (i % 3) as f64 };
        lines.push(RasterLine { endpoints: [[x0, y0, z], [x1, y1, z]], rgba: [(i * 3) as u8, (i * 7) as u8, (i * 11) as u8, 255], pick_id: i as u32 + 12 });
    }
    let mut serial = Framebuffer::new(97, 71);
    serial.clear([6, 8, 16, 255]);
    for line in &lines { serial.draw_line_3d_pick(line.endpoints[0], line.endpoints[1], line.rgba, line.pick_id); }
    for tile_size in [16, 32, 64] {
        let mut parallel = Framebuffer::new(97, 71);
        parallel.raster_lines_tiled_parallel(&lines, tile_size, 3, 100_000);
        if parallel != serial {
            let idx = (0..97 * 71).find(|&i| parallel.pixels()[i*4..i*4+4] != serial.pixels()[i*4..i*4+4]
                || parallel.depth()[i] != serial.depth()[i] || parallel.pick_at(i%97,i/97) != serial.pick_at(i%97,i/97)).expect("mismatch plane");
            panic!("tile {tile_size} mismatch at ({},{}): rgba {:?}/{:?}, z {:?}/{:?}, pick {:?}/{:?}", idx%97,idx/97,
                &parallel.pixels()[idx*4..idx*4+4], &serial.pixels()[idx*4..idx*4+4],
                parallel.depth()[idx],serial.depth()[idx],parallel.pick_at(idx%97,idx/97),serial.pick_at(idx%97,idx/97));
        }
    }
}

#[test]
fn native_parallel_triangle_tiles_match_serial_framebuffer_on_shared_edges_and_depth_ties() {
    use cosmogenesis_viz::raster::RasterTriangle;
    let triangles = [
        RasterTriangle { vertices: [[2.0, 4.0, 8.0], [91.0, 7.0, 8.0], [40.0, 67.0, 8.0]], rgba: [210, 20, 30, 255], pick_id: 4 },
        RasterTriangle { vertices: [[40.0, 7.0, 5.0], [94.0, 67.0, 5.0], [10.0, 68.0, 5.0]], rgba: [10, 180, 60, 255], pick_id: 9 },
        RasterTriangle { vertices: [[2.0, 4.0, 8.0], [91.0, 7.0, 8.0], [40.0, 67.0, 8.0]], rgba: [20, 30, 220, 255], pick_id: 11 },
    ];
    let mut serial = Framebuffer::new(97, 71);
    serial.clear([6, 8, 16, 255]);
    for tri in &triangles { serial.fill_triangle_pick(tri.vertices[0], tri.vertices[1], tri.vertices[2], tri.rgba, tri.pick_id); }
    for tile_size in [16, 32, 64] {
        let mut parallel = Framebuffer::new(97, 71);
        parallel.raster_triangles_tiled_parallel(&triangles, tile_size, 3, 100_000);
        assert_eq!(parallel, serial, "tile size {tile_size}");
    }
}

#[test]
fn native_parallel_point_tiles_match_serial_pixels_depth_and_picks() {
    use cosmogenesis_viz::raster::RasterPoint;
    let points: Vec<_> = (0..120_u32).map(|i| {
        let x = ((i * 37) % 97) as f64 + 0.25;
        let y = ((i * 19) % 71) as f64 + 0.75;
        RasterPoint { x, y, z: 2.0 + f64::from(i % 7), radius_px: 2.3,
            rgba: [(i * 3) as u8, (i * 7) as u8, (i * 11) as u8, 255], pick_id: i + 1 }
    }).collect();
    let mut serial = Framebuffer::new(97, 71);
    serial.clear([6, 8, 16, 255]);
    let mut serial_count = 0_u64;
    for p in &points { if serial.splat_point_pick(p.x,p.y,p.z,p.radius_px,p.rgba,p.pick_id) { serial_count += 1; } }
    let mut parallel = Framebuffer::new(97, 71);
    let parallel_count = parallel.raster_points_tiled_parallel(&points, 16, 3, 10_000);
    assert_eq!(parallel_count, serial_count);
    assert_eq!(parallel, serial);
    let mut fallback = Framebuffer::new(97, 71);
    assert_eq!(fallback.raster_points_tiled_parallel(&points, 32, 1, 10_000), serial_count);
    assert_eq!(fallback, serial);
    // Exhausting metadata budget must safely take the same serial fallback.
    let mut bounded_fallback = Framebuffer::new(97, 71);
    assert_eq!(bounded_fallback.raster_points_tiled_parallel(&points, 16, 3, 1), serial_count);
    assert_eq!(bounded_fallback, serial);
}

#[test]
fn tile_bins_are_deterministic_bounded_and_reusable_for_candidate_sizes() {
    for tile_size in [16, 32, 64] {
        let budget = if tile_size == 64 { 3 } else { 8 };
        let mut bins = cosmogenesis_viz::raster::TileBins::new(128, 96, tile_size, budget);
        assert!(bins.insert_rect(7, [15, 15, 17, 17]));
        let expected = if tile_size == 16 { 4 } else { 1 };
        assert_eq!(bins.reference_count(), expected);
        assert!(bins.insert_rect(3, [127, 95, 140, 120]));
        assert_eq!(bins.reference_count(), expected + 1);
        let prior = bins.clone();
        assert!(!bins.insert_rect(9, [0, 0, 127, 95]));
        assert_eq!(bins.reference_count(), prior.reference_count());
        assert!(bins.tile(0).is_some());
        bins.clear();
        assert_eq!(bins.reference_count(), 0);
        assert!(bins.insert_rect(1, [0, 0, 0, 0]));
    }
}

#[test]
fn render_catalog_clears_stale_pixels_on_same_size_framebuffer() {
    let mut fb = Framebuffer::new(32, 24);
    fb.splat_point_pick(16.0, 12.0, 2.0, 3.0, [255, 10, 20, 255], 99);
    assert_ne!(fb.pixel(16, 12), Some([0, 0, 0, 0]));
    assert_eq!(fb.pick_at(16, 12), Some(99));
    let catalog = ObservationCatalog { objects: vec![] };
    let stats = render_catalog_cpu(&catalog, &view_at([0.0, 0.0, 0.0]), &mut fb, &RasterOptions::default());
    assert_eq!(stats.considered, 0);
    assert_eq!(fb.pixel(16, 12), Some([6, 8, 16, 255]));
    assert_eq!(fb.pick_at(16, 12), Some(0));
    assert!(fb.depth().iter().all(|d| d.is_infinite()));
}

#[test]
fn analytic_sphere_off_axis_tangent_bounds_cover_surface_without_overdraw_extent() {
    let mut fb = Framebuffer::new(64, 64);
    assert!(fb.ray_sphere_pick([2.0, 0.0, 8.0], 2.0, 48.0, 1.0, 100.0, [180, 120, 60, 255], 5));
    assert_eq!(fb.pick_at(57, 31), Some(5), "near the analytically projected right tangent");
    assert!(fb.depth()[31 * 64 + 59].is_infinite(), "outside the projected sphere bound");
}

#[test]
fn analytic_sphere_off_axis_grid_is_visible_pickable_and_depth_finite() {
    for ix in -3..=3 {
        for iy in -3..=3 {
            let center = [f64::from(ix), f64::from(iy), 10.0];
            let mut fb = Framebuffer::new(65, 65);
            fb.clear([6, 8, 16, 255]);
            assert!(fb.ray_sphere_pick(center, 1.0, 32.0, 0.1, 100.0, [90, 140, 220, 255], 123));
            let sx = (32.0 + 32.0 * center[0] / center[2]).round() as usize;
            let sy = (32.0 - 32.0 * center[1] / center[2]).round() as usize;
            let depth = fb.depth()[sy * 65 + sx];
            assert!(depth.is_finite() && depth < center[2], "off-axis hit depth for ({ix},{iy}): {depth}");
            assert_eq!(fb.pick_at(sx, sy), Some(123), "off-axis pick for ({ix},{iy})");
        }
    }
}

#[test]
fn analytic_sphere_far_plane_clips_surface_per_pixel_and_rejects_wholly_far_body() {
    let color = [120, 180, 240, 255];
    let mut beyond = Framebuffer::new(65, 65);
    beyond.clear([6, 8, 16, 255]);
    assert!(!beyond.ray_sphere_pick([0.0, 0.0, 8.0], 1.0, 32.0, 0.1, 5.0, color, 4));
    assert!(beyond.pixels().chunks_exact(4).all(|px| px == [6, 8, 16, 255]));
    let mut crossing = Framebuffer::new(65, 65);
    crossing.clear([6, 8, 16, 255]);
    assert!(crossing.ray_sphere_pick([0.0, 0.0, 6.0], 2.0, 32.0, 0.1, 5.0, color, 9));
    let depths: Vec<_> = crossing.depth().iter().copied().filter(|z| z.is_finite()).collect();
    assert!(!depths.is_empty());
    assert!(depths.iter().all(|z| (4.0..=5.0).contains(z)), "surface pixels must respect both sphere surface and far plane");
    assert!(crossing.pick_at(32, 32).is_some_and(|id| id == 9));
}

#[test]
fn catalog_sphere_center_behind_near_plane_can_still_render_visible_surface() {
    let catalog = ObservationCatalog {
        objects: vec![obj(ObservationLevel::Star, [0.0, 0.0, -1.5], 1.0, RecordRef::Particle { index: 7 })],
    };
    let mut fb = Framebuffer::new(32, 32);
    let stats = render_catalog_cpu(&catalog, &view_at([0.0, 0.0, 0.0]), &mut fb, &RasterOptions::default());
    assert_eq!(stats.spheres_drawn, 1);
    assert_eq!(fb.pick_at(16, 16), Some(1));
    assert!((1.0..=2.5).contains(&fb.depth()[16 * 32 + 16]));
}

#[test]
fn selected_catalog_rendering_preserves_original_pick_ids_without_mutating_catalog() {
    let catalog = ObservationCatalog {
        objects: vec![
            obj(ObservationLevel::Star, [0.0, 0.0, -5.0], 0.0, RecordRef::Particle { index: 0 }),
            obj(ObservationLevel::Star, [0.0, 0.0, -8.0], 0.0, RecordRef::Particle { index: 1 }),
        ],
    };
    let original = catalog.clone();
    let mut fb = Framebuffer::new(32, 32);
    let selected = [1_u32];
    let stats = cosmogenesis_viz::raster::render_catalog_cpu_selected(
        &catalog, &view_at([0.0, 0.0, 0.0]), &mut fb, &RasterOptions::default(), Some(&selected),
    );
    assert_eq!(stats.considered, 1);
    assert_eq!(fb.pick_at(16, 16), Some(2));
    assert_eq!(catalog, original);
}

#[test]
fn analytic_sphere_is_lit_depth_tested_and_pickable_including_near_crossing() {
    let mut fb = Framebuffer::new(64, 64);
    let visible = fb.ray_sphere_pick([0.0, 0.0, 8.0], 2.0, 48.0, 1.0, 100.0, [220, 160, 80, 255], 9);
    assert!(visible);
    assert_eq!(fb.pick_at(32, 32), Some(9));
    assert!(fb.depth()[32 * 64 + 32] < 8.0);
    assert_ne!(fb.pixel(32, 32), Some([220, 160, 80, 255]));

    fb.clear([0, 0, 0, 0]);
    // Center is behind the near plane, while the sphere's front surface is in front.
    assert!(fb.ray_sphere_pick([0.0, 0.0, 1.5], 1.0, 48.0, 1.0, 100.0, [10, 20, 30, 255], 10));
    assert_eq!(fb.pick_at(32, 32), Some(10));
    assert!(fb.depth()[32 * 64 + 32] >= 1.0);

    fb.clear([6, 8, 16, 255]);
    assert!(fb.ray_sphere_pick([0.0, 0.0, 8.0], 2.0, 48.0, 1.0, 100.0, [0, 200, 0, 255], 20));
    fb.splat_point_pick(32.5, 32.5, 5.0, 1.0, [200, 0, 0, 255], 21); // in front
    fb.splat_point_pick(32.5, 32.5, 7.0, 1.0, [0, 0, 200, 255], 22); // behind sphere surface
    assert_eq!(fb.pixel(32, 32), Some([200, 0, 0, 255]));
    assert_eq!(fb.pick_at(32, 32), Some(21));
}

#[test]
fn framebuffer_memory_accounting_includes_all_depth_and_pick_planes_and_reuses_capacity() {
    let mut fb = Framebuffer::new(10, 5);
    assert_eq!(fb.logical_memory_bytes(), 10 * 5 * 32);
    assert!(fb.allocated_memory_bytes() >= fb.logical_memory_bytes());
    let capacity_before = fb.allocated_memory_bytes();
    fb.resize(5, 5);
    assert_eq!(fb.logical_memory_bytes(), 5 * 5 * 32);
    assert_eq!(fb.allocated_memory_bytes(), capacity_before);
    fb.resize(10, 5);
    assert_eq!(fb.allocated_memory_bytes(), capacity_before);
}

fn view_at(pos_m: [f64; 3]) -> ViewTransform {
    ViewTransform {
        camera_pos: WorldPosition::from_meters(pos_m).unwrap(),
        orientation: Quat64::identity(),
        fov_y_rad: 1.0,
        aspect: 16.0 / 9.0,
        near_m: 1.0,
        far_m: 1.0e30,
        depth: DepthMapping::ReversedZ,
    }
}

fn obj(
    level: ObservationLevel,
    pos_m: [f64; 3],
    radius_m: f64,
    source: RecordRef,
) -> CatalogObject {
    CatalogObject {
        level,
        position: WorldPosition::from_meters(pos_m).unwrap(),
        radius_m,
        geometry: Geometry::Celestial,
        source,
    }
}

/// v22: perspective projection lands at the mathematically expected pixel.
#[test]
fn v22_perspective_projection_matches_expected_pixels() {
    let view = view_at([0.0, 0.0, 0.0]);
    let (w, h) = (1280.0, 720.0);
    // Straight ahead on -Z: dead center.
    let p = cosmogenesis_viz::raster::project_to_screen(
        &view,
        &WorldPosition::from_meters([0.0, 0.0, -100.0]).unwrap(),
        w,
        h,
    )
    .unwrap();
    assert!((p[0] - 640.0).abs() < 1.0e-9 && (p[1] - 360.0).abs() < 1.0e-9);
    assert!((p[2] - 100.0).abs() < 1.0e-9, "forward depth = 100 m");
    // Offset point: x_ndc = f/aspect * x / w with f = 1/tan(0.5).
    let p = cosmogenesis_viz::raster::project_to_screen(
        &view,
        &WorldPosition::from_meters([10.0, 0.0, -100.0]).unwrap(),
        w,
        h,
    )
    .unwrap();
    let f = 1.0 / 0.5_f64.tan();
    let x_ndc = f / (16.0 / 9.0) * 10.0 / 100.0;
    assert!((p[0] - 0.5 * (x_ndc + 1.0) * w).abs() < 1.0e-9);
}

/// v23: world-to-camera transforms are consistent (translation, rotation,
/// and the camera-look −Z convention).
#[test]
fn v23_world_to_camera_transforms() {
    let mut view = view_at([5.0, 0.0, 0.0]);
    // Translation: a point 3 m in front of the camera is at view z = -3.
    let v = view.view_space(&WorldPosition::from_meters([5.0, 0.0, -3.0]).unwrap());
    assert!((v[0]).abs() < 1.0e-9 && (v[1]).abs() < 1.0e-9 && (v[2] + 3.0).abs() < 1.0e-9);
    // Rotation is an isometry of the camera-relative vector (norm
    // preserved), and `view_space` == `inverse_rotate(camera_relative)`.
    view.orientation = Quat64::from_axis_angle([0.0, 1.0, 0.0], 0.7).unwrap();
    let world = WorldPosition::from_meters([9.0, 1.0, -4.0]).unwrap();
    let rel = view.camera_relative(&world);
    let vs = view.view_space(&world);
    let n = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    assert!(
        (n(rel) - n(vs)).abs() < 1.0e-9,
        "rotation preserves distance"
    );
    let expect = view.orientation.inverse_rotate(rel);
    for i in 0..3 {
        assert!((vs[i] - expect[i]).abs() < 1.0e-9);
    }
    // Focus invariant: after look_at(from, target), the target is in front
    // of the camera (positive forward depth) and projects near the center.
    let q = Quat64::look_at([0.0, 0.0, 0.0], [3.0, 2.0, -7.0]).unwrap();
    let mut v2 = view_at([0.0, 0.0, 0.0]);
    v2.orientation = q;
    let p = cosmogenesis_viz::raster::project_to_screen(
        &v2,
        &WorldPosition::from_meters([3.0, 2.0, -7.0]).unwrap(),
        1280.0,
        720.0,
    )
    .expect("look-at target must be visible");
    assert!(
        (p[0] - 640.0).abs() < 1.0e-6 && (p[1] - 360.0).abs() < 1.0e-6,
        "target centered"
    );
}

/// v24: depth ordering — nearer primitives win the buffer regardless of
/// draw order.
#[test]
fn v24_depth_ordering_is_near_wins() {
    let mut fb = Framebuffer::new(16, 16);
    let red = [255, 0, 0, 255];
    let green = [0, 255, 0, 255];
    fb.splat_point(8.0, 8.0, 10.0, 3.0, green); // far first
    fb.splat_point(8.0, 8.0, 1.0, 3.0, red); // near second
    assert_eq!(fb.pixel(8, 8), Some(red));
    // Far drawn later must not overwrite.
    fb.splat_point(8.0, 8.0, 5.0, 3.0, green);
    assert_eq!(fb.pixel(8, 8), Some(red));
}

/// v25: near and far clipping drops invisible geometry and clips segments
/// at the near plane.
#[test]
fn v25_near_and_far_clipping() {
    // Point behind the near plane is rejected by projection.
    let view = view_at([0.0, 0.0, 0.0]);
    assert!(
        cosmogenesis_viz::raster::project_to_screen(
            &view,
            &WorldPosition::from_meters([0.0, 0.0, -0.5]).unwrap(),
            100.0,
            100.0,
        )
        .is_none()
    );
    // Segment crossing the near plane is clipped to the visible part.
    let near = 1.0;
    let far = 1000.0;
    let (p0, p1) = clip_and_project_segment(
        [0.0, 0.0, -0.5],  // behind near (w = 0.5)
        [0.0, 0.0, -10.0], // in front (w = 10)
        near,
        far,
        1.0,
        1.0,
        128.0,
        128.0,
    )
    .expect("crossing segment survives partially");
    assert!(
        (p0[2] - near).abs() < 1.0e-9,
        "clipped endpoint sits on near"
    );
    assert!((p1[2] - 10.0).abs() < 1.0e-9);
    // Fully behind the camera: no segment.
    assert!(
        clip_and_project_segment(
            [0.0, 0.0, 2.0],
            [0.0, 0.0, 3.0],
            near,
            far,
            1.0,
            1.0,
            128.0,
            128.0,
        )
        .is_none()
    );
    // Fully beyond the far plane: no segment.
    assert!(
        clip_and_project_segment(
            [0.0, 0.0, -2000.0],
            [0.0, 0.0, -3000.0],
            near,
            far,
            1.0,
            1.0,
            128.0,
            128.0,
        )
        .is_none()
    );
}

/// v26: large-coordinate stability (cosmic scales ~1e23 m with the camera
/// inside the volume): projection and depth ordering stay correct.
#[test]
fn v26_large_coordinates_are_stable() {
    let c = 1.5e23;
    let view = view_at([c, c, c + 8.0e23]);
    let p = cosmogenesis_viz::raster::project_to_screen(
        &view,
        &WorldPosition::from_meters([c, c, c]).unwrap(),
        1280.0,
        720.0,
    )
    .expect("box center visible");
    assert!(p[0].is_finite() && p[1].is_finite() && p[2].is_finite());
    assert!(p[2] > 7.9e23 && p[2] < 8.1e23);
    // Depth ordering at cosmic scale: two objects 1e15 m apart at 8e23 m.
    let mut fb = Framebuffer::new(4, 4);
    let far = cosmogenesis_viz::raster::project_to_screen(
        &view,
        &WorldPosition::from_meters([c, c, c - 1.0e15]).unwrap(),
        4.0,
        4.0,
    )
    .unwrap();
    let near = cosmogenesis_viz::raster::project_to_screen(
        &view,
        &WorldPosition::from_meters([c, c, c + 1.0e15]).unwrap(),
        4.0,
        4.0,
    )
    .unwrap();
    assert!(near[2] < far[2], "f64 depth distinguishes cosmic distances");
    fb.splat_point(far[0], far[1], far[2], 2.0, [255, 255, 255, 255]);
    fb.splat_point(near[0], near[1], near[2], 2.0, [255, 0, 0, 255]);
    assert_eq!(
        fb.pixel(near[0] as usize, near[1] as usize),
        Some([255, 0, 0, 255])
    );
}

/// v27: framebuffer correctness — clear, bounds safety, and the pick map.
#[test]
fn v27_framebuffer_correctness_and_pick() {
    let mut fb = Framebuffer::new(8, 4);
    assert_eq!(fb.pixels().len(), 8 * 4 * 4);
    assert_eq!(fb.depth().len(), 8 * 4);
    assert_eq!(fb.pixel(0, 0), Some(cosmogenesis_viz::raster::VOID_RGBA));
    assert!(fb.pixel(8, 0).is_none() && fb.pixel(0, 4).is_none());
    // Out-of-frame splats are harmless.
    assert!(!fb.splat_point(50.0, 50.0, 1.0, 2.0, [1, 2, 3, 4]));
    assert!(!fb.splat_point(-5.0, 2.0, 1.0, 2.0, [1, 2, 3, 4]));
    // Pick ids land on winning pixels only.
    fb.splat_point_pick(2.0, 2.0, 5.0, 1.5, [9, 9, 9, 255], 7);
    assert_eq!(fb.pick_at(2, 2), Some(7));
    assert_eq!(fb.pick_at(5, 2), Some(0));
    fb.clear(cosmogenesis_viz::raster::VOID_RGBA);
    assert_eq!(fb.pick_at(2, 2), Some(0));
}

/// v28: point, line, and triangle primitives rasterize with depth tests.
#[test]
fn v28_point_line_triangle_primitives() {
    let mut fb = Framebuffer::new(32, 32);
    fb.fill_triangle(
        [4.0, 4.0, 5.0],
        [20.0, 4.0, 5.0],
        [12.0, 20.0, 5.0],
        [0, 0, 255, 255],
    );
    assert_eq!(fb.pixel(12, 8), Some([0, 0, 255, 255]), "inside triangle");
    assert_eq!(
        fb.pixel(2, 2),
        Some(cosmogenesis_viz::raster::VOID_RGBA),
        "outside"
    );
    fb.draw_line_3d([0.0, 16.0, 3.0], [31.0, 16.0, 3.0], [0, 255, 0, 255]);
    assert_eq!(
        fb.pixel(16, 16),
        Some([0, 255, 0, 255]),
        "line beats farther triangle"
    );
    fb.draw_line_3d([0.0, 16.0, 9.0], [31.0, 16.0, 9.0], [255, 255, 0, 255]);
    assert_eq!(
        fb.pixel(16, 16),
        Some([0, 255, 0, 255]),
        "farther line loses"
    );
    // Degenerate triangle is a no-op.
    fb.fill_triangle(
        [1.0, 1.0, 1.0],
        [1.0, 1.0, 1.0],
        [1.0, 1.0, 1.0],
        [255, 255, 255, 255],
    );
}

/// v29: deterministic rendering — identical scenes produce byte-identical
/// framebuffers and PNG encodings.
#[test]
fn v29_cpu_rendering_is_deterministic() {
    let catalog = sample_catalog();
    let l = 3.085677581491367e23;
    let render = || {
        let mut fb = Framebuffer::new(160, 90);
        let _ = render_catalog_cpu(
            &catalog,
            &framing_view(l),
            &mut fb,
            &RasterOptions::default(),
        );
        fb
    };
    let a = render();
    let b = render();
    assert_eq!(a.pixels(), b.pixels(), "pixels byte-identical");
    assert_eq!(a.depth(), b.depth(), "depth byte-identical");
    assert_eq!(
        a.encode_png().unwrap(),
        b.encode_png().unwrap(),
        "PNG byte-identical"
    );
}

/// v30: real-record visibility through the CPU backend — particles and
/// halos draw, the domain is a wireframe (no filled body), and rendering
/// never mutates the catalog (camera purity).
#[test]
fn v30_catalog_visibility_domain_and_purity() {
    let l = 3.085677581491367e23;
    let catalog = sample_catalog();
    let before = catalog.clone();
    let mut fb = Framebuffer::new(320, 180);
    let stats = render_catalog_cpu(
        &catalog,
        &framing_view(l),
        &mut fb,
        &RasterOptions::default(),
    );
    assert!(stats.points_drawn > 0, "particles visible");
    assert!(stats.triangles_drawn > 0, "halo billboards visible");
    assert!(stats.lines_drawn > 0, "domain wireframe visible");
    assert_eq!(before.objects, catalog.objects, "render is a pure read");
    // The domain never paints the void: void color still dominates the frame.
    let void = cosmogenesis_viz::raster::VOID_RGBA;
    let void_px = fb.pixels().chunks_exact(4).filter(|p| *p == void).count();
    assert!(
        void_px > fb.width() * fb.height() / 2,
        "wireframe must not obscure"
    );
    // Pick ids resolve back to catalog records on rendered geometry.
    let picked = (0..fb.height())
        .flat_map(|y| (0..fb.width()).map(move |x| (x, y)))
        .filter(|&(x, y)| fb.pick_at(x, y).unwrap_or(0) != 0)
        .count();
    assert!(picked > 0, "pick map must identify drawn objects");
}

/// Camera framing the sample catalog (box spans z ≈ 0..l; camera looks −Z
/// from beyond +z, so the volume lies in front).
fn framing_view(l: f64) -> ViewTransform {
    view_at([0.5 * l, 0.35 * l, 2.6 * l])
}

fn sample_catalog() -> ObservationCatalog {
    let l = 3.085677581491367e23; // 10 Mpc in meters (same space as Stage B exports)
    let mut objects = vec![CatalogObject {
        level: ObservationLevel::Universe,
        position: WorldPosition::from_meters([l / 2.0, l / 2.0, l / 2.0]).unwrap(),
        radius_m: 0.0,
        geometry: Geometry::DomainBoundary {
            half_extent_m: l / 2.0,
        },
        source: RecordRef::Background,
    }];
    for i in 0..64_u64 {
        let t = i as f64 / 64.0;
        objects.push(obj(
            ObservationLevel::CosmicWeb,
            [t * l, 0.25 * l, 0.5 * l + (t - 0.5) * 0.2 * l],
            0.0,
            RecordRef::Particle { index: i },
        ));
    }
    objects.push(obj(
        ObservationLevel::GalaxyCluster,
        [0.5 * l, 0.5 * l, 0.5 * l],
        0.05 * l,
        RecordRef::Halo { id: 1 },
    ));
    // An unplaced-style model record that IS placed here keeps the
    // 1:1 record mapping (fixture only; real galaxies are unplaced).
    objects.push(obj(
        ObservationLevel::Galaxy,
        [0.4 * l, 0.6 * l, 0.5 * l],
        0.005 * l,
        RecordRef::Galaxy { id: 1 },
    ));
    let _ = StellarSystemRecord {
        id: 1,
        position_m: [0.0, 0.0, 0.0],
        radius_m: 0.0,
    };
    ObservationCatalog { objects }
}

/// M0.6 regression (exact-identity picking): a marker's center pixel resolves
/// to the marker's owner even when a NEARER splat covers the pixel. Contested
/// center pixels resolve to the ENCLOSING (larger-radius) marker; equal radii
/// resolve to the nearer depth. Color and depth (the visuals) are untouched.
#[test]
fn m0_center_claim_pick_identity_beats_nearer_splat() {
    let mut fb = Framebuffer::new(8, 8);
    // A farther large marker centered exactly at pixel (3, 3)'s center.
    fb.splat_point_pick(3.5, 3.5, 10.0, 2.0, [200, 0, 0, 255], 7);
    fb.claim_center_pick(3.5, 3.5, 10.0, 2.0, 7);
    // A nearer small splat (foreground particle) covers the same pixel and
    // claims its own center there (its center is also in this pixel).
    fb.splat_point_pick(3.4, 3.4, 5.0, 1.0, [0, 200, 0, 255], 9);
    fb.claim_center_pick(3.4, 3.4, 5.0, 1.0, 9);
    // The enclosing (larger) marker owns the contested center pixel even
    // though the smaller claimant is nearer.
    assert_eq!(
        fb.pick_at(3, 3),
        Some(7),
        "contested center pixel must resolve to the enclosing marker"
    );
    // Equal radii: the nearer claimant wins.
    fb.claim_center_pick(3.5, 3.5, 4.0, 2.0, 11);
    assert_eq!(
        fb.pick_at(3, 3),
        Some(11),
        "radius tie resolves to nearer depth"
    );
    // A farther large marker cannot steal from a nearer equal-radius one.
    fb.claim_center_pick(3.5, 3.5, 9.0, 2.0, 15);
    assert_eq!(fb.pick_at(3, 3), Some(11));
    // The claim never touches visuals: the nearer splat's color stays.
    assert_eq!(fb.pixel(3, 3), Some([0, 200, 0, 255]));
    // Non-center pixels keep ordinary depth-tested pick semantics.
    fb.splat_point_pick(6.5, 6.5, 3.0, 0.5, [0, 0, 200, 255], 12);
    fb.splat_point_pick(6.5, 6.5, 2.0, 0.5, [0, 0, 100, 255], 13);
    assert_eq!(fb.pick_at(6, 6), Some(13));
    // An ordinary splat cannot steal a claimed center pixel.
    fb.splat_point_pick(3.5, 3.5, 1.0, 2.0, [1, 2, 3, 255], 14);
    assert_eq!(
        fb.pick_at(3, 3),
        Some(11),
        "splat must not steal a claimed center"
    );
}

/// M0.6 regression (end-to-end through `render_catalog_cpu`): two markers
/// whose centers share one pixel — the enclosing (larger) marker owns the
/// contested pixel's pick id even though the smaller one is nearer.
#[test]
fn m0_render_contested_center_pixel_resolves_to_enclosing_marker() {
    let view = view_at([0.0, 0.0, 0.0]);
    let far = WorldPosition::from_meters([0.0, 0.0, -2.0e22]).unwrap();
    let near = WorldPosition::from_meters([2.0e19, 2.0e19, -1.999e22]).unwrap();
    let big_far = CatalogObject {
        level: ObservationLevel::GalaxyCluster,
        position: far,
        radius_m: 2.0e20,
        geometry: Geometry::Celestial,
        source: RecordRef::Halo { id: 1 },
    };
    let small_near = CatalogObject {
        level: ObservationLevel::Star,
        position: near,
        radius_m: 0.0,
        geometry: Geometry::Celestial,
        source: RecordRef::Particle { index: 1 },
    };
    let catalog = ObservationCatalog {
        objects: vec![big_far, small_near],
    };
    let mut fb = Framebuffer::new(64, 64);
    let _stats = render_catalog_cpu(&catalog, &view, &mut fb, &RasterOptions::default());
    // Locate the shared pixel: the containing pixel of the far marker's
    // projected center.
    let p = cosmogenesis_viz::raster::project_to_screen(&view, &far, 64.0, 64.0).unwrap();
    let px = (p[0].floor() as usize).min(63);
    let py = (p[1].floor() as usize).min(63);
    // Object 1 (big, far) must own its center pixel; object 2 (small, near)
    // shares the pixel but must not steal it.
    assert_eq!(
        fb.pick_at(px, py),
        Some(1),
        "contested pixel ({px},{py}) must resolve to the enclosing marker (big_far)"
    );
}
