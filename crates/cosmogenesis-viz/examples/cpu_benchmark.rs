//! Stage C CPU rendering benchmark (directive §9).
//!
//! Measures the CPU software rasterizer on **deterministic synthetic point
//! sets** (512 / 4096 / 16384 / 65536) at 1280×720. Synthetic points are
//! clearly distinguished from science data: they are generated here solely
//! to measure renderer cost and are never presented as scientific results.
//! No GPU rendering API is involved.
//!
//! ```sh
//! cargo run --release --example cpu_benchmark -p cosmogenesis-viz -- [out.md]
//! ```

use std::fmt::Write as _;
use std::time::Instant;

use cosmogenesis_viz::catalog::{CatalogObject, Geometry, ObservationCatalog, RecordRef};
use cosmogenesis_viz::lod::ObservationLevel;
use cosmogenesis_viz::octree::{LodParams, OctreeParams, SceneOctree};
use cosmogenesis_viz::position::WorldPosition;
use cosmogenesis_viz::quat::Quat64;
use cosmogenesis_viz::raster::{Framebuffer, RasterLine, RasterOptions, RasterPoint, RasterTriangle, TileBins, render_catalog_cpu, render_catalog_cpu_selected};
use cosmogenesis_viz::transform::{DepthMapping, ViewTransform};

const BOX: f64 = 3.085_677_581_491_367_e23;

/// Deterministic synthetic point field (NOT scientific data).
fn synthetic_catalog(n: usize) -> ObservationCatalog {
    let mut s: u64 = 0x243F_6A88_85A3_08D3; // fixed seed
    let objects = (0..n)
        .map(|i| {
            let mut coord = || {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                ((s >> 11) as f64 / (1_u64 << 53) as f64) * BOX
            };
            let p = [coord(), coord(), coord()];
            CatalogObject {
                level: ObservationLevel::Universe,
                position: WorldPosition::from_meters(p).unwrap(),
                radius_m: 0.0,
                geometry: Geometry::Celestial,
                source: RecordRef::Particle { index: i as u64 },
            }
        })
        .collect();
    ObservationCatalog { objects }
}

fn framing_view() -> ViewTransform {
    ViewTransform {
        camera_pos: WorldPosition::from_meters([0.5 * BOX, 0.35 * BOX, 2.6 * BOX]).unwrap(),
        orientation: Quat64::identity(),
        fov_y_rad: 1.0,
        aspect: 16.0 / 9.0,
        near_m: BOX * 1.0e-6,
        far_m: BOX * 1.0e3,
        depth: DepthMapping::ReversedZ,
    }
}

fn main() {
    let out_path = std::env::args().nth(1);
    let (w, h) = (1280_usize, 720_usize);
    let mut report = String::new();
    writeln!(report, "# Stage C CPU rendering benchmark").unwrap();
    writeln!(report).unwrap();
    writeln!(
        report,
        "CPU software rasterizer (`cosmogenesis-viz::raster`) at {w}×{h}; deterministic synthetic point sets (NOT science data); catalog-render rows use the serial renderer; frame time includes PNG encode as presentation cost."
    )
    .unwrap();
    writeln!(report).unwrap();
    writeln!(
        report,
        "| points | frames | avg ms | median ms | p95 ms | clear ms (avg) | projection ms (avg) | raster ms (avg) | png encode ms (avg) | framebuffer bytes (all planes) |"
    )
    .unwrap();
    writeln!(report, "|---|---|---|---|---|---|---|---|---|---|").unwrap();
    let mut json_rows = Vec::new();
    for n in [512_usize, 4096, 16384, 65536] {
        let catalog = synthetic_catalog(n);
        let view = framing_view();
        let mut fb = Framebuffer::new(w, h);
        let opts = RasterOptions::default();
        let _ = render_catalog_cpu(&catalog, &view, &mut fb, &opts); // warm-up
        let frames = if n >= 65536 { 20 } else { 30 };
        let mut frame_ms = Vec::with_capacity(frames);
        let mut clear_ms = 0.0;
        let mut proj_ms = 0.0;
        let mut rast_ms = 0.0;
        let mut png_ms = 0.0;
        for _ in 0..frames {
            let t0 = Instant::now();
            let stats = render_catalog_cpu(&catalog, &view, &mut fb, &opts);
            let t1 = Instant::now();
            let png = fb.encode_png().expect("png encode");
            let t2 = Instant::now();
            frame_ms.push((t1 - t0).as_secs_f64() * 1.0e3 + (t2 - t1).as_secs_f64() * 1.0e3);
            clear_ms += stats.clear_ns as f64 / 1.0e6;
            proj_ms += stats.projection_ns as f64 / 1.0e6;
            rast_ms += stats.raster_ns as f64 / 1.0e6;
            png_ms += (t2 - t1).as_secs_f64() * 1.0e3;
            std::hint::black_box(&png);
        }
        frame_ms.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let avg = frame_ms.iter().sum::<f64>() / frames as f64;
        let median = frame_ms[frames / 2];
        let p95 = frame_ms[(frames * 95 / 100).min(frames - 1)];
        // Count every retained plane: RGBA8 + f64 depth + u32 pick +
        // f64 pick-claim radius + f64 pick-claim depth = 32 bytes/pixel.
        let fb_bytes = fb.allocated_memory_bytes();
        writeln!(
            report,
            "| {n} | {frames} | {avg:.2} | {median:.2} | {p95:.2} | {:.2} | {:.2} | {:.2} | {:.2} | {fb_bytes} |",
            clear_ms / frames as f64,
            proj_ms / frames as f64,
            rast_ms / frames as f64,
            png_ms / frames as f64
        )
        .unwrap();
        json_rows.push(format!(
            "{{\"points\":{n},\"frames\":{frames},\"avg_ms\":{avg:.4},\"median_ms\":{median:.4},\"p95_ms\":{p95:.4},\"clear_ms_avg\":{:.4},\"projection_ms_avg\":{:.4},\"raster_ms_avg\":{:.4},\"png_encode_ms_avg\":{:.4},\"framebuffer_bytes\":{fb_bytes}}}",
            clear_ms / frames as f64,
            proj_ms / frames as f64,
            rast_ms / frames as f64,
            png_ms / frames as f64
        ));
    }
    // Tile-binning microbenchmark: synthetic screen rectangles, no raster
    // writes. This measures metadata construction only, not tile-render speed.
    let mut seed = 0x6A09_E667_F3BC_C909_u64;
    let rects: Vec<[usize; 4]> = (0..16_384).map(|_| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let x = (seed as usize) % w;
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let y = (seed as usize) % h;
        let radius = ((seed >> 32) as usize % 12) + 1;
        [x.saturating_sub(radius), y.saturating_sub(radius), (x + radius).min(w - 1), (y + radius).min(h - 1)]
    }).collect();
    writeln!(report).unwrap();
    writeln!(report, "## Tile binning metadata microbenchmark").unwrap();
    writeln!(report, "Synthetic 16,384 inclusive screen-space rectangles; 10 repetitions; bounded references; binning only (no raster or threading).") .unwrap();
    writeln!(report, "| tile px | avg binning ms | references | tiles |").unwrap();
    writeln!(report, "|---:|---:|---:|---:|").unwrap();
    for tile_size in [16_usize, 32, 64] {
        let mut bins = TileBins::new(w, h, tile_size, rects.len() * 16);
        let start = Instant::now();
        let mut references = 0;
        for _ in 0..10 {
            bins.clear();
            for (i, rect) in rects.iter().enumerate() {
                assert!(bins.insert_rect(i, *rect), "benchmark reference budget");
            }
            references = bins.reference_count();
            std::hint::black_box(&bins);
        }
        let elapsed_ms = start.elapsed().as_secs_f64() * 100.0;
        writeln!(report, "| {tile_size} | {elapsed_ms:.3} | {references} | {} |", bins.tiles_x() * bins.tiles_y()).unwrap();
    }
    // Like-for-like point raster comparison: identical prepared screen points,
    // including a clear each frame, serial versus native tiled worker path.
    let mut point_seed = 0xBB67_AE85_84CA_A73B_u64;
    let points: Vec<RasterPoint> = (0..65_536).map(|i| {
        point_seed = point_seed.wrapping_mul(2862933555777941757).wrapping_add(3037000493);
        let x = (point_seed % w as u64) as f64 + 0.5;
        point_seed = point_seed.wrapping_mul(2862933555777941757).wrapping_add(3037000493);
        let y = (point_seed % h as u64) as f64 + 0.5;
        RasterPoint { x, y, z: 10.0 + (i % 100) as f64, radius_px: 2.0,
            rgba: [(i * 17) as u8, (i * 31) as u8, (i * 7) as u8, 255], pick_id: i as u32 + 1 }
    }).collect();
    let mut serial_fb = Framebuffer::new(w, h);
    let workers = std::thread::available_parallelism().map_or(1, usize::from);
    writeln!(report).unwrap();
    writeln!(report, "## Point-tile sequential/parallel comparison").unwrap();
    writeln!(report, "Same 65,536 prepared points at 1280×720; fifteen paired rounds per tile, alternating serial-first/parallel-first order; each operation clears; includes raster + clear, excludes projection and PNG. Reports median of fifteen timings. Worker count: {workers}.").unwrap();
    writeln!(report, "| tile px | serial median ms | tiled median ms | speedup |").unwrap();
    writeln!(report, "|---:|---:|---:|---:|").unwrap();
    for tile_size in [16_usize, 32, 64] {
        let mut tiled_fb = Framebuffer::new(w, h);
        serial_fb.clear([6,8,16,255]);
        for p in &points { std::hint::black_box(serial_fb.splat_point_pick(p.x,p.y,p.z,p.radius_px,p.rgba,p.pick_id)); }
        std::hint::black_box(tiled_fb.raster_points_tiled_parallel(&points, tile_size, workers, points.len() * 16));
        let mut serial_samples = Vec::with_capacity(15);
        let mut parallel_samples = Vec::with_capacity(15);
        for round in 0..15 {
            for parallel_first in [round % 2 == 1, round % 2 == 0] {
                let start = Instant::now();
                if parallel_first {
                    std::hint::black_box(tiled_fb.raster_points_tiled_parallel(&points, tile_size, workers, points.len() * 16));
                } else {
                    serial_fb.clear([6,8,16,255]);
                    for p in &points { std::hint::black_box(serial_fb.splat_point_pick(p.x,p.y,p.z,p.radius_px,p.rgba,p.pick_id)); }
                }
                let elapsed = start.elapsed().as_secs_f64()*1000.0;
                if parallel_first { parallel_samples.push(elapsed); } else { serial_samples.push(elapsed); }
            }
        }
        serial_samples.sort_by(f64::total_cmp);
        parallel_samples.sort_by(f64::total_cmp);
        let serial_ms = serial_samples[7];
        let parallel_ms = parallel_samples[7];
        writeln!(report, "| {tile_size} | {serial_ms:.2} | {parallel_ms:.2} | {:.2}× |", serial_ms / parallel_ms).unwrap();
    }
    // Direct-band triangle and line throughput comparisons. Commands are
    // deterministic synthetic screen-space geometry, not science records.
    let mut tri_seed = 0x3C6E_F372_FE94_F82B_u64;
    let triangles: Vec<RasterTriangle> = (0..4_096).map(|i| {
        tri_seed = tri_seed.wrapping_mul(2862933555777941757).wrapping_add(3037000493);
        let x = (tri_seed as usize % w) as f64;
        tri_seed = tri_seed.wrapping_mul(2862933555777941757).wrapping_add(3037000493);
        let y = (tri_seed as usize % h) as f64;
        let z = 4.0 + (i % 17) as f64;
        RasterTriangle { vertices: [[x,y,z], [(x+12.0).min((w-1) as f64),y+2.0,z], [x+5.0,(y+12.0).min((h-1) as f64),z]],
            rgba: [(i*13) as u8,(i*5) as u8,(i*19) as u8,255], pick_id: i as u32 + 1 }
    }).collect();
    let lines: Vec<RasterLine> = (0..4_096).map(|i| {
        tri_seed = tri_seed.wrapping_mul(2862933555777941757).wrapping_add(3037000493);
        let x = (tri_seed as usize % w) as f64;
        tri_seed = tri_seed.wrapping_mul(2862933555777941757).wrapping_add(3037000493);
        let y = (tri_seed as usize % h) as f64;
        let z = 4.0 + (i % 17) as f64;
        RasterLine { endpoints: [[x,y,z], [(x+96.0).min((w-1) as f64), (y+48.0).min((h-1) as f64),z]],
            rgba: [(i*11) as u8,(i*7) as u8,(i*3) as u8,255], pick_id: i as u32 + 1 }
    }).collect();
    let mut tri_serial_fb = Framebuffer::new(w,h);
    let mut line_serial_fb = Framebuffer::new(w,h);
    writeln!(report).unwrap();
    writeln!(report, "## Direct-band triangle and line comparison").unwrap();
    writeln!(report, "4,096 synthetic screen-space commands each, 1280×720, fifteen paired rounds per tile, alternating serial-first/parallel-first; includes clear. Reports median of fifteen timings. Worker count: {workers}; not a live catalog benchmark.").unwrap();
    writeln!(report, "| primitive | tile px | serial median ms | parallel median ms | speedup |").unwrap();
    writeln!(report, "|---|---:|---:|---:|---:|").unwrap();
    for tile_size in [16_usize,32,64] {
        let mut tri_parallel_fb = Framebuffer::new(w,h);
        let _ = tri_serial_fb.raster_triangles_tiled_parallel(&triangles,tile_size,1,triangles.len()*16);
        let _ = tri_parallel_fb.raster_triangles_tiled_parallel(&triangles,tile_size,workers,triangles.len()*16);
        let mut serial_samples=Vec::with_capacity(15); let mut parallel_samples=Vec::with_capacity(15);
        for round in 0..15 {
            for parallel_first in [round%2==1,round%2==0] {
                let start=Instant::now();
                if parallel_first { std::hint::black_box(tri_parallel_fb.raster_triangles_tiled_parallel(&triangles,tile_size,workers,triangles.len()*16)); }
                else { tri_serial_fb.clear([6,8,16,255]); for t in &triangles { tri_serial_fb.fill_triangle_pick(t.vertices[0],t.vertices[1],t.vertices[2],t.rgba,t.pick_id); } }
                let elapsed=start.elapsed().as_secs_f64()*1000.0;
                if parallel_first { parallel_samples.push(elapsed); } else { serial_samples.push(elapsed); }
            }
        }
        serial_samples.sort_by(f64::total_cmp); parallel_samples.sort_by(f64::total_cmp);
        let serial_ms=serial_samples[7]; let parallel_ms=parallel_samples[7];
        writeln!(report,"| triangles | {tile_size} | {serial_ms:.2} | {parallel_ms:.2} | {:.2}× |",serial_ms/parallel_ms).unwrap();

        let mut line_parallel_fb=Framebuffer::new(w,h);
        let _=line_serial_fb.raster_lines_tiled_parallel(&lines,tile_size,1,lines.len()*16);
        let _=line_parallel_fb.raster_lines_tiled_parallel(&lines,tile_size,workers,lines.len()*16);
        let mut serial_samples=Vec::with_capacity(15); let mut parallel_samples=Vec::with_capacity(15);
        for round in 0..15 {
            for parallel_first in [round%2==1,round%2==0] {
                let start=Instant::now();
                if parallel_first { std::hint::black_box(line_parallel_fb.raster_lines_tiled_parallel(&lines,tile_size,workers,lines.len()*16)); }
                else { line_serial_fb.clear([6,8,16,255]); for l in &lines { line_serial_fb.draw_line_3d_pick(l.endpoints[0],l.endpoints[1],l.rgba,l.pick_id); } }
                let elapsed=start.elapsed().as_secs_f64()*1000.0;
                if parallel_first { parallel_samples.push(elapsed); } else { serial_samples.push(elapsed); }
            }
        }
        serial_samples.sort_by(f64::total_cmp); parallel_samples.sort_by(f64::total_cmp);
        let serial_ms=serial_samples[7]; let parallel_ms=parallel_samples[7];
        writeln!(report,"| lines | {tile_size} | {serial_ms:.2} | {parallel_ms:.2} | {:.2}× |",serial_ms/parallel_ms).unwrap();
    }

    // Spatial LOD cost: construction is measured separately from per-view
    // selection on the same deterministic synthetic point catalog.
    let lod_catalog = synthetic_catalog(16_384);
    let lod_view = framing_view();
    let lod_params = LodParams { tau_px: 1.0, viewport_height_px: h as f64,
        fov_y_rad: lod_view.fov_y_rad, cap_objects_per_node: 2_048 };
    let mut build_ms = 0.0;
    let mut select_ms = 0.0;
    let mut selected_count = 0;
    for _ in 0..3 {
        let start = Instant::now();
        let tree = SceneOctree::build(&lod_catalog.objects, &OctreeParams::default());
        let middle = Instant::now();
        let selected = tree.select(&lod_view, &lod_params);
        let end = Instant::now();
        build_ms += middle.duration_since(start).as_secs_f64() * 1000.0;
        select_ms += end.duration_since(middle).as_secs_f64() * 1000.0;
        selected_count = selected.len();
        std::hint::black_box(selected);
    }
    writeln!(report).unwrap();
    writeln!(report, "## Octree LOD phase microbenchmark").unwrap();
    writeln!(report, "16,384 deterministic synthetic catalog points, three repeats; scene build and view selection measured separately; not a live-viewer performance claim.").unwrap();
    writeln!(report, "| objects | build ms avg | select/cull ms avg | selected |").unwrap();
    writeln!(report, "|---:|---:|---:|---:|").unwrap();
    writeln!(report, "| 16,384 | {:.3} | {:.3} | {selected_count} |", build_ms / 3.0, select_ms / 3.0).unwrap();
    // A deliberately separable two-cluster field measures whether the
    // frustum path actually rejects nodes rather than merely timing traversal.
    let mut cull_catalog = synthetic_catalog(16_384);
    for object in cull_catalog.objects.iter_mut().skip(8_192) {
        object.position = WorldPosition::from_meters([8.0 * BOX, 0.35 * BOX, 0.0]).unwrap();
    }
    let cull_tree = SceneOctree::build(&cull_catalog.objects, &OctreeParams::default());
    let mut cull_samples = Vec::with_capacity(7);
    let mut visible = Vec::new();
    for _ in 0..7 {
        let cull_start = Instant::now();
        visible = cull_tree.select(&lod_view, &lod_params);
        cull_samples.push(cull_start.elapsed().as_secs_f64() * 1000.0);
        std::hint::black_box(&visible);
    }
    cull_samples.sort_by(f64::total_cmp);
    let cull_ms = cull_samples[3];
    let selected_baseline = visible.iter().filter(|&&i| (i as usize) < 8_192).count();
    let selected_offscreen = visible.len() - selected_baseline;
    writeln!(report).unwrap();
    writeln!(report, "## Synthetic separated-cluster culling effectiveness").unwrap();
    writeln!(report, "16,384 objects: 8,192 synthetic points sampled in the baseline box plus 8,192 placed at x=8 box lengths (outside the camera frustum); single deterministic camera; seven selection repeats reported as a median; selection result count measures pruning, not render quality.").unwrap();
    writeln!(report, "| catalog objects | selected baseline | selected off-frustum | total rejected | selection median ms |").unwrap();
    writeln!(report, "|---:|---:|---:|---:|---:|").unwrap();
    writeln!(report, "| {} | {selected_baseline} | {selected_offscreen} | {} | {:.3} |", cull_catalog.objects.len(), cull_catalog.objects.len()-visible.len(), cull_ms).unwrap();
    // Measure the renderer hot path the live viewer uses after LOD selection:
    // complete catalog versus the selected index list. Warm both paths and
    // alternate operation order to reduce systematic drift.
    let mut all_fb=Framebuffer::new(w,h);
    let mut lod_fb=Framebuffer::new(w,h);
    let _=render_catalog_cpu(&cull_catalog,&lod_view,&mut all_fb,&RasterOptions::default());
    let _=render_catalog_cpu_selected(&cull_catalog,&lod_view,&mut lod_fb,&RasterOptions::default(),Some(&visible));
    assert_eq!(all_fb,lod_fb,"off-frustum record culling must not change rendered framebuffer");
    let mut all_samples=Vec::with_capacity(9); let mut lod_samples=Vec::with_capacity(9);
    for round in 0..9 {
        for lod_first in [round%2==1,round%2==0] {
            let start=Instant::now();
            if lod_first { let _=render_catalog_cpu_selected(&cull_catalog,&lod_view,&mut lod_fb,&RasterOptions::default(),Some(&visible)); }
            else { let _=render_catalog_cpu(&cull_catalog,&lod_view,&mut all_fb,&RasterOptions::default()); }
            let elapsed=start.elapsed().as_secs_f64()*1000.0;
            if lod_first { lod_samples.push(elapsed); } else { all_samples.push(elapsed); }
        }
    }
    all_samples.sort_by(f64::total_cmp); lod_samples.sort_by(f64::total_cmp);
    let all_median=all_samples[4]; let lod_median=lod_samples[4];
    writeln!(report).unwrap();
    writeln!(report,"## Synthetic live-viewer CPU render-path comparison").unwrap();
    writeln!(report,"Uses the same 16,384-object separated-cluster catalog as above; full catalog render vs the exact selected-index entry point used by the viewer. Nine paired alternating-order rounds; median; includes clear/projection/raster but excludes HTTP, PNG encoding, and LOD tree build/select. Full and selected framebuffer planes are asserted equal.").unwrap();
    writeln!(report,"| objects | selected | full render median ms | LOD-selected render median ms | speedup |").unwrap();
    writeln!(report,"|---:|---:|---:|---:|---:|").unwrap();
    writeln!(report,"| {} | {} | {:.2} | {:.2} | {:.2}× |",cull_catalog.objects.len(),visible.len(),all_median,lod_median,all_median/lod_median).unwrap();
    writeln!(report).unwrap();
    writeln!(report, "Notes:").unwrap();
    writeln!(
        report,
        "- CPU-generated pixels at every stage (world→camera→projection→depth-tested raster); no GPU rendering API. Presentation is a pixel-buffer blit; browser compositing is not a rendering dependency."
    )
    .unwrap();
    writeln!(
        report,
        "- Main catalog rows are serial. The microcomparison separately measures opt-in native tiled points; it is not enabled automatically; alternating-order paired medians vary substantially between invocations, with losses at most tile sizes and occasional gains."
    )
    .unwrap();
    writeln!(
        report,
        "- Current frame paths include explicit framebuffer clear, depth-tested point splats, clipped lines/triangles, analytic sphere surfaces, and a pick buffer. Octree node frustum tests are applied in LOD selection; this benchmark does not exercise that path."
    )
    .unwrap();
    writeln!(
        report,
        "- Opt-in tiled parallelism currently has direct framebuffer APIs for points, lines, and triangles; only point-only catalog frames and triangle-only halo-billboard frames are wired as catalog fast paths. Lines have an opt-in catalog fast path; randomized and all-plane parity tests pass after a tile-row ordering correction. No line performance benefit is established, so it stays opt-in. Spheres remain serial because they are bounding-rectangle ray workloads and no safe, beneficial tile implementation has been measured. No GPU, ray tracing, global illumination, volumetrics, or terrain is introduced."
    )
    .unwrap();
    print!("{report}");
    if let Some(path) = out_path {
        std::fs::create_dir_all(std::path::Path::new(&path).parent().unwrap()).unwrap();
        std::fs::write(&path, &report).unwrap();
        std::fs::write(
            path.replace(".md", ".json"),
            format!("[{}]", json_rows.join(",")),
        )
        .unwrap();
        eprintln!("benchmark report written to {path}");
    }
}
