# Rendering Architecture — V1–V15 Visual Fidelity Directive Integration

**Date:** 2026-12-19. Maps the Visual Fidelity & High-Performance Rendering
Directive (V1–V15) onto the repository's measured state. Two presentation
systems exist; both consume the authoritative simulation state read-only.

**Systems (V14 step 1 — data-source audit, complete here):**
1. `cosmogenesis-viewer` + `cosmogenesis-viz` (in-repo): CPU rasterizer
   (perspective projection, f64 depth buffer, point/line/triangle, pick
   buffer, PNG encode, deterministic), free-fly camera, object browser by
   category, selection/inspector showing real observation records and
   provenance, live simulation sync (pause/resume), procedural visual
   markers with source-record provenance (`docs/PHYSICS.md`-adjacent Stage C
   records; `reports/benchmarks/cpu_renderer_benchmark.md`).
2. `engine-web/` (workspace-level console, untracked by this repo): browser
   canvas renderer of `/api/snapshot` JSON + full-CLI surface (46/46 route
   parity), report runner with digest. Camera normalization is
   presentation-only (scene bbox-mid); authoritative positions untouched.

**Provenance discipline already in place (V2/V13 — preserve):**
`ProvenanceClass`, `ModelIdentity`, `PositionSource`,
`SpatialInfo::unplaced()` + `spatial_note`s; synthesized visual
representations tagged (`-- synthesized visual representation --`); pin w20:
particle-only mode never fabricates statistical layers; FoF halos placed at
`FofCenterOfMass`; Monte-Carlo EPS hosts/galaxies/planets shown as unplaced
records, never as resolved galaxies.

## Status matrix

| Req | Requirement | State | Gap / next |
| --- | --- | --- | --- |
| V1 | Two accuracies kept distinct | ACTIVE | Both tracked: engine validation (VALIDATION.md) vs render-fidelity gates (V12) |
| V2 | Renderer displays the actual universe | STRONG FIT | Prohibition list matches existing pins (w20, synthesized tags, unplaced notes). Keep as regression tests |
| V3 | Visual Levels 1–5 | PARTIAL | L2 (halo catalogues) + record-level L3–L5 exist; missing: L1 density-field/cosmic-web visualization from particle data, L2 halo boundaries/substructure/merger display, L3–L5 resolved-vs-modeled presentation tiers |
| V4 | LOD physically honest | RULES BIND WHEN IMPLEMENTED | No LOD yet; required aggregation metadata (source IDs, mass, counts, extent, representation type, sim time) is a design constraint for the LOD milestone |
| V5 | Visual physics (luminosity/color/effects/scale) | PARTIAL | Marker colors are documented visualization mappings (not spectra) — keep labels; missing: physically derived luminosity pipeline (ties to stellar-population models), explicit size-exaggeration labels, light-cone policy (none implemented — snapshot views must say so) |
| V6 | Visual quality + dual view modes | PARTIAL | Scientific view ≈ current inspector/browser; exploration view + AA/tone-mapping/HDR/quality tiers owed; no cinematic effects that obscure data |
| V7 | Persistent viewer, spatial queries, culling, batching, streaming, precision, interpolation, threading | PARTIAL | App persists scene/camera; picking is linear-scan (no spatial index); no frustum culling/batching/streaming; camera-relative normalization exists (float-origin work owed); snapshot-only motion (no interpolation); render loop separate from engine step ✓ |
| V8 | CPU-first + optional acceleration | FIT | CPU raster baseline exists; no GPU claims made anywhere (keep); web console is browser-rendered — never described as engine GPU acceleration |
| V9 | Adaptive quality without scientific degradation | NOT IMPLEMENTED | Rules bind: quality profiles affect render cost only; quality-lock setting required |
| V10 | Dynamic range / navigation precision | PARTIAL | bbox-mid camera normalization (honest); depth precision / floating origin / stable picking over 1e26-scale ranges owed (i18b pins recorded the camera-[0,0,2e25] and v1-404 behind-camera findings) |
| V11 | Rendering benchmark suites + reference captures | PARTIAL | `reports/benchmarks/cpu_renderer_benchmark.md` (512–65,536 pts @1280×720) and historical 144/144 interaction checks at 6 resolutions were reported; screenshots/transcripts were removed at user request. The optional harness is `tests/viewer/ui_review_session.py`; missing: 8 required scenes from real simulation data, frame-time percentiles, formal image comparison and approved persistent reference captures |
| V12 | Dual performance + fidelity gates | POLICY ACTIVE | Every rendering change must pass BOTH gates; single-gate optimizations are incomplete |
| V13 | Scientific detail controls visual detail | STRONG FIT | Synthesized tags + unplaced notes + inspector provenance already enforce this; extend to LOD tiers |
| V14 | Implementation order | STEPS 1–2 DONE (this doc) | Next: steps 3–4 (visual performance baselines + scientific reference captures), then steps 5+ as bounded milestones |
| V15 | End-state | PENDING | Both halves measured at close |

## V14 program — bounded milestone order

1. ✅ Audit rendering data source (above).
2. ✅ Mismatch list (above "Gap / next" column; particle→halo→galaxy chain
   disconnection is the science-side root cause — Phase 4 M-A1 work).
3. **Next — visual performance baselines:** frame-time/FPS/percentiles,
   picking time, scene-update time, startup, peak render memory on real
   simulation snapshots across the resolution matrix → `reports/rendering/`.
4. **Scientific reference captures:** fixed camera + snapshot + settings +
   viewport; golden captures for fidelity-gate comparison.
5. Separate authoritative physical state from render state (versioned
   immutable snapshot → render cache).
6. Persistent rendering architecture hardening (spatial index, picking).
7. Data-driven hierarchical LOD honoring V4 metadata rules.
8. Batching/streaming (V7.4/V7.5).
9. Astronomical rendering quality (V6) + dual view modes.
10. Precision-safe large-scale navigation (V10).
11. CPU optimization + optional acceleration (V8), each through V12 dual gates.
12. Complete rendering regression tests (V11).

Rule of the program (V14): preserve working renderer components; never
redesign the viewer before the data flow is established (done above); every
significant optimization re-validates visual fidelity.
