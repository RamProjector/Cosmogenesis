# COSMOGENESIS — Research Notes (Consolidated)

One document, one focused section per research subject. Consolidated and
condensed 2026-12-16 from former working notes under `reports/research/`
(Stage B/C research addenda) and `docs/RESEARCH_IMPROVEMENTS.md` (P0–P3
survey + passes 2–14). The former `reports/research/` path is not present in
the current tree; this document is the maintained consolidated reference.
Citations are preserved at claim level.

---

## 1. Galaxy spatial anchors — can Monte-Carlo merger-tree galaxies be placed in the particle volume?

**Verdict: NO.** No scientifically defensible spatial mapping exists in the
current data. Galaxy records are **spatially unplaced** objects: full physical
properties observable, no invented coordinates.

Evidence:

1. **Monte-Carlo EPS trees carry no spatial information by construction**
   (A&A 2009 review of tree-building methods; Parkinson et al. 2008 design MC
   trees so positions come from an N-body simulation, never the tree).
2. **Galaxy-formation calculations on MC branches work where positions are not
   needed** (Galacticus tree-augmentation, arXiv:1604.02147): grafted MC
   branches "lack positional information … generally not necessary".
3. **Every published placement method anchors to subhalo identity in the same
   N-body realization** — SHAM (arXiv:1303.3586) at the potential minimum of
   self-bound subhalos; L-GALAXIES/MillenniumTNG (arXiv:2210.10419) at the
   most-bound particle; GALFORM-GP14 (arXiv:1609.09520) orbit-tracking the
   most-bound particle of the latest resolved subhalo. Our MC hosts have no
   such link to FoF halos or particles.
4. **Rank-matching MC hosts onto FoF halos would fabricate identity** —
   abundance matching without subhalos invents a link the data does not carry.

Upgrade path (named, not claimed): live merger trees extracted from the
particle data would give tree nodes real halo identities and unlock defensible
positions.

## 2. Engine gaps & the "Universe Plane" UI (2026-12-18)

Question: what is worth implementing next in the engine, and what would a
SpaceEngine-class 3D universe UI — better — look like on a bitwise-deterministic
engine? Source takeaways: SpaceEngine manual (3 camera modes; autopilot with
speed auto-tuning; journey log; F2/F3 browsers; L/K/J time keys; FOV control),
`rewind` ("git for long stochastic runs": O(√T) checkpoints + seed → exact
state at any step, forkable counterfactual timelines), Prebiotico (reversible
scrubbing timeline), Agamotto (onion-skin trails), ARGOS (browser cosmological
visual analytics: brushing/linking, 3D lasso, exportable filter queries =
provenance, <500 ms budget), Ascent/Trame steering.

Prioritized engine gaps: (1) checkpoint + seed regeneration and timeline
scrubbing on the existing deterministic core; (2) multi-rate scheduling and
long-horizon checkpointing `[I4]`; (3) live parameter steering with
provenance. UX deltas vs SpaceEngine: no fake content (unresolved regions
labelled), provenance on every object, exact-deterministic time travel.

Concept: **"Time-Flight"** — navigate time as a flight axis; deterministic
scrubbing with ghost trails. Build plan "Universe Plane": stage the camera/
navigation UX onto the existing viewer first, then timeline scrubbing.

## 3. CPU software rendering & procedural generation (2026-12-18)

Question: which CPU rendering approach fits COSMOGENESIS, and what to adopt
from `.kkrieger`/`.werkkzeug3` — without over-claiming?

Comparison verdict:

| Approach | Verdict |
| --- | --- |
| Pure software rasterization into an RGBA framebuffer | **SELECTED.** Consumes observation records directly; zero graphics-API dependency; deterministic/testable. Evidence: Zed `gpui_software` (27–60× vs GPU-API emulation on CPU), `cpu_rasteriser` tile rasterization, `cvkg-render-software` RGBA+depth fallback. |
| GPU-API emulation on CPU (llvmpipe/WARP) | Rejected: unnecessary overhead for CPU rendering; would make a GPU API mandatory. |
| `pixels` crate (wgpu texture upload) | Rejected: wgpu is a banned mandatory dependency. |
| `minifb`-style OS blit | Presentation path, not a renderer; our sandbox has no display server. |
| Batched point rendering (arXiv 2204.01287) | Techniques adopted for particle splatting (batching, culling, LOD caps, sub-pixel floor). |
| Software ray tracing | Out of scope. |

Implementation: `cosmogenesis-viz::raster` — RGBA8 + f32 depth buffers, f64
projection on `WorldPosition`/`ViewTransform`, deterministic tile binning, DDA
lines with near-plane clipping, barycentric triangles; presentation via PNG
capture and a thin canvas-2D blit of CPU-produced pixels. No
wgpu/WebGPU/Vulkan/Metal/OpenGL/CUDA in the renderer's dependency tree.

Procedural philosophy from `.kkrieger` (97,280-byte FPS): assets stored as
**generation history (operator graphs + parameters), not pixels/vertices**.
Adopt: history-as-asset for procedural content; do NOT claim comparable
compression for scientific data.

## 4. Improvement survey P0–P3 and research passes (2026-12-16/17)

Status legend: ✅ implemented & pinned · 📄 documented only · ⏳ deferred.

- **P0-1** Interlaced mass assignment for `P(k)` — ✅ `--interlaced`
  (Sefusatti+2016 two-grid paint; sub-0.01 % systematics to Nyquist with 4th
  order interpolation [arXiv:1512.07295]); pinned `s10`.
- **P0-2** Photoionization at `T_r`, recombination at `T_m` in the Peebles
  model — ✅ `saha_rhs_general(n_H,T_m,T_r)` (HyRec/CosmoRec practice);
  historical pins unchanged.
- **P0-3** Time-reversible adaptive timestepping — ✅ `solve_reversible_step`
  (Dehnen 2017 symmetric step relations); pinned `g13`.
- **P0-4** RECFAST fudge-factor diagnostic band for `z_*` — ✅
  `--alpha-b-fudge` diagnostic (crossings robust ≤ 0.2; freeze-out 10–12 %
  sensitive); never silently adopted.
- **P1-5** 2LPT ICs — ⏳ (kill Zel'dovich transients; Phase 6+).
- **P1-6** Re-centered SO masses + iterative unbinding — ⏳ (halo finder
  bridging/virial-proxy caveats remain documented).
- **P1-7** Softening advisory (optimal-softening theory) — ✅ `validate`
  prints `eps/dq` + P03 α=2/α=4 band; pinned.
- **P1-8** Transfer-function fidelity beyond EH98 — ⏳ options researched.
- **P2-9** `[I4]` multi-rate scheduler & long-term checkpointing — design v2
  researched (pass 12); not implemented.
- **P2-10/11** Determinism under parallelism (scope claims pinned) · binary
  snapshots (defer trigger defined).
- **Pass 2** Checkpoint crash-safety verified (one gap closed); FoF honesty &
  percolation surfacing applied; timestep-criterion completeness applied;
  determinism scope made honest (same-target/toolchain claim; optional
  pure-Rust `libm` hardening deferred); recombination systematics documented.
- **Pass 3** Pre-Phase-7 audit of `cosmogenesis-stars`.
- **Pass 5** Natural-evolution & distant-observation requirements researched.
- **Pass 6** Control-plane standards — researched → applied.
- **Pass 8** SpaceEngine camera movement & large-scale observation (Run 22) —
  camera UX inventory applied to the viewer design.
- **Pass 9** Efficient multiscale universe simulation (Run 23).
- **Passes 10–11** Gap closure before Phase 8; planetary formation &
  interiors sources (Runs 24–25).
- **Pass 12** Multi-rate coupling & long-term checkpointing (Run 26).
- **Pass 13** LOD observation & 1:1 rendering (Run 27).
- **Pass 14** Convergence methodology (symplectic leapfrog energy envelopes;
  published in `docs/VALIDATION.md`).

Superseded named upgrades (documented future work, not in the verified model
set): TreePM, self-consistent F [P08 eq. 5], f_EC two-phase ISM, Fraedrich
merge-aggregates, planet orbit phases.
