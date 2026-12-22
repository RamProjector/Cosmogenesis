# Performance Audit — Phase 0 Ground Truth

**Date:** 2026-12-19 · **Repo:** `55a776b`.
**Machine (executed `lscpu`/`free`/`uname`):** Intel Xeon @ 2.60 GHz, 2 vCPU, 1 GiB RAM, Linux 6.1.190+, rustc 1.85.1. All timings below were **executed today** on this machine with the release binary `/var/tmp/cosmogenesis-target/release/cosmogenesis` or `cargo bench` (release). Wall time + peak RSS measured via a Python `resource.getrusage` wrapper (`/usr/bin/time` is absent in this sandbox).

## 1. Benchmark suite (`crates/cosmogenesis-engine/benches/throughput.rs`, harness=false)

`cargo bench --bench throughput -p cosmogenesis-engine` (executed; release; warm-up step excluded):

| workload | config | steps | wall [s] | steps/s |
| --- | --- | --- | --- | --- |
| kepler N=2 | kepler_two_body | 10,000 | 0.0064 | **1,566,525** |
| stage_a (label says N=64; actually **N=512**) | stage_a_lattice, fixed_dt 5e12 s | 50 | 4.45 | **11.2** |
| first_cosmology N=512 | first_cosmology | 25 | 2.20 | **11.4** |

(The bench prints "direct O(N²) summation regime" — both lattice workloads default to Ewald. Label defect N=64→512 logged as P8.)

## 2. CLI wall/RSS probes (executed; release; `--quiet` where supported)

| Probe | wall [s] | peak RSS [MiB] | derived |
| --- | --- | --- | --- |
| `init` planck16 (N=4,096) | 0.037 | 10.7 | — |
| `run` planck16 32 steps, pppm n_grid=64 | 0.950 | 15.8 | ≈ 0.0206 s/step marginal + ≈0.09 s fixed startup |
| `init` planck32 (N=32,768) | 0.082 | 25.2 | — |
| `run` planck32 32 steps, pppm n_grid=64 | 6.292 | 27.9 | ≈ 0.20 s/step |
| `run` stage_a (N=512) 5 steps → 50 steps, Ewald | 0.529 → 4.514 | — | ≈ 0.0886 s/step marginal |
| `run` first_cosmology (N=512) 10 steps, **Ewald default** | 1.000 | 10.6 | 0.10 s/step |
| same snapshot, `--gravity-solver pppm --pm-grid 32` | 0.033 | 10.6 | 3.3 ms/step (**30×** faster) |
| same snapshot, `--gravity-solver pm --pm-grid 32` | 0.022 | 10.7 | 2.2 ms/step (**45×** faster) |

Snapshot sizes (executed `ls`): init 16³ = 1.18 MiB, checkpoint 16³ = 0.68 MiB; init 32³ = 9.49 MiB, checkpoint 32³ = 5.47 MiB.

## 3. Archived full-run timings (L2, `reports/science/`)

From `planck16_timing.txt` and `resolution_batch_timing.txt` (non-empty; the eight `planck16_*_time.txt` files are 0-byte — P7):
- planck16 init 0.5 s / 4.7 MiB; per-z runs 0.9–2.2 s each; total ≈ 10.7 s (matches README).
- planck32 z0 run 83.7 s / 22 MiB peak (matches README "83.7 s, 22 MB").

## 4. Hotspot analysis (ranked)

| Rank | Hotspot | Evidence | Fix horizon |
| --- | --- | --- | --- |
| H1 | **Ewald O(N²) is the silent default** for configs without `gravity_solver` (`gravity/solvers.rs:256` `ComovingSolverConfig::default()`): 0.10 s/step at N=512 vs 2–3 ms/step for PM/P³M | executed solver swap on identical snapshot | Phase 1/3 policy + docs |
| H2 | P³M short-range linked-cell + TSC deposit at 32³ on 2 vCPU: 0.20 s/step; full z-run ~84 s | executed + archived | Phase 3 (parallelism, cell tuning) |
| H3 | Single-threaded engine: no `par_iter` anywhere (grep) — 1 of 2 vCPU used | grep | Phase 3 |
| H4 | Snapshot JSON serialization: 5.5–9.5 MiB per 32³ snapshot; `pretty_snapshots` doubles it | executed `ls` | Phase 3 (binary/checkpoint format) |
| H5 | Fixed ~0.09 s startup per `run` invocation (config load + IC check + schema) | derived from step probes | minor |

## 5. Memory ceilings

- `MAX_CONFIG_PARTICLES = 262,144 (64³)` (`storage/config.rs:28`).
- Scaling estimate from 32³ (27.9 MiB for 32 steps): 64³ ≈ 8× particles → payload ≈ 44 MiB + 64³ grid state ≈ +13–25 MiB + 43 MiB snapshot strings — feasible in 1 GiB but marginal with `pretty_snapshots`; **must be probed, not promised** (S6).

## 6. Rules applied

Performance claims here are only what was executed or read from non-empty archived logs. Prior-session throughput numbers (kepler 2.91M steps/s etc.) are superseded by today's measurements and must not be re-quoted. "Build success ≠ performance parity" — no GPU/parallel speedups are claimed anywhere.
