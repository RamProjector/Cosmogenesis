# Milestone 1 performance (work in progress)

No optimization claim is made yet. Lineage candidate generation uses particle-to-halo indexes and accumulates only shared membership pairs, avoiding halo all-pairs comparisons. Current implementation materializes ordered BTreeMap membership indexes and a BTreeMap of shared pairs for each catalog pair; this is deterministic but has O(total memberships log N) indexing and memory proportional to the sampled memberships/observed overlaps. Galaxy evolution processes records grouped by lineage and does not integrate unrecorded intermediate time steps.

## Measured microbenchmark

Command: `cargo run -p cosmogenesis-universe --example milestone1_benchmark --quiet`, then three warm direct runs of `/var/tmp/cosmogenesis-target/debug/examples/milestone1_benchmark`; fourth run wrapped with Python `resource.getrusage(RUSAGE_CHILDREN)` for peak RSS. Environment: this workspace's current debug profile, local checked-in 7-catalog set (4096 particles; 40 retained halos across z=1/0.5/0), one process, no parallel workers. This is a microbenchmark, not a large-scale production estimate.

| Run | Catalog load | Lineage build | Path A evolution | Whole process wall | Max RSS |
|---|---:|---:|---:|---:|---:|
| warm 1 | 7.87 ms | 5.53 ms | 904.55 ms | — | — |
| warm 2 | 9.63 ms | 6.55 ms | 811.04 ms | — | — |
| warm 3 | 9.87 ms | 6.01 ms | 914.93 ms | 949.72 ms | 10,752 KiB |
| additional run | 30.45 ms | 13.27 ms | 842.26 ms | — | — |
| earlier run before final provenance fields | 7.60 ms | 5.36 ms | 922.74 ms | — | — |

Final output size estimate for serialized lineage: **25,956 bytes**; 7 catalogs, 17 overlap edges, 26 lineages and 40 galaxy states. The measurements show that matching is not the dominant cost at this scale; Path A setup/evolution (including deterministic enrichment setup) dominates. No before/after timing exists for these new pathways, because the prior code had no particle-derived lineage or Path A adapter; claiming a comparative speedup/regression would be invalid. Benchmark repeated suite runs after any measured optimization.

The checked-in validation set is small and is not a production-scale memory/performance proof. The closure-session state-classification and provenance-label changes add bounded per-state metadata; no new timing or memory measurement has been run after those changes, so no incremental cost is claimed. Existing gravity bottlenecks remain unchanged and documented: Ewald cost, P³M short-range scaling, PM interpolation overhead, and IC initialization cost.
