#!/usr/bin/env python3
"""Accuracy report generator for COSMOGENESIS.

Runs the real verification instruments (reference_suite val1–val5 and the
release throughput benchmark), extracts their measured numbers, and writes a
timestamped accuracy report embedding them together with the static accuracy
ledger and scope statements. Reports land in reports/logs/ and the newest is
mirrored to reports/latest.md. Nothing here asserts wall-clock values as a
pass criterion — timing is published only.
"""

import argparse
import datetime
import os
import re
import subprocess

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
REPORTS = os.path.join(REPO, "reports")
LOGS = os.path.join(REPORTS, "logs")


def run(cmd, timeout=2400):
    try:
        p = subprocess.run(
            cmd, shell=True, capture_output=True, text=True, cwd=REPO, timeout=timeout
        )
        return (p.stdout or "") + (("\n[stderr]\n" + p.stderr) if p.stderr else "")
    except subprocess.TimeoutExpired:
        return "ERROR: command timed out"


def grab(pattern, text, default="(not measured in this run)"):
    m = re.search(pattern, text, re.S)
    return m.group(0).strip() if m else default


LEDGER_A = """\
### A. Verified exact / machine-precision math

| Component | Evidence |
| --- | --- |
| Float round-trips | 0-ULP JSON round-trip (`float_roundtrip`), bit-exact SHA-256 payloads; SI↔code units snapped to powers of two (0-ULP) |
| Physical constants | computed in 50-digit decimal, rounded to f64, cross-checked 1e-14–1e-15 |
| FLRW background integrals | adaptive Gauss–Kronrod rel. tol 1e-13; Brent 1e-13; exact EdS/de Sitter/Milne/radiation solutions matched < 1e-12; exact turnaround-singularity removal |
| Kepler 2-body | circular-orbit radial oscillation matches analytic ½(ωΔt)² bound to < 0.1% (G3); zero secular drift over 20 orbits |
| Ewald summation | α-invariance at ε=0 measured 1.023e-15 (G7); cutoff convergence pinned; lattice zero-force symmetry |
| PM/P³M forces | zero self-force; Σ mᵢgᵢ = 0 at machine precision; TSC sinc⁻⁶ deconvolution suppresses aliasing 30–55× vs CIC |
| RNG | exact symmetric open-(0,1) mapping (zero rounding); stateless Box–Muller = exact stream continuation |
| Mass/energy budgets | stellar ejecta closure Σ ejecta = M − M_rem exact (W7 = exactly 1.4 M☉); galaxy baryon budget conserved every step |
| Time reversibility | adaptive steps symmetrized (Dehnen 2022): Kepler round-trip ≤ 1e-10 |
"""

LEDGER_B = """\
### B. Numerical approximation — measured error bounds

| Method | Measured accuracy |
| --- | --- |
| Leapfrog KDK (core integrator) | second order measured (slopes [2.0066, 2.0018, 2.0004, 2.0001] G5; val1 below); energy error bounded non-secular |
| Layzer–Irvine bookkeeping | 2nd-order trapezoid, O(Δln a²) ratios [3.58, 3.90] measured (G10) |
| Linear growth D(a), f(a) | RK4, Δln a ≤ 0.002, seeded on the exact Mészáros mode |
| Adaptive CFL timestep | time-reversible but breaks exact symplecticity (documented trade-off) |
| Power spectrum | CIC/TSC + window deconvolution; pinned against lattice sine benchmarks (s9) |
"""

LEDGER_C = """\
### C. Calibrated / parametric models (accurate as fits)

| Model | Calibration quality |
| --- | --- |
| Stellar tracks (M–L, t_MS ∝ M^-2.5) | solar star exact (10 Gyr, 1 L☉, 5772 K); 0.88 M☉ ↔ 13.8 Gyr within 2% — parametric, not SSE/BSE physics |
| Transfer function | Eisenstein & Hu 1998 canonical tf_fit.c (~1–2% of Boltzmann codes) |
| Type Ia DTD | Maoz & Graur 2017, normalization exact in closed form (1.3e-3 M☉⁻¹) |
| Merger trees | Parkinson 2013 excursion-set with measured calibration variance (mt8) |
| Galaxy/ISM | Kennicutt–Schmidt 1.4 etc. — single-zone, exact internal budgets, simplified physics |
"""

LEDGER_D = """\
### D. Known systematics & unmodeled effects

1. Recombination: Peebles 3-level atom → z★ = 1079.2 vs Planck 1089.92 (~1% off); not precision-CMB grade (NUMERICAL_METHODS §14 accuracy ladder).
2. FoF halos: isodensity-surface mass (true edge δ ≈ 74–81, Warren 2006 / More 2011), not spherical-overdensity; percent-level mass-function bias; `virial_radius_proxy` provided.
3. Plummer softening distorts physics below ε (softening-breach steps tracked in RunSummary).
4. Newtonian gravity only — no GR N-body corrections (appropriate at these scales; stated).
5. Zel'dovich (1LPT) ICs — transients until structures form; no 2LPT.
6. Discreteness/shot noise; small-N boxes are demonstration level.
7. libm caveat: regeneration on another CPU/OS may differ ≤ 1 ULP in transcendentals (snapshot reload stays bit-exact).
"""

SCOPE = """\
## Scope & waivers

Every quantity in this report is measured on the verified models and regimes
only. `stage_a_lattice` / `planck_lcdm_box` are IC-level fixtures (executed
reference problems: `kepler_two_body`, `first_cosmology`). GPU rendering is
outside the verified set (LIMITATIONS §15). Superseded named upgrades
(TreePM, self-consistent F, f_EC, SSE/BSE, Fraedrich merge-aggregates,
planet orbit phases) are future work not covered by these claims. See
`docs/CERTIFICATION.md` for criterion-by-criterion verdicts and
`docs/VALIDATION.md` for the published run tables.
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--skip-suite", action="store_true", help="skip val1–val5 run")
    ap.add_argument("--skip-bench", action="store_true", help="skip throughput bench")
    args = ap.parse_args()
    os.makedirs(LOGS, exist_ok=True)

    suite_out = ""
    bench_out = ""
    if not args.skip_suite:
        suite_out = run("cargo test --test reference_suite -- --nocapture")
    if not args.skip_bench:
        bench_out = run("cargo bench --bench throughput -p cosmogenesis-engine")

    conv = grab(
        r"val1 convergence table.*?(?=\ntest val1)", suite_out,
        "(run without --skip-suite to measure)",
    )
    val3 = grab(r"val3 long-run envelopes:[^\n]*", suite_out)
    val4 = grab(r"val4 reproducibility digest: [0-9a-f]+", suite_out)
    val5 = grab(r"test val5[^\n]*", suite_out)
    totals = grab(r"test result: ok\.[^\n]*", suite_out)
    bench = grab(
        r"\| workload \|.*?(?=\n# particle)", bench_out,
        "(run without --skip-bench to measure)",
    )

    now = datetime.datetime.now()
    stamp = now.strftime("%Y-%m-%d %H:%M") + " (Asia/Manila)"
    md = f"""# COSMOGENESIS — Accuracy Report

_generated {stamp} by `scripts/generate_accuracy_report.py` — regenerate with
`python3 scripts/generate_accuracy_report.py`. Wall-clock numbers are published
measurements only; no test asserts them._

## 1. Formal convergence study (val1, kepler two-body, leapfrog KDK)

Metric: maximum relative energy-drift envelope over the trajectory (symplectic
errors oscillate bounded; final-drift reads are phase artifacts). Observed
order measured numerically, pinned in band [1.5, 2.5].

{conv}

## 2. Long-duration stability (val3, first_cosmology, 2000 steps)

{val3}

## 3. Cross-run reproducibility (val4) & resume integrity (val5)

{val4}

`{val5}`

Suite totals: `{totals}`

## 4. Measured throughput (release, machine-dependent)

{bench}

## 5. Accuracy ledger

{LEDGER_A}
{LEDGER_B}
{LEDGER_C}
{LEDGER_D}
{SCOPE}
"""
    fname = "accuracy-" + now.strftime("%Y%m%d-%H%M") + ".md"
    path = os.path.join(LOGS, fname)
    with open(path, "w") as f:
        f.write(md)
    with open(os.path.join(REPORTS, "latest.md"), "w") as f:
        f.write(md)
    print(f"report written: reports/logs/{fname}")
    print("mirrored:      reports/latest.md")
    print(f"totals: {totals}")
    print(f"digest: {val4}")


if __name__ == "__main__":
    main()
