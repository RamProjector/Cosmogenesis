#!/usr/bin/env python3
"""Independent SciPy quadrature check for a Sod cell-average CSV fixture.

Optional verification helper; SciPy is not a COSMOGENESIS/runtime dependency.
It imports the exact pointwise Riemann profile but uses scipy.integrate.quad,
independent of the generator's fixed 8-point Gauss-Legendre rule.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hydro_sod_exact import Primitive, SodSolution, conserved, sample, solve  # noqa: E402


def wave_fronts(solution: SodSolution, x0: float, time: float) -> list[float]:
    g, l, r = solution.gamma, solution.left, solution.right
    p, u = solution.p_star, solution.u_star
    cl, cr = math.sqrt(g * l.pressure / l.rho), math.sqrt(g * r.pressure / r.rho)
    fronts = [x0 + u * time]
    if p > l.pressure:
        speed = l.velocity - cl * math.sqrt((g + 1) / (2 * g) * p / l.pressure + (g - 1) / (2 * g))
        fronts.append(x0 + speed * time)
    else:
        cstar = cl * (p / l.pressure) ** ((g - 1) / (2 * g))
        fronts.extend((x0 + (l.velocity - cl) * time, x0 + (u - cstar) * time))
    if p > r.pressure:
        speed = r.velocity + cr * math.sqrt((g + 1) / (2 * g) * p / r.pressure + (g - 1) / (2 * g))
        fronts.append(x0 + speed * time)
    else:
        cstar = cr * (p / r.pressure) ** ((g - 1) / (2 * g))
        fronts.extend((x0 + (r.velocity + cr) * time, x0 + (u + cstar) * time))
    return fronts


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--time", type=float, default=0.2)
    parser.add_argument("--x-discontinuity", type=float, default=0.5)
    parser.add_argument("--gamma", type=float, default=1.4)
    parser.add_argument("--left", type=float, nargs=3, default=(1.0, 0.0, 1.0))
    parser.add_argument("--right", type=float, nargs=3, default=(0.125, 0.0, 0.1))
    parser.add_argument("--tolerance", type=float, default=5e-11)
    args = parser.parse_args()
    if not math.isfinite(args.time) or args.time <= 0.0 or not math.isfinite(args.tolerance) or args.tolerance <= 0.0:
        parser.error("time and tolerance must be finite and positive")
    try:
        from scipy.integrate import quad
    except ImportError as exc:
        raise SystemExit("optional verifier needs SciPy; install scripts/reference-requirements.txt") from exc
    solution = solve(Primitive(*args.left), Primitive(*args.right), args.gamma)
    fronts = wave_fronts(solution, args.x_discontinuity, args.time)
    maximum = 0.0
    count = 0
    previous_right = None
    with args.csv.open(newline="") as f:
        for row in csv.DictReader(f):
            try:
                xl, xr = float(row["x_left"]), float(row["x_right"])
                stored = [float(row[key]) for key in ("rho_avg", "momentum_density_avg", "total_energy_density_avg")]
                row_metadata = [float(row[key]) for key in ("p_star", "u_star", "gamma", "time")]
            except (KeyError, TypeError, ValueError) as exc:
                raise SystemExit(f"invalid/missing CSV field at data row {count + 1}: {exc}") from exc
            width = xr - xl
            if not (math.isfinite(xl) and math.isfinite(xr) and width > 0.0):
                raise SystemExit(f"invalid cell [{xl}, {xr}]")
            if previous_right is not None and abs(xl - previous_right) > 1e-12 * max(1.0, abs(xl)):
                raise SystemExit(f"non-contiguous cell grid before row {count + 1}")
            previous_right = xr
            expected_metadata = [solution.p_star, solution.u_star, solution.gamma, args.time]
            if any(not math.isfinite(v) or abs(v - q) > 1e-12 * max(1.0, abs(q)) for v, q in zip(row_metadata, expected_metadata)):
                raise SystemExit(f"CSV star-state/time metadata mismatch at row {count + 1}")
            if any(not math.isfinite(v) for v in stored):
                raise SystemExit(f"non-finite conserved cell value at row {count + 1}")
            points = [x for x in fronts if xl < x < xr]
            for j in range(3):
                def integrand(x: float) -> float:
                    return conserved(sample(solution, (x - args.x_discontinuity) / args.time), solution.gamma)[j]
                integral = quad(integrand, xl, xr, points=points, epsabs=1e-13, epsrel=1e-13, limit=100)[0]
                error = abs(integral / width - stored[j])
                maximum = max(maximum, error)
            count += 1
    if count == 0:
        raise SystemExit("CSV contains no cell rows")
    print(f"independent SciPy quadrature: {count} cells; max absolute state-average difference={maximum:.3e}")
    if maximum > args.tolerance:
        raise SystemExit(f"cell-average discrepancy exceeds tolerance {args.tolerance:.3e}")


if __name__ == "__main__":
    main()
