#!/usr/bin/env python3
"""Exact 1-D ideal-gas Sod shock-tube Riemann solution (verification reference).

This generates analytic reference data only. It is not a hydrodynamics solver,
not coupled to COSMOGENESIS, and does not validate any numerical implementation.
Standard Sod states: rho_L=1, u_L=0, p_L=1; rho_R=0.125, u_R=0,
p_R=0.1; gamma=1.4. Units are arbitrary but internally consistent.
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Primitive:
    rho: float
    velocity: float
    pressure: float


@dataclass(frozen=True)
class SodSolution:
    p_star: float
    u_star: float
    rho_star_left: float
    rho_star_right: float
    gamma: float
    left: Primitive
    right: Primitive


def _wave_function(p: float, state: Primitive, gamma: float) -> float:
    """Return the pressure-wave function f(p) for one side of the Riemann solve."""
    c = math.sqrt(gamma * state.pressure / state.rho)
    if p > state.pressure:  # shock branch
        a = 2.0 / ((gamma + 1.0) * state.rho)
        b = (gamma - 1.0) / (gamma + 1.0) * state.pressure
        root = math.sqrt(a / (p + b))
        f = (p - state.pressure) * root
        return f
    # rarefaction branch
    exponent = (gamma - 1.0) / (2.0 * gamma)
    ratio = p / state.pressure
    f = 2.0 * c / (gamma - 1.0) * (ratio**exponent - 1.0)
    return f


def solve(left: Primitive, right: Primitive, gamma: float = 1.4) -> SodSolution:
    """Solve the exact Euler Riemann problem with bracketed bisection."""
    for label, state in (("left", left), ("right", right)):
        if not all(math.isfinite(v) for v in (state.rho, state.velocity, state.pressure)):
            raise ValueError(f"{label} state must be finite")
        if state.rho <= 0.0 or state.pressure <= 0.0:
            raise ValueError(f"{label} density and pressure must be positive")
    if not math.isfinite(gamma) or gamma <= 1.0:
        raise ValueError("gamma must be finite and > 1")
    c_left = math.sqrt(gamma * left.pressure / left.rho)
    c_right = math.sqrt(gamma * right.pressure / right.rho)
    if not (math.isfinite(c_left) and math.isfinite(c_right)):
        raise ValueError("input state produces a non-finite sound speed")
    vacuum_threshold = 2.0 * (c_left + c_right) / (gamma - 1.0)
    if right.velocity - left.velocity >= vacuum_threshold:
        raise ValueError("Riemann data generate a vacuum; a positive-pressure star state does not exist")

    def residual(p: float) -> float:
        fl = _wave_function(p, left, gamma)
        fr = _wave_function(p, right, gamma)
        return fl + fr + right.velocity - left.velocity

    lo = max(float.fromhex("0x1.0p-1022"), min(left.pressure, right.pressure) * 1e-14)
    hi = max(left.pressure, right.pressure, 1.0)
    while residual(hi) <= 0.0:
        hi *= 2.0
        if not math.isfinite(hi):
            raise ArithmeticError("failed to bracket star pressure")
    for _ in range(256):
        mid = 0.5 * (lo + hi)
        if residual(mid) > 0.0:
            hi = mid
        else:
            lo = mid
        if hi - lo <= 2e-14 * max(1.0, hi):
            break
    p_star = 0.5 * (lo + hi)
    f_l = _wave_function(p_star, left, gamma)
    f_r = _wave_function(p_star, right, gamma)
    u_star = 0.5 * (left.velocity + right.velocity + f_r - f_l)

    def star_density(state: Primitive) -> float:
        if p_star > state.pressure:
            ratio = p_star / state.pressure
            return state.rho * (ratio + (gamma - 1.0) / (gamma + 1.0)) / (
                (gamma - 1.0) / (gamma + 1.0) * ratio + 1.0
            )
        return state.rho * (p_star / state.pressure) ** (1.0 / gamma)

    return SodSolution(p_star, u_star, star_density(left), star_density(right), gamma, left, right)


def sample(solution: SodSolution, similarity_x: float) -> Primitive:
    """Sample the self-similar solution at xi=(x-x_discontinuity)/t."""
    g = solution.gamma
    left, right = solution.left, solution.right
    c_l = math.sqrt(g * left.pressure / left.rho)
    c_r = math.sqrt(g * right.pressure / right.rho)
    p_star, u_star = solution.p_star, solution.u_star

    if p_star > left.pressure:  # left shock
        shock = left.velocity - c_l * math.sqrt(
            (g + 1.0) / (2.0 * g) * p_star / left.pressure + (g - 1.0) / (2.0 * g)
        )
        if similarity_x <= shock:
            return left
        if similarity_x <= u_star:
            return Primitive(solution.rho_star_left, u_star, p_star)
    else:
        # left rarefaction
        head_l = left.velocity - c_l
        c_star_l = c_l * (p_star / left.pressure) ** ((g - 1.0) / (2.0 * g))
        tail_l = u_star - c_star_l
        if similarity_x <= head_l:
            return left
        if similarity_x < tail_l:
            velocity = 2.0 / (g + 1.0) * (c_l + 0.5 * (g - 1.0) * left.velocity + similarity_x)
            c = 2.0 / (g + 1.0) * (c_l + 0.5 * (g - 1.0) * (left.velocity - similarity_x))
            return Primitive(left.rho * (c / c_l) ** (2.0 / (g - 1.0)), velocity,
                             left.pressure * (c / c_l) ** (2.0 * g / (g - 1.0)))
        if similarity_x <= u_star:
            return Primitive(solution.rho_star_left, u_star, p_star)

    if p_star > right.pressure:  # right shock
        shock = right.velocity + c_r * math.sqrt(
            (g + 1.0) / (2.0 * g) * p_star / right.pressure + (g - 1.0) / (2.0 * g)
        )
        if similarity_x >= shock:
            return right
        return Primitive(solution.rho_star_right, u_star, p_star)

    # right rarefaction
    head_r = right.velocity + c_r
    c_star_r = c_r * (p_star / right.pressure) ** ((g - 1.0) / (2.0 * g))
    tail_r = u_star + c_star_r
    if similarity_x >= head_r:
        return right
    if similarity_x > tail_r:
        velocity = 2.0 / (g + 1.0) * (-c_r + 0.5 * (g - 1.0) * right.velocity + similarity_x)
        c = 2.0 / (g + 1.0) * (c_r + 0.5 * (g - 1.0) * (similarity_x - right.velocity))
        return Primitive(right.rho * (c / c_r) ** (2.0 / (g - 1.0)), velocity,
                         right.pressure * (c / c_r) ** (2.0 * g / (g - 1.0)))
    return Primitive(solution.rho_star_right, u_star, p_star)


def conserved(q: Primitive, gamma: float) -> tuple[float, float, float]:
    return q.rho, q.rho * q.velocity, q.pressure / (gamma - 1.0) + 0.5 * q.rho * q.velocity**2


def cell_average(solution: SodSolution, x_left: float, x_right: float, x0: float, time: float) -> tuple[float, float, float]:
    """Integrate conserved state over a cell, splitting exactly at wave fronts.

    Eight-point Gauss-Legendre quadrature is applied only over smooth pieces;
    all shock/contact/fan-edge locations are used as interval boundaries.
    """
    if not (math.isfinite(x_left) and math.isfinite(x_right) and x_left < x_right):
        raise ValueError("cell edges must be finite and ordered")
    if not (math.isfinite(x0) and math.isfinite(time) and time > 0.0):
        raise ValueError("discontinuity position must be finite and time positive")
    g = solution.gamma
    l, r = solution.left, solution.right
    cl = math.sqrt(g * l.pressure / l.rho)
    cr = math.sqrt(g * r.pressure / r.rho)
    pstar, ustar = solution.p_star, solution.u_star
    fronts = [x0 + ustar * time]
    if pstar > l.pressure:
        speed = l.velocity - cl * math.sqrt((g + 1.0) / (2.0 * g) * pstar / l.pressure + (g - 1.0) / (2.0 * g))
        fronts.append(x0 + speed * time)
    else:
        cstar = cl * (pstar / l.pressure) ** ((g - 1.0) / (2.0 * g))
        fronts.extend((x0 + (l.velocity - cl) * time, x0 + (ustar - cstar) * time))
    if pstar > r.pressure:
        speed = r.velocity + cr * math.sqrt((g + 1.0) / (2.0 * g) * pstar / r.pressure + (g - 1.0) / (2.0 * g))
        fronts.append(x0 + speed * time)
    else:
        cstar = cr * (pstar / r.pressure) ** ((g - 1.0) / (2.0 * g))
        fronts.extend((x0 + (r.velocity + cr) * time, x0 + (ustar + cstar) * time))
    edges = [x_left] + sorted(x for x in fronts if x_left < x < x_right) + [x_right]
    # 8-point Gauss-Legendre nodes and weights on [-1, 1].
    nodes = (-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
             0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363)
    weights = (0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
               0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763)
    integral = [0.0, 0.0, 0.0]
    for a, b in zip(edges, edges[1:]):
        mid, half = 0.5 * (a + b), 0.5 * (b - a)
        for node, weight in zip(nodes, weights):
            q = sample(solution, (mid + half * node - x0) / time)
            u = conserved(q, g)
            for j in range(3):
                integral[j] += half * weight * u[j]
    width = x_right - x_left
    return tuple(v / width for v in integral)


def self_test() -> None:
    s = solve(Primitive(1.0, 0.0, 1.0), Primitive(0.125, 0.0, 0.1), 1.4)
    assert abs(s.p_star - 0.30313017805064685) < 2e-12, s.p_star
    assert abs(s.u_star - 0.9274526200489499) < 2e-12, s.u_star
    assert abs(s.rho_star_left - 0.4263194281784952) < 2e-12, s.rho_star_left
    assert abs(s.rho_star_right - 0.2655737117053071) < 2e-12, s.rho_star_right
    assert abs(sample(s, -10.0).rho - 1.0) < 1e-14
    assert abs(sample(s, 10.0).rho - 0.125) < 1e-14
    assert abs(sample(s, 0.0).pressure - s.p_star) < 1e-14
    # A two-rarefaction case exercises the opposite wave pattern.
    rr = solve(Primitive(1.0, -2.0, 0.4), Primitive(1.0, 2.0, 0.4), 1.4)
    assert rr.p_star < 0.4
    # Reverse Sod pressure ordering exercises a left shock/right rarefaction.
    reverse = solve(Primitive(0.125, 0.0, 0.1), Primitive(1.0, 0.0, 1.0), 1.4)
    assert reverse.p_star > 0.1
    assert abs(sample(reverse, -10.0).rho - 0.125) < 1e-14
    assert abs(sample(reverse, 10.0).rho - 1.0) < 1e-14
    for bad_gamma in (1.0, math.nan, math.inf):
        try:
            solve(s.left, s.right, bad_gamma)
        except ValueError:
            pass
        else:
            raise AssertionError(f"accepted invalid gamma={bad_gamma}")
    try:
        solve(Primitive(1.0, -5.0, 0.4), Primitive(1.0, 5.0, 0.4), 1.4)
    except ValueError as exc:
        assert "vacuum" in str(exc)
    else:
        raise AssertionError("failed to reject a vacuum-generating Riemann problem")
    total = [0.0, 0.0, 0.0]
    cells = 128
    for i in range(cells):
        xl, xr = i / cells, (i + 1) / cells
        avg = cell_average(s, xl, xr, 0.5, 0.2)
        for j in range(3):
            total[j] += avg[j] * (xr - xl)
    # Open boundaries exert net pressure impulse (p_L - p_R) * t = 0.18.
    for got, expected in zip(total, (0.5625, (1.0 - 0.1) * 0.2, 1.375)):
        assert abs(got - expected) < 2e-12, (got, expected)
    for solution in (s, rr, reverse):
        for xi in [i / 10.0 for i in range(-100, 101)]:
            q = sample(solution, xi)
            assert q.rho > 0.0 and q.pressure > 0.0
            assert all(math.isfinite(v) for v in (q.rho, q.velocity, q.pressure))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="CSV path for the analytic reference")
    parser.add_argument("--samples", type=int, default=1001)
    parser.add_argument("--time", type=float, default=0.2, help="positive time after initial discontinuity")
    parser.add_argument("--x-min", type=float, default=0.0)
    parser.add_argument("--x-max", type=float, default=1.0)
    parser.add_argument("--x-discontinuity", type=float, default=0.5)
    parser.add_argument("--gamma", type=float, default=1.4)
    parser.add_argument("--left", type=float, nargs=3, metavar=("RHO", "U", "P"), default=(1.0, 0.0, 1.0))
    parser.add_argument("--right", type=float, nargs=3, metavar=("RHO", "U", "P"), default=(0.125, 0.0, 0.1))
    parser.add_argument("--cell-averages", action="store_true", help="emit Gauss-quadrature cell averages of the exact profile instead of point samples")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        print("Sod reference checks passed")
        return
    if args.output is None:
        parser.error("--output is required unless --self-test is used")
    scalars = (args.time, args.x_min, args.x_max, args.x_discontinuity)
    if not all(math.isfinite(v) for v in scalars):
        parser.error("time and spatial coordinates must be finite")
    if args.samples < 2 or not args.time > 0.0 or not args.x_min < args.x_max:
        parser.error("require samples >= 2, time > 0, and x-min < x-max")
    left = Primitive(*args.left)
    right = Primitive(*args.right)
    sol = solve(left, right, args.gamma)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as f:
        writer = csv.writer(f)
        if args.cell_averages:
            writer.writerow(["x_left", "x_right", "x_center", "rho_avg", "momentum_density_avg", "total_energy_density_avg", "p_star", "u_star", "gamma", "time"])
            dx = (args.x_max - args.x_min) / args.samples
            for i in range(args.samples):
                xl = args.x_min + i * dx
                xr = xl + dx
                avg = cell_average(sol, xl, xr, args.x_discontinuity, args.time)
                writer.writerow([f"{xl:.16e}", f"{xr:.16e}", f"{0.5*(xl+xr):.16e}",
                                 f"{avg[0]:.16e}", f"{avg[1]:.16e}", f"{avg[2]:.16e}",
                                 f"{sol.p_star:.16e}", f"{sol.u_star:.16e}", f"{sol.gamma:.16e}", f"{args.time:.16e}"])
        else:
            writer.writerow(["x", "similarity_x", "density", "velocity", "pressure", "p_star", "u_star", "gamma", "time"])
            for i in range(args.samples):
                x = args.x_min + (args.x_max - args.x_min) * i / (args.samples - 1)
                q = sample(sol, (x - args.x_discontinuity) / args.time)
                writer.writerow([f"{x:.16e}", f"{(x-args.x_discontinuity)/args.time:.16e}",
                                 f"{q.rho:.16e}", f"{q.velocity:.16e}", f"{q.pressure:.16e}",
                                 f"{sol.p_star:.16e}", f"{sol.u_star:.16e}", f"{sol.gamma:.16e}", f"{args.time:.16e}"])
    representation = "cell-averaged conserved" if args.cell_averages else "pointwise primitive"
    print(f"wrote {args.samples} {representation} reference samples to {args.output}")
    print(f"p_star={sol.p_star:.12g}; u_star={sol.u_star:.12g}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, ArithmeticError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        raise SystemExit(2)
