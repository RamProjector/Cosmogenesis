#!/usr/bin/env python3
"""Compare COSMOGENESIS EH98 and CAMB tables with pinned CLASS.

Optional research adapter only. Requires the pinned CLASS v3.4.5 Python wrapper; no
COSMOGENESIS runtime dependency is introduced. Both input reference CSV/JSON
files are required so the k samples are exactly aligned. Results are diagnostics,
not an acceptance test or claim that any solver is observational truth.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import math
import platform
import subprocess
import sys
import tomllib
from pathlib import Path
from urllib.parse import unquote, urlparse

C_KM_S = 299_792.458
Z_GRID = (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    try:
        with path.open(newline="") as f:
            rows = list(csv.DictReader(f))
    except OSError as exc:
        raise SystemExit(f"cannot read {path}: {exc}") from exc
    if not rows:
        raise SystemExit(f"CSV has no data rows: {path}")
    if not rows[0] or any(not key for key in rows[0]):
        raise SystemExit(f"CSV has missing or empty headers: {path}")
    if any(any(value is None for value in row.values()) for row in rows):
        raise SystemExit(f"CSV has rows with missing fields: {path}")
    return rows


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--ic-diagnostics", type=Path, required=True)
    p.add_argument("--camb-pk-csv", type=Path, required=True)
    p.add_argument("--camb-background-csv", type=Path, required=True)
    p.add_argument("--cli", type=Path, default=Path("target/release/cosmogenesis"))
    p.add_argument("--class-source", type=Path, required=True, help="git checkout used to build CLASS; must be pinned v3.4.5 commit")
    p.add_argument("--pk-csv", type=Path, required=True)
    p.add_argument("--background-csv", type=Path, required=True)
    p.add_argument("--metadata", type=Path, required=True)
    p.add_argument("--accurate-check-stride", type=int, default=16, help="check every Nth CLASS k sample with direct accurate evaluation")
    p.add_argument("--pk-k-per-decade", type=float, help="override CLASS k_scalar_k_per_decade_for_pk")
    p.add_argument("--bao-k-per-decade", type=float, help="override CLASS k_scalar_k_per_decade_for_bao")
    args = p.parse_args()
    if args.accurate_check_stride < 1:
        p.error("--accurate-check-stride must be >= 1")
    for name in ("pk_k_per_decade", "bao_k_per_decade"):
        value = getattr(args, name)
        if value is not None and (not math.isfinite(value) or value <= 0):
            p.error(f"--{name.replace('_', '-')} must be finite and positive")
    output_paths = [args.pk_csv.resolve(), args.background_csv.resolve(), args.metadata.resolve()]
    if len(set(output_paths)) != len(output_paths):
        p.error("--pk-csv, --background-csv, and --metadata must be different paths")
    input_paths = {path.resolve() for path in (args.config, args.ic_diagnostics, args.camb_pk_csv, args.camb_background_csv)}
    if input_paths.intersection(output_paths):
        p.error("output paths must not overwrite input files")

    if not args.cli.exists():
        raise SystemExit(f"COSMOGENESIS CLI not found: {args.cli}")
    expected_commit = "9c8c7f6fa9db61d82859cd381b62ecfd360eb554"
    if not args.class_source.is_dir():
        raise SystemExit(f"CLASS source checkout not found: {args.class_source}")
    revision = subprocess.run(["git", "-C", str(args.class_source), "rev-parse", "HEAD"], capture_output=True, text=True)
    if revision.returncode or revision.stdout.strip() != expected_commit:
        raise SystemExit(f"CLASS source must be pinned at {expected_commit}; got {revision.stdout.strip() or revision.stderr.strip()}")
    class_source_file = args.class_source / "python/classy/classy.py"
    precision_source_file = args.class_source / "include/precisions.h"
    if not class_source_file.is_file() or not precision_source_file.is_file():
        raise SystemExit("pinned CLASS checkout is missing expected wrapper/precision source files")
    source_root = args.class_source.resolve()
    if any(path.is_relative_to(source_root) for path in output_paths):
        raise SystemExit("output paths must not be inside the pinned CLASS source checkout")
    try:
        import classy
        from classy import Class
    except ImportError as exc:
        raise SystemExit("CLASS is optional; install/build the pinned upstream CLASS release first") from exc
    if classy.__version__ != "v3.4.5":
        raise SystemExit(f"this reference script requires CLASS v3.4.5; found {classy.__version__}")
    try:
        distribution = importlib.metadata.distribution("classy")
        direct_url_text = distribution.read_text("direct_url.json")
        direct_url = json.loads(direct_url_text) if direct_url_text else {}
        installed_source = Path(unquote(urlparse(direct_url.get("url", "")).path)).resolve()
    except (importlib.metadata.PackageNotFoundError, json.JSONDecodeError, OSError, ValueError) as exc:
        raise SystemExit(f"cannot verify installed CLASS source provenance: {exc}") from exc
    if installed_source != source_root:
        raise SystemExit(f"installed CLASS source {installed_source} does not match pinned checkout {source_root}")
    try:
        config = tomllib.loads(args.config.read_text())
        diag = json.loads(args.ic_diagnostics.read_text())
    except (OSError, tomllib.TOMLDecodeError, json.JSONDecodeError) as exc:
        raise SystemExit(f"failed to read config/IC diagnostics: {exc}") from exc
    if not isinstance(config, dict) or not isinstance(config.get("cosmology"), dict) or not isinstance(config.get("initial_conditions"), dict):
        raise SystemExit("config must contain [cosmology] and [initial_conditions] tables")
    if not isinstance(diag, dict) or diag.get("format_version") != "cosmogenesis.ic_field_diagnostics.v1":
        raise SystemExit("unsupported or malformed IC diagnostics format")
    if diag.get("config_path") != str(args.config):
        raise SystemExit("IC diagnostics/config mismatch: config_path echo differs")

    cos = config["cosmology"]
    ic = config["initial_conditions"]
    try:
        h0 = float(cos["h0_km_s_mpc"])
        h = h0 / 100.0
        omega_b = float(cos["omega_b"])
        omega_c = float(cos["omega_c"])
        omega_m = float(cos["omega_m"])
        omega_k = float(cos.get("omega_k", 0.0))
        tcmb = float(cos["t_cmb_0_k"])
        neff = float(cos["n_eff"])
        ns = float(ic["n_s"])
        sigma8_target = float(ic["sigma_8"])
        n_side = int(ic["n_side"])
    except (KeyError, TypeError, ValueError, OverflowError) as exc:
        raise SystemExit(f"missing/invalid config parameter: {exc}") from exc
    scalar_params = (h0, h, omega_b, omega_c, omega_m, omega_k, tcmb, neff, ns, sigma8_target)
    if not all(math.isfinite(x) for x in scalar_params) or h0 <= 0 or omega_b < 0 or omega_c < 0 or tcmb <= 0 or neff < 0 or ns <= 0 or sigma8_target <= 0:
        raise SystemExit("config contains non-finite or physically invalid parameters")
    if diag.get("n_side") != n_side or diag.get("transfer_model") != ("eh98_no_wiggle" if ic.get("no_wiggle", False) else "eh98_bao"):
        raise SystemExit("IC diagnostics mismatch: n_side or transfer model differs")
    expected_cosmology = {"h0_km_s_mpc": h0, "omega_m": omega_m, "omega_b": omega_b,
                          "omega_c": omega_c, "omega_k": omega_k, "t_cmb_0_k": tcmb, "n_eff": neff}
    echoed = diag.get("cosmology")
    try:
        mismatch = not isinstance(echoed, dict) or any(
            key not in echoed or not math.isfinite(float(echoed[key]))
            or abs(float(echoed[key]) - expected) > 1e-12 * max(1.0, abs(expected))
            for key, expected in expected_cosmology.items()
        )
    except (TypeError, ValueError, OverflowError):
        mismatch = True
    if mismatch:
        raise SystemExit("IC diagnostics/config mismatch: echoed cosmology differs or is invalid")
    try:
        if abs(float(diag["sigma_8_z0"]) - sigma8_target) > 1e-12 or abs(float(diag["n_s"]) - ns) > 1e-12:
            raise SystemExit("IC diagnostics mismatch: sigma8 or n_s differs")
        spectrum = diag["target_spectrum"]
        k = [float(row[0]) for row in spectrum]
        pk_eh = [float(row[2]) for row in spectrum]
    except (KeyError, TypeError, ValueError, OverflowError, IndexError) as exc:
        raise SystemExit(f"malformed IC target spectrum/metadata: {exc}") from exc
    if not k or any(not (math.isfinite(x) and x > 0) for x in k) or any(k[i] >= k[i + 1] for i in range(len(k) - 1)):
        raise SystemExit("target k grid must be nonempty, finite, positive, and strictly increasing")
    if any(not (math.isfinite(x) and x > 0) for x in pk_eh):
        raise SystemExit("EH98 target P(k) must be finite and positive")

    camb_pk_rows = read_csv(args.camb_pk_csv)
    try:
        k_camb = [float(r["k_Mpc_inv"]) for r in camb_pk_rows]
        pk_camb = [float(r["pk_CAMB_Mpc3"]) for r in camb_pk_rows]
    except (KeyError, TypeError, ValueError, OverflowError) as exc:
        raise SystemExit(f"malformed CAMB P(k) CSV: {exc}") from exc
    if len(k_camb) != len(k) or any(abs(a - b) > 1e-11 * max(abs(a), 1e-300) for a, b in zip(k, k_camb)):
        raise SystemExit("CAMB and IC diagnostics k grids are not aligned")
    if any(not (math.isfinite(x) and x > 0) for x in pk_camb):
        raise SystemExit("CAMB P(k) values must be finite and positive")

    bg_rows = read_csv(args.camb_background_csv)
    try:
        z_bg = [float(r["redshift"]) for r in bg_rows]
        camb_h = [float(r["H_CAMB_km_s_Mpc"]) for r in bg_rows]
        camb_chi = [float(r["chi_CAMB_radial_Mpc"]) for r in bg_rows]
        camb_d = [float(r["D_CAMB_from_P_at_k_0p01_over_D0"]) for r in bg_rows]
    except (KeyError, TypeError, ValueError, OverflowError) as exc:
        raise SystemExit(f"malformed CAMB background CSV (requires radial distance columns): {exc}") from exc
    if (tuple(z_bg) != Z_GRID
            or any(not (math.isfinite(x) and x > 0) for x in camb_h)
            or any(not (math.isfinite(x) and x >= 0) for x in camb_chi)
            or any(not (math.isfinite(x) and x > 0) for x in camb_d)):
        raise SystemExit("CAMB background rows have invalid redshifts, H, radial distances, or growth")

    # CLASS v3.4.5 uses capitalized Neff (not deprecated N_eff) and the
    # explicit linear pk_output. Total matter is appropriate here because the
    # matched setup has no massive neutrinos.
    base = {
        "output": "mPk",
        "h": h,
        "Omega_b": omega_b,
        "Omega_cdm": omega_c,
        "Omega_k": omega_k,
        "T_cmb": tcmb,
        "Neff": neff,
        "N_ncdm": 0,
        "n_s": ns,
        "A_s": 2.1e-9,
        "P_k_max_1/Mpc": max(k) * 1.1,
        "z_max_pk": max(Z_GRID) + 1.0,
    }
    if args.pk_k_per_decade is not None:
        base["k_scalar_k_per_decade_for_pk"] = args.pk_k_per_decade
    if args.bao_k_per_decade is not None:
        base["k_scalar_k_per_decade_for_bao"] = args.bao_k_per_decade

    def compute(params: dict[str, object]) -> tuple[object, float]:
        cosmo = Class()
        try:
            cosmo.set(params)
            cosmo.compute()
            measured = float(cosmo.sigma8)
            if not math.isfinite(measured) or measured <= 0:
                raise SystemExit("CLASS returned invalid sigma8")
            return cosmo, measured
        except Exception:
            cosmo.struct_cleanup()
            cosmo.empty()
            raise

    try:
        trial, sigma8_trial = compute(base)
        trial.struct_cleanup()
        trial.empty()
        matched = dict(base)
        matched["A_s"] = float(base["A_s"]) * (sigma8_target / sigma8_trial) ** 2
        cosmo, sigma8_class = compute(matched)
    except Exception as exc:
        raise SystemExit(f"CLASS calculation failed: {exc}") from exc
    if abs(sigma8_class - sigma8_target) > 1e-6:
        cosmo.struct_cleanup()
        cosmo.empty()
        raise SystemExit(f"CLASS sigma8 match failed: got {sigma8_class:.10g}, target {sigma8_target:.10g}")
    effective = {"H0_km_s_Mpc": float(cosmo.get_current_derived_parameters(["H0"])["H0"]), "h": float(cosmo.h),
                 "Omega_m": float(cosmo.Omega_m), "Omega_b": float(cosmo.Omega_b),
                 "Omega_cdm": float(cosmo.Omega_cdm), "Omega_k": float(cosmo.Omega_k),
                 "T_cmb_K": float(cosmo.T_cmb), "Neff": float(cosmo.Neff)}
    expected_effective = {"H0_km_s_Mpc": h0, "h": h, "Omega_m": omega_m, "Omega_b": omega_b, "Omega_cdm": omega_c,
                          "Omega_k": omega_k, "T_cmb_K": tcmb, "Neff": neff}
    if any(not math.isfinite(effective[key]) or abs(effective[key] - value) > 1e-9 * max(1.0, abs(value))
           for key, value in expected_effective.items()):
        cosmo.struct_cleanup()
        cosmo.empty()
        raise SystemExit(f"CLASS effective parameter echo mismatch: {effective}")

    try:
        pk_class = [float(x) for x in cosmo.get_pk_all(k, 0.0, pk_output="linear", interpolation="accurate")]
        pk_class_fast = [float(x) for x in cosmo.get_pk_all(k, 0.0, pk_output="linear", interpolation="fast")]
        accurate_indices = sorted(set(range(0, len(k), args.accurate_check_stride)) | {len(k) - 1})
        pk_class_accurate = {i: pk_class[i] for i in accurate_indices}
        # The pinned source implements Hubble=H/c in Mpc^-1. Its
        # comoving_distance uses conformal line-of-sight distance; the online
        # wrapper page is less precise about radial vs transverse naming.
        h_class = [float(cosmo.Hubble(z)) * C_KM_S for z in Z_GRID]
        chi_class = [float(cosmo.comoving_distance(z)) for z in Z_GRID]
        pk_class_by_z = {
            z: float(cosmo.get_pk_all(0.01, z, pk_output="linear", interpolation="accurate"))
            for z in Z_GRID
        }
    except Exception as exc:
        raise SystemExit(f"CLASS observable extraction failed: {exc}") from exc
    finally:
        cosmo.struct_cleanup()
        cosmo.empty()

    if len(pk_class) != len(k) or any(not (math.isfinite(x) and x > 0) for x in pk_class):
        raise SystemExit("CLASS returned invalid linear P(k)")
    if len(pk_class_fast) != len(k) or any(not (math.isfinite(x) and x > 0) for x in pk_class_fast):
        raise SystemExit("CLASS returned invalid fast-interpolated P(k)")
    if (any(not (math.isfinite(x) and x > 0) for x in h_class)
            or any(not (math.isfinite(x) and x >= 0) for x in chi_class)
            or any(not (math.isfinite(x) and x > 0) for x in pk_class_by_z.values())):
        raise SystemExit("CLASS returned invalid background or growth values")

    def rel(a: float, b: float) -> float:
        return a / b - 1.0

    pk_out = args.pk_csv
    pk_fields = ["k_Mpc_inv", "pk_EH98_Mpc3", "pk_CAMB_Mpc3", "pk_CLASS_Mpc3", "pk_CLASS_fast_subset_Mpc3", "relative_CLASS_fast_over_accurate_minus_1", "relative_CLASS_over_CAMB_minus_1", "relative_EH98_over_CLASS_minus_1"]
    pk_records = []
    for i, (ki, peh, pcamb, pcl) in enumerate(zip(k, pk_eh, pk_camb, pk_class)):
        fast = pk_class_fast[i] if i in pk_class_accurate else None
        pk_records.append({"k_Mpc_inv": ki, "pk_EH98_Mpc3": peh, "pk_CAMB_Mpc3": pcamb, "pk_CLASS_Mpc3": pcl,
                           "pk_CLASS_fast_subset_Mpc3": fast,
                           "relative_CLASS_fast_over_accurate_minus_1": rel(fast, pcl) if fast is not None else None,
                           "relative_CLASS_over_CAMB_minus_1": rel(pcl, pcamb), "relative_EH98_over_CLASS_minus_1": rel(peh, pcl)})

    # Match project H, growth and radial-distance values from its CLI output.
    import re
    project_rows = []
    for z in Z_GRID:
        result = subprocess.run([str(args.cli), "cosmology", str(args.config), "--z", str(z)], capture_output=True, text=True)
        if result.returncode:
            raise SystemExit(f"COSMOGENESIS CLI failed at z={z}: {result.stderr.strip()}")
        def parse(pattern: str, label: str) -> float:
            match = re.search(pattern, result.stdout)
            if not match:
                raise SystemExit(f"cannot parse project {label} at z={z}")
            value = float(match.group(1))
            if not math.isfinite(value):
                raise SystemExit(f"project {label} is non-finite at z={z}")
            return value
        hp = parse(r"H\(a\)\s*:\s*([0-9.eE+-]+) km s\^-1 Mpc\^-1", "H")
        dp = parse(r"linear_growth D/D0\s*:\s*([0-9.eE+-]+)", "growth")
        chip = parse(r"comoving_dist chi\(z\):\s*([0-9.eE+-]+) Mpc", "chi")
        dc = math.sqrt(pk_class_by_z[z] / pk_class_by_z[0.0])
        project_rows.append((z, hp, dp, chip, dc))

    pk_out.parent.mkdir(parents=True, exist_ok=True)
    with pk_out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=pk_fields)
        writer.writeheader()
        writer.writerows(pk_records)

    bg_out = args.background_csv
    bg_out.parent.mkdir(parents=True, exist_ok=True)
    bg_fields = ["redshift", "H_project_km_s_Mpc", "H_CAMB_km_s_Mpc", "H_CLASS_km_s_Mpc", "chi_project_Mpc", "chi_CAMB_radial_Mpc", "chi_CLASS_radial_Mpc", "D_project_over_D0", "D_CAMB_k0p01_over_D0", "D_CLASS_k0p01_over_D0", "H_CLASS_over_CAMB_minus_1", "chi_CLASS_over_CAMB_minus_1", "D_CLASS_over_CAMB_minus_1"]
    with bg_out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=bg_fields)
        w.writeheader()
        for i, (z, hp, dp, chip, dc) in enumerate(project_rows):
            d_camb = camb_d[i]
            row = {"redshift": z, "H_project_km_s_Mpc": hp, "H_CAMB_km_s_Mpc": camb_h[i], "H_CLASS_km_s_Mpc": h_class[i],
                   "chi_project_Mpc": chip, "chi_CAMB_radial_Mpc": camb_chi[i], "chi_CLASS_radial_Mpc": chi_class[i],
                   "D_project_over_D0": dp, "D_CAMB_k0p01_over_D0": d_camb, "D_CLASS_k0p01_over_D0": dc,
                   "H_CLASS_over_CAMB_minus_1": rel(h_class[i], camb_h[i]),
                   "chi_CLASS_over_CAMB_minus_1": rel(chi_class[i], camb_chi[i]) if camb_chi[i] > 0 else None,
                   "D_CLASS_over_CAMB_minus_1": rel(dc, d_camb)}
            w.writerow(row)

    class_camb_pk = [rel(a, b) for a, b in zip(pk_class, pk_camb)]
    class_eh_pk = [rel(a, b) for a, b in zip(pk_eh, pk_class)]
    class_camb_h = [rel(a, b) for a, b in zip(h_class, camb_h)]
    class_camb_chi = [rel(a, b) for a, b in zip(chi_class[1:], camb_chi[1:])]
    class_camb_d = [rel(project_rows[i][4], camb_d[i]) for i in range(len(Z_GRID))]
    interpolation_deltas = [rel(pk_class_fast[i], pk_class[i]) for i in pk_class_accurate]
    metadata = {
        "format": "cosmogenesis.class_eh98_camb_reference.v1",
        "classification": "reference comparison only; no scientific acceptance threshold",
        "class": {"version": str(classy.__version__), "git_commit": expected_commit, "source_checkout": str(args.class_source), "installed_source": str(installed_source), "wrapper_source_sha256": sha256(class_source_file), "precision_header_sha256": sha256(precision_source_file), "effective_parameters": effective, "A_s_trial": base["A_s"], "sigma8_trial": sigma8_trial, "A_s_sigma8_matched": matched["A_s"], "sigma8_final": sigma8_class, "parameters": base},
        "inputs": {"config": str(args.config), "config_sha256": sha256(args.config), "ic_diagnostics": str(args.ic_diagnostics), "ic_diagnostics_sha256": sha256(args.ic_diagnostics), "camb_pk_csv": str(args.camb_pk_csv), "camb_pk_sha256": sha256(args.camb_pk_csv), "camb_background_csv": str(args.camb_background_csv), "camb_background_sha256": sha256(args.camb_background_csv)},
        "units": {"k": "Mpc^-1", "P(k)": "Mpc^3", "H_CLASS_raw": "c/H in Mpc; multiplied by c to km/s/Mpc", "distance": "Mpc"},
        "comparison": {"k_samples": len(k), "z_grid": list(Z_GRID), "max_abs_CLASS_over_CAMB_Pk_relative": max(map(abs, class_camb_pk)), "max_abs_EH98_over_CLASS_Pk_relative": max(map(abs, class_eh_pk)), "max_abs_CLASS_fast_vs_accurate_interpolation_relative": max(map(abs, interpolation_deltas)), "accurate_interpolation_check_samples": len(interpolation_deltas),  "max_abs_CLASS_over_CAMB_H_relative": max(map(abs, class_camb_h)), "max_abs_CLASS_over_CAMB_chi_relative_z_gt_0": max(map(abs, class_camb_chi)), "max_abs_CLASS_over_CAMB_growth_k001_relative": max(map(abs, class_camb_d)), "acceptance_threshold": None, "caveat": "Finite-grid numerical comparison under matched baseline assumptions; not a continuous-k bound, likelihood, or proof of observational truth."},
        "outputs": {"pk_csv": str(pk_out), "background_csv": str(bg_out)},
        "environment": {"python": sys.version.split()[0], "platform": platform.platform()},
    }
    args.metadata.parent.mkdir(parents=True, exist_ok=True)
    args.metadata.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")
    print(f"CLASS {classy.__version__}; sigma8={sigma8_class:.9f}; k samples={len(k)}")
    print(f"max |CLASS/CAMB P(k)-1|={max(map(abs, class_camb_pk))*100:.5g}%")
    print(f"max |EH98/CLASS P(k)-1|={max(map(abs, class_eh_pk))*100:.5g}%")
    print(f"max |CLASS/CAMB H-1|={max(map(abs, class_camb_h))*100:.5g}%")
    print(f"max |CLASS/CAMB chi-1|={max(map(abs, class_camb_chi))*100:.5g}%")
    print(f"outputs: {pk_out}, {bg_out}, {args.metadata}")


if __name__ == "__main__":
    main()
