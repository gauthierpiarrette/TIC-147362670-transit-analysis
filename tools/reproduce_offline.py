"""Recompute saved TIC 147362670 results in an isolated copy, with network disabled.

This verifies reproducibility, not planetary status. The 400 controls and full Gaia
retrieval are not rerun. Use --leo after installing code/requirements-leo.txt.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
VALIDATION = Path("results/validation")
SKIP = {"created_utc", "seconds", "runtime_seconds", "script_sha256", "timing_script_sha256", "inputs_sha256"}


def compare_numbers(actual, expected, path="root", rtol=2e-6, atol=1e-7):
    """Check every saved numerical leaf and boolean; paths and timestamps may change."""
    import numpy as np
    count = 0
    if isinstance(expected, dict):
        for key, value in expected.items():
            if key not in SKIP and not key.endswith("sha256"):
                if key not in actual:
                    raise AssertionError(f"Missing {path}.{key}")
                count += compare_numbers(actual[key], value, f"{path}.{key}", rtol, atol)
    elif isinstance(expected, list):
        assert len(actual) == len(expected), path
        for i, value in enumerate(expected):
            count += compare_numbers(actual[i], value, f"{path}[{i}]", rtol, atol)
    elif isinstance(expected, bool):
        assert actual == expected, (path, actual, expected)
        count += 1
    elif isinstance(expected, (int, float)):
        np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol, equal_nan=True, err_msg=path)
        count += 1
    elif expected is None:
        assert actual is None, (path, actual)
    return count


def load(path):
    return json.loads(path.read_text())


def spoc(work, archive):
    import numpy as np
    from astropy.io import fits
    sys.path[:0] = [str(work / "scripts"), str(work / "src")]
    import tic147362670_consistency_tess_spoc as mod
    fp = load(work / "results/converged_bright_cloud/seed7/TIC147362670.json")["fit_prior"]
    P, t0, duration = fp["period"]["median"], fp["t0"]["median"], fp["t14_hours"]["median"] / 24
    curves = {"tess_spoc_pdcsap": [], "tess_spoc_sap": [], "qlp": []}
    for sector in (6, 7, 33):
        with fits.open(archive / f"spoc{sector}.fits") as hdus:
            assert hdus[0].header["TICID"] == 147362670
            data = hdus[1].data
            t, q = np.asarray(data["TIME"], float), np.asarray(data["QUALITY"])
            for key, column in (("tess_spoc_pdcsap", "PDCSAP_FLUX"), ("tess_spoc_sap", "SAP_FLUX")):
                flux = np.asarray(data[column], float)
                keep = (q == 0) & np.isfinite(t) & np.isfinite(flux)
                curves[key].append((t[keep], flux[keep] / np.median(flux[keep])))
        with np.load(archive / f"qlp{sector}.npz", allow_pickle=False) as data:
            t, flux, q = data["t"], data["f"], data["q"]
            keep = (q == 0) & np.isfinite(t) & np.isfinite(flux)
            curves["qlp"].append((t[keep], flux[keep] / np.median(flux[keep])))
    return {key: mod.measure(curve, P, t0, duration) for key, curve in curves.items()}


def leo(work):
    """Recompute all five reported flux-level cases from the stored inputs."""
    import contextlib
    import io
    import numpy as np
    import pandas as pd
    from leo_vetter.main import TCELightCurve
    from leo_vetter import thresholds
    base = work / VALIDATION
    original = load(base / "tic147362670_leo_vetter_2026-12-02.json")
    more = load(base / "tic147362670_leo_vetter_more_2026-12-02.json")
    audit = base / "tic147362670_bin_audit_2026-12-03"
    corrected = load(audit / "leo_recheck.json")
    a = pd.read_csv(audit / "runA.csv")
    b = pd.read_csv(audit / "runB_new.csv")
    b2 = pd.read_csv(audit / "runB2_new.csv")
    cases = {
        "A": (a, original["runs"]["A"]),
        "B": (pd.concat([a, b]), original["runs"]["B"]),
        "B2": (pd.concat([a, b2]), more["runs"]["B2"]),
        "C": (pd.read_csv(audit / "runC.csv"), more["runs"]["C"]),
        "corrected_mixed": (pd.read_csv(audit / "corrected_mixed.csv"), corrected["runs"]["corrected_mixed"]),
    }
    ephemeris = original["ephemeris"]
    out = {}
    for label, (data, saved) in cases.items():
        data = data.sort_values("t")
        curve = TCELightCurve(147362670, data.t.to_numpy(), data.f.to_numpy(), data.f.to_numpy(), data.e.to_numpy(),
                              ephemeris["period"], ephemeris["t0_btjd"], ephemeris["duration_hours"] / 24)
        with contextlib.redirect_stdout(io.StringIO()):
            curve.compute_flux_metrics(original["star"], verbose=False)
        # Numerical fitting can differ slightly across builds; all decision flags
        # must still agree. Compare the published core metrics at 0.02% tolerance.
        core = {key: float(curve.metrics[key]) for key in ("N_transit", "MES", "CHI")}
        expected = {key: saved["metrics"][key] for key in core}
        compare_numbers(core, expected, label, rtol=2e-4)
        for category in ("FA", "FP"):
            actual = bool(thresholds.check_thresholds(curve.metrics, category))
            assert actual == saved[f"failed_{category}"], (label, category)
            core[f"failed_{category}"] = actual
        # All individual tests from original outputs, not just aggregate flags.
        for test in saved.get("tests", []):
            flag, _ = getattr(thresholds, test["test"])(curve.metrics, thresholds._default_thresholds)
            assert bool(flag) == test["failed"], (label, test["test"])
        out[label] = core
        print(f"LEO {label}: {core}", flush=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "build/reproduced")
    parser.add_argument("--leo", action="store_true", help="Also rerun the five LEO flux-level cases")
    parser.add_argument("--worker", choices=["spoc", "leo"], help=argparse.SUPPRESS)
    parser.add_argument("--work", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        value = spoc(args.work, ROOT / "data/archive") if args.worker == "spoc" else leo(args.work)
        (args.output / f"{args.worker}.json").write_text(json.dumps(value, indent=2) + "\n")
        return
    out = args.output.resolve()
    if out.exists() and any(out.iterdir()):
        raise SystemExit("Output is not empty. Choose a new --output folder; existing results are never overwritten.")
    out.mkdir(parents=True, exist_ok=True)
    work = out / "work"
    shutil.copytree(ROOT / "code", work, ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".pytest_cache"))
    shutil.copytree(ROOT / "data/results", work / "results")
    shutil.copytree(ROOT / "report", work / "reports/tic147362670")
    guard = out / "network_guard"
    guard.mkdir()
    (guard / "sitecustomize.py").write_text(
        "import socket\n"
        "def blocked(*args, **kwargs):\n    raise RuntimeError('Network disabled for offline reproduction')\n"
        "socket.socket.connect = blocked\nsocket.socket.connect_ex = blocked\nsocket.create_connection = blocked\n"
        "from astropy.utils import iers\niers.conf.auto_download = False\niers.conf.auto_max_age = None\n"
    )
    env = os.environ.copy()
    env.update(PYTHONDONTWRITEBYTECODE="1", MPLCONFIGDIR=str(out / "matplotlib"), OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", NUMBA_CACHE_DIR=str(out / "numba"))
    env["PYTHONPATH"] = os.pathsep.join([str(guard), str(work / "src"), str(work / "scripts"), env.get("PYTHONPATH", "")])
    result = {"scope": "Offline numerical reproduction, not scientific validation", "checks": {}, "not_rerun": [
        "400 scrambled curves", "full Gaia epoch retrieval and fits", "pixel extraction from full cutouts",
        "original cloud posterior chains", "full survey", "statistical planet validation"]}
    result["versions"] = {key: importlib.metadata.version(key) for key in
                          ("numpy", "scipy", "astropy", "matplotlib", "pandas", "batman-package", "emcee", "pytest")}
    started = time.monotonic()

    def run(label, command):
        with (out / f"{label}.log").open("w") as log:
            proc = subprocess.run([sys.executable, *map(str, command)], cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError(f"{label} failed; see {out / (label + '.log')}")
        print(f"PASS {label}", flush=True)

    run("tests", ["-m", "pytest", "tests", "-q", "-p", "no:cacheprovider"])
    result["checks"]["tests"] = (out / "tests.log").read_text().strip().splitlines()[-1]
    for name in ("consistency_gaia_timing_saved", "consistency_timing_mode", "timing_plan"):
        run(name, [work / f"scripts/tic147362670_{name}.py"])
    names = ["tic147362670_consistency_gaia_timing_saved_epochs_2026-12-03.json",
             "tic147362670_consistency_timing_mode_2026-12-03.json",
             "tic147362670_timing_2026-12-03/future_transits.json"]
    for name in names:
        result["checks"][name] = {"numeric_values_matched": compare_numbers(
            load(work / VALIDATION / name), load(ROOT / "data" / VALIDATION / name))}
    run("spoc", [Path(__file__), "--worker", "spoc", "--work", work, "--output", out])
    saved = load(ROOT / "data" / VALIDATION / "tic147362670_consistency_tess_spoc_2026-12-03.json")
    reproduced = load(out / "spoc.json")
    result["checks"]["spoc"] = {key: {"numeric_values_matched": compare_numbers(value, saved[key]),
                                      "depth_ppm": value["depth_ppm"], "sigma_ppm": value["sigma_ppm"]}
                                  for key, value in reproduced.items()}
    run("figures", [work / "scripts/tic147362670_report_figures.py", ROOT / "data/archive", "--prepare"])
    figure_file = "tic147362670_report_revision_2026-12-03/figure_reproduction.json"
    result["checks"]["real_searches"] = load(work / VALIDATION / figure_file)
    # Compare complete saved periodogram and secondary-scan arrays as well.
    import numpy as np
    count = 0
    with np.load(work / VALIDATION / "tic147362670_report_revision_2026-12-03/plot_arrays.npz") as actual, \
            np.load(ROOT / "data" / VALIDATION / "tic147362670_report_revision_2026-12-03/plot_arrays.npz") as expected:
        assert set(actual.files) == set(expected.files)
        for key in expected.files:
            np.testing.assert_allclose(actual[key], expected[key], rtol=2e-5, atol=1e-5, equal_nan=True, err_msg=key)
            count += expected[key].size
    result["checks"]["plot_array_values_matched"] = count
    if args.leo:
        run("leo", [Path(__file__), "--worker", "leo", "--work", work, "--output", out])
        result["checks"]["leo"] = load(out / "leo.json")
        result["versions"]["leo-vetter"] = importlib.metadata.version("leo-vetter")
    else:
        result["not_rerun"].append("LEO-Vetter (enable --leo with its dependencies)")
    result["elapsed_seconds"] = round(time.monotonic() - started, 1)
    (out / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print("Offline checks completed. Results: " + str(out / "validation.json"))


if __name__ == "__main__":
    main()
