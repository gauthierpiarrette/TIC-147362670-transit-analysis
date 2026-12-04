"""More LEO-Vetter runs for TIC 147362670 (2 December 2026), decided after run B of scripts/tic147362670_leo_vetter.py.

Why: run B (QLP 6, 7, 33, 87 plus TESScut 109, 110) failed four false-alarm tests with MES 1.6, against 12.1 for run A.
The cause, found afterwards: two consecutive unflagged points in sector 110 at 0.80 and 0.67 of the normal flux (BTJD
4360.267-4360.277, 4.3 days from any predicted transit), which raise that sector's standard deviation from about 465 to
7203 ppm. TESScut frames were already restricted to QUALITY = 0; these two points are not flagged.

Runs (both decided after run B; B2 is exploratory):
- B2: run B with the glitch rule of scripts/tic147362670_requested_checks.py (rule 2: runs of points more than 10 MAD from the
  sector median lasting at most 30 minutes are removed), which removes these two points and nothing else.
- C: one TESScut extraction of all six sectors (light curve U of scripts/tic147362670_requested_checks.py, 1.8-pixel aperture),
  prepared with the transits masked over 2.4 search durations, the same rule applied; as run C for TIC 116156680
  (scripts/tic116156680_leo_vetter_uniform.py).
Everything else as in scripts/tic147362670_leo_vetter.py, whose vet() is imported: converged ephemeris (seed-7 medians),
the same star, LEO-Vetter's default thresholds, flux-level tests only. Nothing is changed after seeing these results.

Output: results/validation/tic147362670_leo_vetter_more_2026-12-02.json and _B2.png, _C.png.
    <leo-env>/bin/python scripts/tic147362670_leo_vetter_more.py <inputs folder>
"""
from __future__ import annotations

import hashlib
import importlib.metadata
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import tic147362670_leo_vetter as M  # noqa: E402

OUT = ROOT / "results/validation/tic147362670_leo_vetter_more_2026-12-02"


def main():
    inp = Path(sys.argv[1])
    M.OUT = OUT                                  # plots go to <OUT>_<label>.png
    meta = json.loads((inp / "meta.json").read_text())
    P, T0, dur_h = meta["period"], meta["t0"], meta["duration_hours"]
    s = meta["star"]
    rad, e_rad, mass, e_mass, teff = s["rad"], s["e_rad"], s["mass"], s["e_mass"], s["Teff"]
    logg = 4.438 + np.log10(mass) - 2 * np.log10(rad)
    u1, u2 = M.quadratic_ldc(teff, logg)
    st = dict(rad=rad, e_rad=e_rad, mass=mass, e_mass=e_mass, Teff=teff, e_Teff=M.E_TEFF_ASSUMED, logg=float(logg),
              rho=mass / rad ** 3, u1=float(u1), u2=float(u2))
    a = pd.read_csv(inp / "runA.csv")
    b2 = pd.read_csv(inp / "runB2_new.csv")
    c = pd.read_csv(inp / "runC.csv")
    t0 = time.time()
    runs = dict(
        B2=M.vet("B2", np.r_[a.t, b2.t], np.r_[a.f, b2.f], np.r_[a.e, b2.e], np.r_[a.sector, b2.sector], st, P, T0, dur_h),
        C=M.vet("C", c.t.to_numpy(), c.f.to_numpy(), c.e.to_numpy(), c.sector.to_numpy(), st, P, T0, dur_h))
    runs["B2"]["label"] = "exploratory (glitch rule decided after run B)"
    runs["C"]["label"] = "one TESScut extraction of all six sectors (decided after run B)"
    out = dict(tic=M.TIC, created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               script=str(Path(__file__).relative_to(ROOT)),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               vet_from=dict(script="scripts/tic147362670_leo_vetter.py",
                             sha256=hashlib.sha256((ROOT / "scripts/tic147362670_leo_vetter.py").read_bytes()).hexdigest()),
               leo_vetter_version=importlib.metadata.version("leo-vetter"), thresholds=M.th._default_thresholds,
               ephemeris=dict(period=P, t0_btjd=T0, duration_hours=dur_h, source=meta["ephemeris_source"]),
               inputs=dict(runA=len(a), runB2_new=len(b2), runC=len(c)), star=st, runs=runs,
               seconds=round(time.time() - t0, 1))
    OUT.with_suffix(".json").write_text(json.dumps(out, indent=1, default=M.to_py))
    for k, r in runs.items():
        m = r["metrics"]
        print(f"run {k}: sectors {r['sectors']}, {r['n_points']} points, transits {m.get('N_transit')}, "
              f"MES {m.get('MES')}, new_MES {m.get('new_MES')} ({m.get('new_N_transit')} good transits), passes={r['passes']}")
        for msg in r["failed_tests"]:
            print("   FAILED:", msg)
    print("wrote", OUT.with_suffix(".json").relative_to(ROOT))


if __name__ == "__main__":
    main()
