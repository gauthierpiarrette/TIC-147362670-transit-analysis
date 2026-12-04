"""Check 1 of results/validation/tic147362670_consistency_checks_plan_2026-12-03.md, interim version from saved epochs
(3 December 2026). ESA DataLink dropped every connection at 15:57-16:10 CET, so the planned fresh run of
scripts/tic147362670_consistency_gaia_timing.py could not read the epoch photometry. This script answers the same
question from the 12 epochs of the G 13.8 neighbour within one transit duration that
scripts/tic147362670_gaia_robustness.py saved on 2 December (normalised flux, errors already scaled by 2.0 to the
out-of-transit scatter). For each ephemeris A-F of the plan: the epochs in the core (|dt| < 0.35 T14), their weighted
mean depth and the plan's reading. Difference from the planned run: the error scale is the saved one (computed with
ephemeris A), not recomputed per ephemeris. Exploratory, not blind.

    .venv/bin/python scripts/tic147362670_consistency_gaia_timing_saved.py
Output: results/validation/tic147362670_consistency_gaia_timing_saved_epochs_2026-12-03.json
"""
import hashlib
import json
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
TIMING = ROOT / "results/validation/tic147362670_timing_2026-12-03"
SAVED = ROOT / "results/validation/tic147362670_gaia_robustness_2026-12-02.json"
OUT = ROOT / "results/validation/tic147362670_consistency_gaia_timing_saved_epochs_2026-12-03.json"
NEEDED, IN_FRAC = 0.0134, 0.35

refit = json.loads((TIMING / "timing_refit.json").read_text())
review = json.loads((TIMING / "timing_review.json").read_text())
conv = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())["fit_prior"]
P0, PIV, EP = refit["original_ephemeris"][1], refit["pivot_original_btjd"], refit["pivot_epoch"]


def from_theta(th):
    P = P0 + th[1] / 86400.0
    return PIV + th[0] / 1440.0 - EP * P, P, th[2] / 24.0


q, m = refit["posterior_ephemeris"]["median"], review["modes"]
tE, pE, dE = from_theta(m["flux_r1p5"][1]["theta"])
EPH = {"A page-1 ephemeris (converged seed 7)": (conv["t0"]["median"], conv["period"]["median"], conv["t14_hours"]["median"] / 24.0),
       "B six-sector fit, 1.8 px (posterior median)": (q[0], q[1], q[2]),
       "C 2.2 px solution": from_theta(m["flux_r2p2"][0]["theta"]),
       "D 1.5 px, transit-like mode": from_theta(m["flux_r1p5"][0]["theta"]),
       "E 1.5 px, competing solution (1.2 h)": (tE, pE, dE),
       "F timing of E with the duration of B": (tE, pE, q[2])}
nb = json.loads(SAVED.read_text())["neighbour"]
pts = nb["epochs_near_transit"]
out = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), label="exploratory, not blind; interim, from saved epochs",
           plan="results/validation/tic147362670_consistency_checks_plan_2026-12-03.md",
           script=str(Path(__file__).relative_to(ROOT)), script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
           saved_epochs=dict(file=str(SAVED.relative_to(ROOT)), sha256=hashlib.sha256(SAVED.read_bytes()).hexdigest(), n=len(pts),
                             error_scale=nb.get("error_scale"), max_abs_offset_h_under_A=max(abs(p["dt_median_h"]) for p in pts)),
           needed_depth=NEEDED, ephemerides={})
for name, (T0, P, T14) in EPH.items():
    rows = []
    for p in pts:
        dt = (p["btjd"] - T0 + 0.5 * P) % P - 0.5 * P
        rows.append(dict(btjd=p["btjd"], offset_h=dt * 24, in_core=bool(abs(dt) < IN_FRAC * T14), inside_T14=bool(abs(dt) < 0.5 * T14),
                         flux=p["flux"], err=p["err"]))
    core = [r for r in rows if r["in_core"]]
    res = dict(T0_btjd=T0, P=P, T14_h=T14 * 24, n_in_core=len(core), n_inside_T14=sum(r["inside_T14"] for r in rows), epochs=rows)
    if core:
        w = np.array([1 / r["err"] ** 2 for r in core])
        f = np.array([r["flux"] for r in core])
        d, e = float(1 - np.sum(w * f) / np.sum(w)), float(1 / np.sqrt(np.sum(w)))
        res.update(depth=d, depth_err=e, reading="excluded as the source" if d + 3 * e < NEEDED else
                   ("consistent with being the source" if abs(d - NEEDED) < 2 * e and d > 3 * e else "inconclusive"))
    else:
        res.update(reading="inconclusive (no saved epoch in the core)")
    out["ephemerides"][name] = res
    print(f"{name}: T14 {T14 * 24:.2f} h, in core {len(core)}, inside T14 {res['n_inside_T14']}, "
          + (f"depth {100 * res['depth']:.3f} +/- {100 * res['depth_err']:.3f}% (needed {100 * NEEDED:.2f}%)" if core else "no depth")
          + f" -> {res['reading']}")
out["summary"] = ("holds under every transit-like solution" if all(out["ephemerides"][k]["reading"] == "excluded as the source"
                                                                 for k in out["ephemerides"] if k[0] in "ABCD") else "depends on the timing solution")
OUT.write_text(json.dumps(out, indent=1, default=float))
print("summary:", out["summary"]); print("wrote", OUT.relative_to(ROOT))
