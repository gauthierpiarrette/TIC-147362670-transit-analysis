"""Check 1 of results/validation/tic147362670_consistency_checks_plan_2026-12-03.md (3 December 2026): Gaia DR4 epoch
photometry of the G 13.8 neighbour of TIC 147362670 under each timing solution. Exploratory, not blind (see the plan).

The unchanged photometry_test of scripts/gaia_dr4_epoch_checks.py is applied for six ephemerides (A-F of the plan).
Epoch photometry is read from ESA DataLink into memory; nothing is cached.

    .venv/bin/python scripts/tic147362670_consistency_gaia_timing.py
Output: results/validation/tic147362670_consistency_gaia_timing_2026-12-03.json
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import gaia_dr4_epoch_checks as E  # noqa: E402
import tic116156680_gaia_dr4_check as G  # noqa: E402

NEIGHBOUR_DR3 = 2947768237159283072
NEEDED = 0.0134                      # G band, all of the neighbour's light in the aperture (robustness JSON, depths_tested)
TIMING = ROOT / "results/validation/tic147362670_timing_2026-12-03"
OUT = ROOT / "results/validation/tic147362670_consistency_gaia_timing_2026-12-03.json"


def from_theta(ref, theta):
    """Epoch-0 time, period and duration (days) from the timing fit's (pivot offset min, period offset s, duration h)."""
    P = ref["P0"] + theta[1] / 86400.0
    t_pivot = ref["pivot_btjd"] + theta[0] / 1440.0
    return t_pivot - ref["pivot_epoch"] * P, P, theta[2] / 24.0


def main():
    refit = json.loads((TIMING / "timing_refit.json").read_text())
    review = json.loads((TIMING / "timing_review.json").read_text())
    conv = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())["fit_prior"]
    ref = dict(P0=refit["original_ephemeris"][1], pivot_btjd=refit["pivot_original_btjd"], pivot_epoch=refit["pivot_epoch"])
    q = refit["posterior_ephemeris"]
    sT_B = 0.5 * (q["p84"][0] - q["p16"][0])
    sP_B = 0.5 * (q["p84"][1] - q["p16"][1])
    eph = {}
    eph["A page-1 ephemeris (converged seed 7)"] = (conv["t0"]["median"], conv["period"]["median"], conv["t14_hours"]["median"] / 24.0,
                                                   max(conv["t0"]["minus"], conv["t0"]["plus"]), max(conv["period"]["minus"], conv["period"]["plus"]))
    eph["B six-sector fit, 1.8 px (posterior median)"] = (q["median"][0], q["median"][1], q["median"][2], sT_B, sP_B)
    modes = review["modes"]
    eph["C 2.2 px solution"] = (*from_theta(ref, modes["flux_r2p2"][0]["theta"]), sT_B, sP_B)
    eph["D 1.5 px, transit-like mode"] = (*from_theta(ref, modes["flux_r1p5"][0]["theta"]), sT_B, sP_B)
    tE, pE, dE = from_theta(ref, modes["flux_r1p5"][1]["theta"])
    eph["E 1.5 px, competing solution (1.2 h)"] = (tE, pE, dE, sT_B, sP_B)
    eph["F timing of E with the duration of B"] = (tE, pE, q["median"][2], sT_B, sP_B)

    match = G.esa(f"SELECT dr3_source_id, source_id, probable_match FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id = {NEIGHBOUR_DR3}")
    id4 = NEIGHBOUR_DR3
    for i in range(len(match)):
        if bool(match["probable_match"].iloc[i]) or int(match["source_id"].iloc[i]) == NEIGHBOUR_DR3:
            id4 = int(match["source_id"].iloc[i])          # column first: keeps the 19-digit id exact
    t0 = time.time()
    g = E.datalink([id4], "EPOCH_PHOTOMETRY", tries=6)
    if not len(g):
        sys.exit("no epoch photometry returned")
    gg = g[np.isfinite(g["g_flux"]) & (g["g_flux"] > 0) & np.isfinite(g["g_flux_error"]) & (g["g_flux_error"] > 0)]
    t = gg["g_obs_time"].to_numpy() - 1802.5                # BJD(TCB) - 2455197.5 -> BTJD
    f = gg["g_flux"].to_numpy()
    out = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), label="exploratory, not blind",
               plan="results/validation/tic147362670_consistency_checks_plan_2026-12-03.md",
               script=str(Path(__file__).relative_to(ROOT)), script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               neighbour=dict(gaia_dr3=NEIGHBOUR_DR3, gaia_dr4=id4), needed_depth=NEEDED, n_epochs=int(len(gg)),
               download_seconds=round(time.time() - t0, 1), ephemerides={})
    fmed = float(np.median(f))
    for name, (T0, P, T14, sT, sP) in eph.items():
        res = E.photometry_test(g, P, T0, T14, sP, sT, NEEDED)
        dt = E.dt_from_transit(t, P, T0)
        near = np.abs(dt) < T14
        res.update(T0_btjd=T0, P=P, T14_h=T14 * 24,
                   epochs_within_one_duration=[dict(btjd=float(a), offset_h=float(b * 24), inside_T14=bool(abs(b) < 0.5 * T14),
                                                    in_core=bool(abs(b) < E.IN_FRAC * T14), flux_over_median=float(c / fmed))
                                               for a, b, c in sorted(zip(t[near], dt[near], f[near]))])
        out["ephemerides"][name] = res
        d, e = res.get("depth", float("nan")), res.get("depth_err", float("nan"))
        print(f"{name}: T14 {T14 * 24:.2f} h, in core {res.get('n_in')}, inside T14 {sum(x['inside_T14'] for x in res['epochs_within_one_duration'])}, "
              f"depth {100 * d:.3f} +/- {100 * e:.3f}% (needed {100 * NEEDED:.2f}%) -> {res.get('reading')}", flush=True)
    AD = [k for k in out["ephemerides"] if k[0] in "ABCD"]
    out["summary"] = ("holds under every transit-like solution" if all(out["ephemerides"][k].get("reading") == "excluded as the source" for k in AD)
                      else "depends on the timing solution")
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print("summary:", out["summary"]); print("wrote", OUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
