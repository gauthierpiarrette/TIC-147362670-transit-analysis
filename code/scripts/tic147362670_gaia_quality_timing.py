"""Gaia DR4 quality selection and timing correlation for the 27.1" neighbour of TIC 147362670 (2 December 2026, night).

Why: a reviewer found two gaps in scripts/tic147362670_gaia_robustness.py. (1) The quality check compared flag values
with their frequency, which does not show that a measurement is usable; the DR4 definitions must be applied. (2) The
timing draws took period and epoch as independent; their correlation was not measured (the converged run saved
quantiles, not samples), so either joint samples or a demonstration that the correlation does not matter is needed.
This script is labelled exploratory: the selection below was defined after the earlier results were seen, from the
DR4 datamodel alone (gea.esac.esa.int/archive/documentation/GDR4/.../ssec_dm_epoch_photometry.html, read 2 Dec 2026),
not from the fluxes.

Quality selection (from the DR4 definitions):
- transit_acq_flags (scalar): bits 0-3 (BP/RP window truncated or missing) must be clear. Bits 7-8 are a TDI counter,
  bit 13 is always set; neither is a quality flag.
- transit_proc_flags (scalar): bits 10-15 (dubious colour, dead columns, anomalously low or high samples, centroid
  problem, attitude issue) must be clear.
- phot_ccd_proc_flags (12 elements: SM, AF1-AF9, BP, RP): on the G-band elements (SM and AF1-AF9), bits 1-5 and 8
  (position failure, AC clamping, no calibration, replaced calibration, calibration failure, satellite event) must be
  clear. Q1 keeps bits 6 and 7 (the datamodel says FoV-level photometry uses all calibrated CCD data regardless of bit
  7, and bit 6 concerns the mean source photometry); Q2 also requires bit 7 clear on the G-band elements.
- The element order is taken from the datamodel's list; the BP/RP-only bits (9-12) must then appear only in elements 10
  and 11, which is checked.

Timing: Gaussian draws with each parameter's larger half-width (P +/- 0.0001239 d, T0 +/- 0.005989 d at the fit's
reference epoch), with correlation rho = -0.95, -0.5, 0, +0.5, +0.95 (20,000 draws each, numpy default_rng(20261202)).
For each rho: the fraction of draws in which each key epoch is inside T14 and inside T23, and the same likelihood ratio
as before (trapezoid, depths D_G 1.34%, D_T 1.58% and D_T/2), under no selection, Q1 and Q2.

Output: results/validation/tic147362670_gaia_quality_timing_2026-12-02.json (exploratory).
Run from the project root: .venv/bin/python scripts/tic147362670_gaia_quality_timing.py
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import gaia_dr4_epoch_checks as E  # noqa: E402
import tic147362670_gaia_robustness as R  # noqa: E402

OUT = ROOT / "results/validation/tic147362670_gaia_quality_timing_2026-12-02.json"
KEY = (552.2906, 709.5924, 1153.7763)
DEPTHS = {"D_G": 0.013395, "D_T": 0.0158284, "D_T/2": 0.0079142}
RHOS = (-0.95, -0.5, 0.0, 0.5, 0.95)


def ints(x):
    return [int(v) for v in re.findall(r"-?\d+", str(x))]


def main():
    t_start = time.time()
    fp = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())["fit_prior"]
    P0, T00 = fp["period"]["median"], fp["t0"]["median"]
    sP, sT = max(fp["period"]["minus"], fp["period"]["plus"]), max(fp["t0"]["minus"], fp["t0"]["plus"])
    phot = E.datalink([R.NB], "EPOCH_PHOTOMETRY", tries=6)
    g, t, fn, en, scale = R.photometry(phot, P0, T00)
    acq = g["transit_acq_flags"].astype(int).to_numpy()
    proc = g["transit_proc_flags"].astype(int).to_numpy()
    ccd = [ints(x) for x in g["phot_ccd_proc_flags"]]
    n_el = sorted({len(c) for c in ccd})
    # consistency of the element order: BP/RP-only bits 9-12 must sit in elements 10-11 only
    bprp_bits = (1 << 9) | (1 << 10) | (1 << 11) | (1 << 12)
    order_ok = all(not any(c[i] & bprp_bits for i in range(0, 10)) for c in ccd if len(c) == 12)
    bad_ccd = (1 << 1) | (1 << 2) | (1 << 3) | (1 << 4) | (1 << 5) | (1 << 8)
    gband_bad = np.array([any(c[i] & bad_ccd for i in range(0, 10)) if len(c) == 12 else True for c in ccd])
    gband_b7 = np.array([any(c[i] & (1 << 7) for i in range(0, 10)) if len(c) == 12 else True for c in ccd])
    q1 = ((acq & 0xF) == 0) & ((proc & 0xFC00) == 0) & ~gband_bad
    q2 = q1 & ~gband_b7
    key_rows = []
    for kt in KEY:
        k = int(np.argmin(np.abs(t - kt)))
        key_rows.append(dict(btjd=float(t[k]), flux=float(fn[k]), err=float(en[k]), acq=int(acq[k]), proc=int(proc[k]),
                             phot_ccd_proc_flags=ccd[k], in_Q1=bool(q1[k]), in_Q2=bool(q2[k])))
    rng = np.random.default_rng(R.SEED)
    res = {}
    for rho in RHOS:
        cov = np.array([[sP**2, rho * sP * sT], [rho * sP * sT, sT**2]])
        dr = rng.multivariate_normal([P0, T00], cov, R.N_DRAW)
        Ps, T0s = dr[:, 0], dr[:, 1]
        inside = []
        for kr in key_rows:
            dt = (kr["btjd"] - T0s + 0.5 * Ps) % Ps - 0.5 * Ps
            inside.append(dict(btjd=kr["btjd"], frac_T14=float(np.mean(np.abs(dt) < 0.5 * R.T14)),
                               frac_T23=float(np.mean(np.abs(dt) < 0.5 * R.T23))))
        bf = {}
        for sel_name, sel in (("none", None), ("Q1", q1), ("Q2", q2)):
            bf[sel_name] = {d: R.bayes(t, fn, en, Ps, T0s, D, sel)["bayes_factor_eclipse_vs_none"] for d, D in DEPTHS.items()}
        res[f"rho={rho:+.2f}"] = dict(key_epochs_inside=inside, bayes_factors=bf)
    out = dict(tic=147362670, neighbour_gaia_dr3=R.NB, label="exploratory", created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               script=str(Path(__file__).relative_to(ROOT)),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               n_epochs=int(len(t)), error_scale=scale, ccd_flag_array_lengths=n_el, element_order_check_passed=order_ok,
               n_Q1=int(q1.sum()), n_Q2=int(q2.sum()), key_epochs=key_rows,
               timing=dict(sigma_P=sP, sigma_T0=sT, rhos=list(RHOS)), results=res, seconds=round(time.time() - t_start, 1))
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(f"epochs {len(t)}, CCD array lengths {n_el}, element order check {order_ok}, Q1 {int(q1.sum())}, Q2 {int(q2.sum())}")
    for kr in key_rows:
        print(f"  key {kr['btjd']:.3f}: flux {kr['flux']:.4f}+/-{kr['err']:.4f} acq {kr['acq']} proc {kr['proc']} "
              f"ccd {kr['phot_ccd_proc_flags']} Q1 {kr['in_Q1']} Q2 {kr['in_Q2']}")
    for rk, v in res.items():
        ins = ", ".join(f"{x['frac_T14']:.3f}/{x['frac_T23']:.3f}" for x in v["key_epochs_inside"])
        b = v["bayes_factors"]
        print(f"  {rk}: inside T14/T23 {ins} | B none {b['none']['D_G']:.2g}/{b['none']['D_T/2']:.2g}, "
              f"Q1 {b['Q1']['D_G']:.2g}/{b['Q1']['D_T/2']:.2g}, Q2 {b['Q2']['D_G']:.2g}/{b['Q2']['D_T/2']:.2g} (D_G / D_T/2)")
    print("wrote", OUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
