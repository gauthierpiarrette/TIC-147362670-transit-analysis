"""Check 2 of results/validation/tic147362670_consistency_checks_plan_2026-12-03.md (3 December 2026): the 9.25-d dip of
TIC 147362670 in the TESS-SPOC full-frame light curves of sectors 6, 7 and 33, with the QLP light curves of the same
sectors measured the same way. Exploratory, not blind (see the plan). These light curves share their photons with QLP.

The three HLSP files are those listed by the 2 December first look; they are read into memory, nothing is cached.

    .venv/bin/python scripts/tic147362670_consistency_tess_spoc.py
Output: results/validation/tic147362670_consistency_tess_spoc_2026-12-03.json
"""
from __future__ import annotations

import hashlib
import io
import json
import sys
import time
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
TIC = 147362670
SECTORS = (6, 7, 33)
OUT = ROOT / "results/validation/tic147362670_consistency_tess_spoc_2026-12-03.json"
CORE, BASE_IN, BASE_OUT, N_SHIFT, MIN_SEP = 0.35, 0.75, 3.0, 40, 5.0
UA = {"User-Agent": "generic-archive-client/1.0"}


def event_depths(t, f, P, T0, T14):
    """Per event: mean core flux against a straight line through the baseline on both sides. Returns (depths, core counts, epochs)."""
    out = []
    for e in range(int(np.floor((t.min() - T0) / P)), int(np.ceil((t.max() - T0) / P)) + 1):
        x = (t - (T0 + e * P)) / T14
        core = np.abs(x) < CORE
        base = (np.abs(x) > BASE_IN) & (np.abs(x) < BASE_OUT)
        if core.sum() < 3 or (base & (x < 0)).sum() < 3 or (base & (x > 0)).sum() < 3:
            continue
        c = np.polyfit(x[base], f[base], 1)
        out.append((float(np.mean(np.polyval(c, x[core]) - f[core])), int(core.sum()), e))
    return out


def combined(t, f, P, T0, T14):
    ev = event_depths(t, f, P, T0, T14)
    if not ev:
        return None, ev
    d, n = np.array([x[0] for x in ev]), np.array([x[1] for x in ev])
    return float(np.sum(d * n) / np.sum(n)), ev


def measure(series, P, T0, T14):
    """series: list of (t, f) per sector, each normalised to its median. Depth at the ephemeris, and at shifted phases."""
    t = np.concatenate([s[0] for s in series])
    f = np.concatenate([s[1] for s in series])
    depth, ev = combined(t, f, P, T0, T14)
    lo = MIN_SEP * T14
    shifts = np.linspace(lo, P - lo, N_SHIFT)
    ctrl = [combined(t, f, P, T0 + s, T14)[0] for s in shifts]
    ctrl = np.array([c for c in ctrl if c is not None])
    sigma = float(1.4826 * np.median(np.abs(ctrl - np.median(ctrl)))) if len(ctrl) > 5 else float("nan")
    return dict(depth_ppm=None if depth is None else 1e6 * depth, sigma_ppm=1e6 * sigma, n_events=len(ev), n_controls=int(len(ctrl)),
                control_median_ppm=float(1e6 * np.median(ctrl)) if len(ctrl) else None,
                controls_at_or_above=int(np.sum(ctrl >= depth)) if depth is not None else None,
                events=[dict(epoch=e, depth_ppm=1e6 * d, n_core=n) for d, n, e in ev])


def main():
    conv = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())["fit_prior"]
    P, T0, T14 = conv["period"]["median"], conv["t0"]["median"], conv["t14_hours"]["median"] / 24.0
    first = json.loads((ROOT / "results/bright_km100/vet/TIC147362670_first_look_2026-12-02.json").read_text())
    uris = {int(r["sector"]): r["product_uri"] for r in first["spoc_by_sector"]}
    spoc = {"PDCSAP_FLUX": [], "SAP_FLUX": []}
    files = []
    for s in SECTORS:
        r = requests.get("https://mast.stsci.edu/api/v0.1/Download/file", params={"uri": uris[s]}, headers=UA, timeout=180)
        r.raise_for_status()
        with fits.open(io.BytesIO(r.content)) as h:
            d = h[1].data
            t, q = np.array(d["TIME"], float), np.array(d["QUALITY"])
            hdr = h[1].header
            files.append(dict(sector=s, uri=uris[s], sha256=hashlib.sha256(r.content).hexdigest(), n_rows=int(len(t)),
                              crowdsap=hdr.get("CROWDSAP"), flfrcsap=hdr.get("FLFRCSAP"), exposure_s=float(np.nanmedian(np.diff(t)) * 86400)))
            for col in spoc:
                f = np.array(d[col], float)
                ok = (q == 0) & np.isfinite(t) & np.isfinite(f)
                spoc[col].append((t[ok], f[ok] / np.median(f[ok])))
    from newstars.pipeline import load_raw

    raws, fails = load_raw(TIC, list(SECTORS))
    qlp = []
    for raw in sorted(raws, key=lambda r_: r_["sector"]):
        ok = (raw["q"] == 0) & np.isfinite(raw["t"]) & np.isfinite(raw["f"])
        qlp.append((raw["t"][ok], raw["f"][ok] / np.median(raw["f"][ok])))
    res = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), label="exploratory, not blind; same photons as QLP",
               plan="results/validation/tic147362670_consistency_checks_plan_2026-12-03.md",
               script=str(Path(__file__).relative_to(ROOT)), script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               ephemeris=dict(P=P, T0=T0, T14_h=T14 * 24, source="results/converged_bright_cloud/seed7/TIC147362670.json fit_prior medians"),
               settings=dict(core=CORE, baseline=[BASE_IN, BASE_OUT], n_shifts=N_SHIFT, min_separation_durations=MIN_SEP),
               tess_spoc_files=files, qlp_sectors=sorted(int(r_["sector"]) for r_ in raws), qlp_download_failures=fails,
               tess_spoc_pdcsap=measure(spoc["PDCSAP_FLUX"], P, T0, T14), tess_spoc_sap=measure(spoc["SAP_FLUX"], P, T0, T14),
               qlp=measure(qlp, P, T0, T14))
    a, b = res["tess_spoc_pdcsap"], res["qlp"]
    z0 = a["depth_ppm"] / a["sigma_ppm"]
    diff = (b["depth_ppm"] - a["depth_ppm"]) / np.hypot(a["sigma_ppm"], b["sigma_ppm"])
    res["reading"] = "seen" if (z0 >= 3 and abs(diff) < 2) else ("absent" if (z0 < 2 and diff > 3) else "inconclusive")
    res["pdcsap_sigma_above_zero"], res["qlp_minus_pdcsap_sigma"] = float(z0), float(diff)
    OUT.write_text(json.dumps(res, indent=1, default=float))
    for k in ("tess_spoc_pdcsap", "tess_spoc_sap", "qlp"):
        m = res[k]
        print(f"{k}: {m['depth_ppm']:.0f} +/- {m['sigma_ppm']:.0f} ppm, {m['n_events']} events, controls at or above {m['controls_at_or_above']}/{m['n_controls']}; "
              f"per event {[(e['epoch'], round(e['depth_ppm'])) for e in m['events']]}")
    print(f"reading: {res['reading']} (PDCSAP {z0:.1f} sigma above zero; QLP minus PDCSAP {diff:+.1f} sigma)")
    print("wrote", OUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
