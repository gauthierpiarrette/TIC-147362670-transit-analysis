"""Inputs for LEO-Vetter on TIC 147362670 (2 December 2026): light curves prepared with the pipeline, written to a
temporary folder for scripts/tic147362670_leo_vetter.py, which runs in LEO-Vetter's own environment.

    .venv/bin/python scripts/tic147362670_leo_inputs.py --out <scratch folder>

Same recipe as for TIC 116156680 (scripts/tic116156680_leo_vetter.py, 30 Nov 2026):
- run A: the QLP light curves of the searched sectors (6, 7, 33, 87), prepared with the pipeline's prepare() with the
  transits masked over 2.4 search durations (1-day running median, 10-min bins, edge trimming and clipping, per-sector
  MAD errors);
- run B: run A plus the never-used sectors 109 and 110 from TESScut images, 1.8-pixel aperture photometry with the sky
  beyond 3.5 px (as in scripts/new_sectors_test.py), prepared the same way.
Ephemeris: the converged stage, seed 7 (results/converged_bright_cloud/seed7/TIC147362670.json, fit_prior medians).
Star: TIC row from the archive check (results/bright_km100/vet/TIC147362670_archive_status_2026-12-02.json).
Images and light curves are read into memory; only the prepared arrays go to the temporary folder.

Known flaw (found on 2 December 2026 after run B, kept so that run B stays reproducible): the TESScut frames are
numbered consecutively after the quality cut (cad=np.arange(n)), so the 10-minute bins of prepare() do not follow the
real cadences where frames were removed. In sector 110, three consecutive unflagged frames at BTJD 4360.272-4360.277
(42%, 33% and 67% of the normal flux, just after two flagged frames) were split across two bins (0.80 and 0.67), which
prepare()'s isolated-dip clipping cannot remove. scripts/tic147362670_requested_checks.py numbers frames from their times;
there the three frames share one bin and prepare() clips it.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
TIC = 147362670


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    from newstars.lightcurve import prepare
    from newstars.pipeline import load_raw
    from newstars import pixels
    from converged_stage import _patient_cutouts

    _patient_cutouts()
    rec = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())
    fp = rec["fit_prior"]
    P, T0, t14 = fp["period"]["median"], fp["t0"]["median"], fp["t14_hours"]["median"]
    cand = {int(c["tic"]): c for c in json.loads((ROOT / "results/bright_km100/candidates.json").read_text())}[TIC]
    sd = float(cand["duration"])
    ra, dec = float(cand["ra"]), float(cand["dec"])
    arch = json.loads((ROOT / "results/bright_km100/vet/TIC147362670_archive_status_2026-12-02.json").read_text())
    row = arch.get("tic_row") or {}
    mask = (P, T0, 2.4 * sd)
    raws, fails = load_raw(TIC, [6, 7, 33, 87])
    lca = prepare(raws, window_days=1.0, transit_mask=mask)
    pd.DataFrame(dict(t=lca.t, f=lca.f, e=lca.e, sector=lca.sector)).to_csv(a.out / "runA.csv", index=False)
    new = []
    for s in (109, 110):
        c = pixels.fetch_cutout(ra, dec, s)
        t, flux = c["t"], c["flux"]
        ny, nx = flux.shape[1:]
        tx, ty = c["wcs"].all_world2pix([[ra, dec]], 0)[0]
        yy, xx = np.mgrid[:ny, :nx]
        r = np.hypot(xx - tx, yy - ty)
        sky = np.median(flux[:, r > 3.5], axis=1)
        phot = {rad: (flux[:, r <= rad] - sky[:, None]).sum(axis=1) for rad in (1.5, 1.8, 2.2)}
        n = len(t)
        new.append(dict(sector=s, t=t, f=phot[1.8], fraw=phot[1.8], fs=phot[1.5], fl=phot[2.2], x=np.zeros(n), y=np.zeros(n),
                        q=np.zeros(n, int), cad=np.arange(n)))
    lcb = prepare(new, window_days=1.0, transit_mask=mask)
    pd.DataFrame(dict(t=lcb.t, f=lcb.f, e=lcb.e, sector=lcb.sector)).to_csv(a.out / "runB_new.csv", index=False)
    meta = dict(tic=TIC, period=P, t0=T0, duration_hours=t14, search_duration=sd, mask=list(mask), ra=ra, dec=dec,
                qlp_sectors=sorted(r_["sector"] for r_ in raws), qlp_download_failures=fails,
                tesscut_sectors=[109, 110], n_runA=int(len(lca)), n_runB_new=int(len(lcb)),
                star=dict(rad=row.get("rad"), e_rad=row.get("e_rad"), mass=row.get("mass"), e_mass=row.get("e_mass"),
                          Teff=row.get("Teff"), e_Teff=row.get("e_Teff")),
                ephemeris_source="results/converged_bright_cloud/seed7/TIC147362670.json fit_prior medians")
    (a.out / "meta.json").write_text(json.dumps(meta, indent=1, default=float))
    print(json.dumps(meta, indent=1, default=float))


if __name__ == "__main__":
    main()
