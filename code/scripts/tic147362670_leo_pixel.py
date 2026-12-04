"""LEO-Vetter's pixel-level test for TIC 147362670 (2 December 2026), made exactly as for TIC 116156680
(scripts/tic116156680_leo_pixel.py, 1 December 2026), with a three-outcome reading (supports the target / supports
another source / inconclusive).

Why: the vet-candidate skill lists LEO-Vetter's pixel-level (off-target) test, and LEO-Vetter is
the kind of automated vetting TESS applies. The flux-level runs are in scripts/tic147362670_leo_vetter.py and
scripts/tic147362670_leo_vetter_more.py.

Rules, fixed before the first run (the same as for TIC 116156680 except the star, its sectors and its neighbors):
1. Software: leo-vetter 1.2.0 with its recommended dependency transit-diffImage (GitHub stevepur/transit-diffImage,
   commit recorded at run time) and tess-point, in a separate environment. Package defaults: 21 x 21-pixel TESScut
   cutouts, n_bad = 0, quality flags from the cutouts. Sectors 6, 7, 33, 87, 109 and 110. Planet parameters from
   LEO-Vetter run C's transit fit, the package's default path (run C: one TESScut extraction of all six sectors, the
   runC.csv written by scripts/tic147362670_requested_checks.py, with the converged ephemeris and the star of
   scripts/tic147362670_leo_vetter.py). Target position: the TIC position; the package corrects proper motion.
2. Recorded per sector: success, PRF-fit quality (the package's correlation coefficient), fitted pixel position,
   offset from the corrected TIC position (east, north, total, arcsec); and LEO-Vetter's offset_mean and offset_qual.
   LEO-Vetter's own off-target test: offset_qual > 15 arcsec fails.
3. Position uncertainty (not provided by the package): per sector, 200 refits with the package's PRF fit
   (transitCentroids.tess_PRF_centroid, same PRF model) to the difference image plus Gaussian noise drawn from its
   diffImageSigma (numpy default_rng(20261202)). Refit offsets are converted to east/north arcsec with the local
   pixel-to-sky Jacobian (package's pix_to_ra_dec, +-0.5-pixel differences). Per-sector covariance = sample covariance
   of the refit offsets + (2 arcsec)^2 on each axis (systematic floor). Combined offset = inverse-covariance-weighted
   mean of the fitted sectors, covariance S = (sum of inverse covariances)^-1.
4. Outcome, with squared Mahalanobis distances d^2 under S:
   - "supports the target": at least 3 sectors fitted; LEO-Vetter's off-target test passes; the target lies inside the
     95% region of the combined position (d^2 <= 5.99); and every capable Gaia neighbor (bright_enough in the converged
     stage's source list, results/converged_bright_cloud/seed7/TIC147362670.json) lies outside the 99.73% region
     (d^2 > 11.83);
   - "supports another source": the target lies outside the 99.73% region (d^2 > 11.83) and at least one capable
     neighbor lies inside the 95% region (d^2 <= 5.99);
   - "inconclusive": any other case.
   Even "supports the target" leaves blends with sources too faint or too close for Gaia possible.
5. Also reported, not used for the outcome: the combined position from the plain scatter of the per-sector offsets.
6. Downloads go to a temporary folder in the scratchpad, deleted after a successful run. Recorded: the TESScut request
   parameters, cadence counts, transits used, software versions, settings, and the diagnostics
   (results/validation/tic147362670_leo_pixel_2026-12-02.json and .png).
7. Nothing is changed after seeing the results; further runs are labelled exploratory.

Run from the project root (network: MAST TESScut, MAST TIC, TESS PRF files):
    <leo-env>/bin/python scripts/tic147362670_leo_pixel.py <temporary folder> <transit-diffImage clone> <LEO inputs folder>
"""
from __future__ import annotations

import contextlib
import hashlib
import importlib.metadata
import importlib.util
import io
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from leo_vetter import thresholds as th  # noqa: E402
from leo_vetter.main import TCELightCurve  # noqa: E402
from leo_vetter.pixel import pixel_vetting  # noqa: E402
from transitDiffImage import tessDiffImage, tessprfmodel, transitCentroids  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/validation/tic147362670_leo_pixel_2026-12-02"
TIC = 147362670
_CAND = {int(c["tic"]): c for c in json.loads((ROOT / "results/bright_km100/candidates.json").read_text())}[TIC]
RA, DEC = float(_CAND["ra"]), float(_CAND["dec"])
SECTORS = [6, 7, 33, 87, 109, 110]
N_REFIT, SEED, FLOOR = 200, 20261202, 2.0
D95, D997 = 5.99, 11.83

_spec = importlib.util.spec_from_file_location("leo147", ROOT / "scripts/tic147362670_leo_vetter.py")
leo147 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(leo147)


def run_c(inp: Path):
    """LEO-Vetter run C of scripts/tic147362670_leo_vetter_more.py, rebuilt: same inputs, ephemeris and star."""
    import pandas as pd

    meta = json.loads((inp / "meta.json").read_text())
    P, T0, dur_h = meta["period"], meta["t0"], meta["duration_hours"]
    s = meta["star"]
    logg = 4.438 + np.log10(s["mass"]) - 2 * np.log10(s["rad"])
    u1, u2 = leo147.quadratic_ldc(s["Teff"], logg)
    st = dict(rad=s["rad"], e_rad=s["e_rad"], mass=s["mass"], e_mass=s["e_mass"], Teff=s["Teff"],
              e_Teff=leo147.E_TEFF_ASSUMED, logg=float(logg), rho=s["mass"] / s["rad"] ** 3, u1=float(u1), u2=float(u2))
    c = pd.read_csv(inp / "runC.csv").sort_values("t")
    t, f, e = c.t.to_numpy(), c.f.to_numpy(), c.e.to_numpy()
    tlc = TCELightCurve(TIC, t, f, f, e, P, T0, dur_h / 24.0)
    with contextlib.redirect_stdout(io.StringIO()):
        tlc.compute_flux_metrics(st, verbose=False)
    return tlc


def sky_offset(sector, cam, ccd, col, row, ra0, dec0):
    ra, dec = tessDiffImage.pix_to_ra_dec(sector, cam, ccd, col, row)
    return np.array([(ra - ra0) * np.cos(np.radians(dec0)) * 3600.0, (dec - dec0) * 3600.0])


def per_sector(centroid, pixel_data, rng):
    images, catalogue = pixel_data[0], pixel_data[1]
    s, cam, ccd = centroid["sector"], centroid["cam"], centroid["ccd"]
    ra0, dec0 = catalogue["correctedRa"][0], catalogue["correctedDec"][0]
    col, row = centroid["fit_col"], centroid["fit_row"]
    off = sky_offset(s, cam, ccd, col, row, ra0, dec0)
    jac = np.column_stack([(sky_offset(s, cam, ccd, col + 0.5, row, ra0, dec0) - off) / 0.5,
                           (sky_offset(s, cam, ccd, col, row + 0.5, ra0, dec0) - off) / 0.5])
    prf = tessprfmodel.SimpleTessPRF(shape=images["diffImage"].shape, sector=s, camera=cam, ccd=ccd,
                                     column=catalogue["extent"][0], row=catalogue["extent"][2])
    sig = np.nan_to_num(images["diffImageSigma"], nan=0.0)
    fits_ = []
    for _ in range(N_REFIT):
        noisy = images["diffImage"] + rng.normal(0.0, 1.0, sig.shape) * sig
        with contextlib.redirect_stdout(io.StringIO()):
            v, q, *_ = transitCentroids.tess_PRF_centroid(prf, catalogue["extent"], noisy, catalogue)
        fits_.append(off + jac @ np.array([v[0] - col, v[1] - row]))
    fits_ = np.array(fits_)
    cov = np.cov(fits_.T) + FLOOR**2 * np.eye(2)
    return dict(sector=int(s), camera=int(cam), ccd=int(ccd), quality=float(centroid["quality"]),
                fit_col=float(col), fit_row=float(row), tic_col=float(centroid["tic_col"]), tic_row=float(centroid["tic_row"]),
                offset_east=float(off[0]), offset_north=float(off[1]), offset_arcsec=float(np.hypot(*off)),
                leo_offset_arcsec=float(centroid["offset_arc"]), refit_sd_east=float(fits_[:, 0].std()),
                refit_sd_north=float(fits_[:, 1].std()), cov_with_floor=cov.tolist(),
                n_cadences=int(len(pixel_data[2]["time"])), n_in_transit=int(len(pixel_data[3])),
                n_out_transit=int(len(pixel_data[4])), transits_used=int(len(pixel_data[5]))), fits_


def mahal2(p, mu, cov):
    d = np.asarray(p, float) - mu
    return float(d @ np.linalg.solve(cov, d))


def ellipse(ax, mu, cov, d2, **kw):
    vals, vecs = np.linalg.eigh(cov)
    t = np.linspace(0, 2 * np.pi, 200)
    pts = (vecs @ (np.sqrt(vals * d2)[:, None] * np.array([np.cos(t), np.sin(t)]))).T + mu
    ax.plot(pts[:, 0], pts[:, 1], **kw)


def main(tmp: Path, clone: Path, inp: Path):
    t_start = time.time()
    tmp.mkdir(parents=True, exist_ok=True)
    tlc = run_c(inp)
    log = io.StringIO()
    with contextlib.redirect_stdout(log):
        tdi, good_sectors, good_pixel_data, good_centroids = pixel_vetting(
            tlc, dict(tic=TIC, ra=RA, dec=DEC), SECTORS, tdi_dir=str(tmp))
    m = tlc.metrics
    off_flag, _ = th.offset(m, th._default_thresholds) if "offset_qual" in m else (None, None)
    rng = np.random.default_rng(SEED)
    rows, clouds = [], []
    for cen, pix in zip(good_centroids, good_pixel_data):
        r, cloud = per_sector(cen, pix, rng)
        rows.append(r); clouds.append(cloud)
    neighbors = [s for s in json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json")
                                       .read_text())["sources"]["neighbours"] if s.get("bright_enough")]
    result = dict(n_sectors_fitted=len(rows))
    if rows:
        inv = [np.linalg.inv(np.array(r["cov_with_floor"])) for r in rows]
        S = np.linalg.inv(np.sum(inv, axis=0))
        mu = S @ np.sum([iv @ np.array([r["offset_east"], r["offset_north"]]) for iv, r in zip(inv, rows)], axis=0)
        d2_target = mahal2([0.0, 0.0], mu, S)
        nb = [dict(source_id=s["source_id"], sep_arcsec=s["sep_arcsec"], east=s["east"], north=s["north"],
                   d2=mahal2([s["east"], s["north"]], mu, S)) for s in neighbors]
        leo_pass = (off_flag is not None) and (not bool(off_flag))
        if len(rows) >= 3 and leo_pass and d2_target <= D95 and all(n["d2"] > D997 for n in nb):
            outcome = "supports the target"
        elif d2_target > D997 and any(n["d2"] <= D95 for n in nb):
            outcome = "supports another source"
        else:
            outcome = "inconclusive"
        x = np.array([[r["offset_east"], r["offset_north"]] for r in rows])
        scatter = dict(mean=x.mean(axis=0).tolist(),
                       cov_of_mean=(np.cov(x.T) / len(x)).tolist() if len(x) >= 3 else None)
        result.update(combined_offset_arcsec=dict(east=float(mu[0]), north=float(mu[1]), total=float(np.hypot(*mu))),
                      combined_cov=S.tolist(), combined_sd_east=float(np.sqrt(S[0, 0])),
                      combined_sd_north=float(np.sqrt(S[1, 1])), d2_target=d2_target, neighbors=nb,
                      min_neighbor_d2=float(min(n["d2"] for n in nb)), leo_offset_test_passes=leo_pass,
                      outcome=outcome, check_plain_scatter=scatter)
    commit = subprocess.run(["git", "-C", str(clone), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    out = dict(
        tic=TIC, created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        script=str(Path(__file__).relative_to(ROOT)),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        software={p: importlib.metadata.version(p) for p in ("leo-vetter", "transit-diffimage", "tess-point", "astroquery",
                                                             "numpy", "scipy", "astropy")} | {"transit-diffImage commit": commit},
        settings=dict(sectors=SECTORS, cutout_pixels=21, n_bad=0, n_refit=N_REFIT, seed=SEED, floor_arcsec=FLOOR,
                      tesscut_request=f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={RA}&dec={DEC}&y=21&x=21&sector=<s>",
                      neighbors_from="results/converged_bright_cloud/seed7/TIC147362670.json sources.neighbours (bright_enough)",
                      planet_from_run_c=dict(period=m.get("transit_per"), epoch_btjd=m.get("transit_epo"),
                                             duration_days=m.get("transit_dur"))),
        sectors_attempted=SECTORS, sectors_fitted=[int(s) for s in good_sectors],
        leo=dict(offset_mean_arcsec=m.get("offset_mean"), offset_qual_arcsec=m.get("offset_qual"),
                 off_target_flag=None if off_flag is None else bool(off_flag), threshold_arcsec=th._default_thresholds["offset"]),
        per_sector=rows, result=result, package_log_tail=log.getvalue()[-4000:], seconds=round(time.time() - t_start, 1))
    OUT.with_suffix(".json").write_text(json.dumps(out, indent=1, default=float))
    if rows:
        fig, axes = plt.subplots(1, 2, figsize=(11, 5.2))
        for ax, lim in zip(axes, (160, 30)):
            for r, cloud in zip(rows, clouds):
                ax.plot(cloud[:, 0], cloud[:, 1], ".", ms=1, alpha=0.25)
                ax.plot(r["offset_east"], r["offset_north"], "o", ms=5, label=f"S{r['sector']} (q {r['quality']:.2f})")
            ellipse(ax, mu, S, D95, color="k", lw=1.2, label="combined, 95%")
            ellipse(ax, mu, S, D997, color="k", lw=0.8, ls="--", label="combined, 99.73%")
            ax.plot(0, 0, "*", ms=14, mfc="none", mec="#c0392b", mew=1.5, label="target")
            for n in nb:
                ax.plot(n["east"], n["north"], "o", ms=9, mfc="none", mec="0.3")
            ax.set_xlim(lim, -lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
            ax.set_xlabel("offset east (arcsec)"); ax.set_ylabel("offset north (arcsec)")
        axes[0].set_title("Fitted source position per sector; circles: capable Gaia neighbors", fontsize=9, loc="left")
        axes[1].set_title(f"Zoom. Outcome: {result['outcome']}", fontsize=9, loc="left")
        axes[1].legend(fontsize=6.5, frameon=False, loc="upper right")
        fig.tight_layout(); fig.savefig(OUT.with_suffix(".png"), dpi=150)
    print(json.dumps(dict(sectors_fitted=out["sectors_fitted"], leo=out["leo"],
                          result={k: v for k, v in result.items() if k not in ("neighbors", "combined_cov", "check_plain_scatter")}),
                     indent=1, default=float))
    for r in rows:
        print(f"  S{r['sector']}: q {r['quality']:.2f}, offset E {r['offset_east']:+.1f} N {r['offset_north']:+.1f} "
              f"({r['offset_arcsec']:.1f}\"), refit sd {r['refit_sd_east']:.1f}/{r['refit_sd_north']:.1f}\", "
              f"transits {r['transits_used']}, in/out cadences {r['n_in_transit']}/{r['n_out_transit']}")
    shutil.rmtree(tmp, ignore_errors=True)
    print("wrote", OUT.with_suffix(".json").relative_to(ROOT), "; temporary downloads deleted")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
