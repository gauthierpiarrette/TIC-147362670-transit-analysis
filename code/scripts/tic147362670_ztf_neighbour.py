"""ZTF test of the one neighbour that could fake TIC 147362670's dip (2 December 2026).

Why: TESS pixels (21") cannot separate TIC 147362670 from Gaia DR3 2947768237159283072, a G 13.8 star 27.1" away that
would need eclipses of only about 1.3% (the minimum, if all its light fell in the aperture) to produce the 530-ppm dip.
The LEO-Vetter pixel test left it inside the 95% region (results/validation/tic147362670_leo_pixel_2026-12-02.json), and
Gaia DR4 flags it as variable, with its faintest epoch 11 mmag below its mean. ZTF (1" pixels, 2018 onwards) resolves the
pair, so the neighbour's own light curve shows directly whether it dims at the transit times.

Rules, fixed before the data were looked at:
1. Data: ZTF light curves from the IRSA public service (nph_light_curves, the latest public data release, all filters),
   cone of 2" around the neighbour's Gaia DR4 position (104.6792914, -15.9886931; parallax 0.44 mas, so proper motion
   is negligible), read into memory; only points with catflags = 0 and finite magnitudes. Each ZTF object (oid: one
   field, CCD quadrant and filter) is normalised separately: flux = 10^(-0.4 (mag - median mag of that oid)).
   Objects with fewer than 30 good points are dropped. Times: the service's hjd column, + 0.0008 d (TDB - UTC), minus
   2457000 = BTJD; the remaining difference from BJD_TDB is a few seconds.
2. Ephemeris: the converged stage, seed 7 (results/converged_bright_cloud/seed7/TIC147362670.json fit_prior medians:
   P = 9.2530746 d, T0 = 2217.877134 BTJD, T14 = 3.6185 h). The ephemeris uncertainty at each point's epoch
   (sigma_T0 and sigma_P combined, from the posterior half-widths) is reported.
3. Windows: in eclipse = |time from predicted mid-transit| < 0.35 T14 (the flat part of the dip, allowing for the
   timing uncertainty); out of eclipse = |time from mid-transit| > 1.0 T14.
4. Depth per filter and combined: depth = 1 - (weighted mean of in-eclipse flux) / (weighted mean of out-of-eclipse
   flux), weights 1/err^2, where err = magerr x 0.921 x f, each oid's errors scaled up (never down) so that its
   out-of-eclipse points have a reduced chi-square of 1 about their weighted mean. Formal error from the weights.
5. Empirical error (calibration on the same data): the same measurement at 200 control phases spread evenly over the
   orbit, skipping |phase| < 2 T14/P and |phase - 0.5| < 2 T14/P; error = max(formal error, robust standard deviation
   of the control depths, 1.4826 MAD). Control depths use the same in/out window definitions relative to the shifted
   epoch.
6. Reading, with d = combined depth and s = its error from rule 5, and D = 0.013:
   - "excluded as the source": d + 3 s < D (no eclipse as deep as the minimum needed);
   - "consistent with being the source": |d - D| < 2 s and d > 3 s;
   - "inconclusive": any other case.
   D = 0.013 is the TESS-band minimum. A real eclipse could be shallower in ZTF's bluer bands if the eclipsed star is
   red, so the 3-sigma upper limit is also reported per filter and the result is reread at D/2.
7. Also reported: the depth at phase 0.5 (a possible secondary eclipse of an eccentric or twin binary would also show
   at phase 0 with the TESS period if the true period is 2P), the number of in-eclipse points and distinct nights, and a
   figure of the phase-folded light curve.
8. Nothing is changed after seeing the result; further runs are labelled exploratory.

Access path changed before any data were analysed (2 December 2026, 19:05 CET): the service's cone search gave no
response within 60 s (also for unrelated positions), while look-ups by object ID answered in seconds. The ZTF objects
within 2" are therefore found in IRSA's TAP table ztf_objects_dr24 (the same cone) and their light curves fetched from
nph_light_curves by ID. The selection, all ZTF objects within 2", is unchanged.

Output: results/validation/tic147362670_ztf_neighbour_2026-12-02.json and .png. Light curves are not saved.
Run from the project root: .venv/bin/python scripts/tic147362670_ztf_neighbour.py
"""
from __future__ import annotations

import hashlib
import io
import json
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import requests  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/validation/tic147362670_ztf_neighbour_2026-12-02"
NB_ID, RA, DEC = 2947768237159283072, 104.6792914282, -15.9886931317
URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
UA = {"User-Agent": "generic-archive-client/1.0"}
D_NEEDED = 0.013
IN_FRAC, OUT_FRAC, N_CONTROL = 0.35, 1.0, 200


TAP = "https://irsa.ipac.caltech.edu/TAP/sync"


def _get(url, params, method="get"):
    last = None
    for k in range(4):
        try:
            r = (requests.get if method == "get" else requests.post)(url, params=params if method == "get" else None,
                                                                     data=params if method == "post" else None,
                                                                     headers=UA, timeout=120)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                return r
            last = f"HTTP {r.status_code}: {r.text[:200]}"
        except requests.RequestException as exc:
            last = repr(exc)[:200]
        time.sleep(20 * (k + 1))
    raise RuntimeError(f"IRSA request failed: {last}")


def fetch():
    adql = ("SELECT oid, ra, dec, field, ccdid, qid, filtercode, ngoodobs FROM ztf_objects_dr24 WHERE "
            f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, {2.0 / 3600.0}))=1")
    objs = pd.read_csv(io.StringIO(_get(TAP, {"QUERY": adql, "FORMAT": "csv"}, "post").text))
    parts, urls = [], []
    for oid in objs["oid"]:
        r = _get(URL, {"ID": str(int(oid)), "BAD_CATFLAGS_MASK": "32768", "FORMAT": "csv"})
        parts.append(pd.read_csv(io.StringIO(r.text)))
        urls.append(r.url)
    return pd.concat(parts, ignore_index=True), dict(tap_query=adql, objects=json.loads(objs.to_json(orient="records")),
                                                     light_curve_urls=urls)


def prepare(df):
    df = df[(df["catflags"] == 0) & np.isfinite(df["mag"]) & np.isfinite(df["magerr"])].copy()
    df["btjd"] = df["hjd"] + 0.0008 - 2457000.0
    parts, info = [], []
    for oid, g in df.groupby("oid"):
        if len(g) < 30:
            continue
        g = g.copy()
        g["f"] = 10 ** (-0.4 * (g["mag"] - g["mag"].median()))
        g["e"] = 0.921 * g["magerr"] * g["f"]
        parts.append(g)
        info.append(dict(oid=int(oid), filter=str(g["filtercode"].iloc[0]), field=int(g["field"].iloc[0]),
                         n=int(len(g)), median_mag=float(g["mag"].median())))
    return pd.concat(parts), info


def scale_errors(d, P, T0, T14):
    dt = time_from_transit(d["btjd"].to_numpy(), P, T0)
    out = np.abs(dt) > OUT_FRAC * T14
    scales = {}
    for oid in d["oid"].unique():
        m = (d["oid"] == oid).to_numpy() & out
        f, e = d["f"].to_numpy()[m], d["e"].to_numpy()[m]
        w = 1 / e**2
        mu = np.sum(w * f) / np.sum(w)
        chi2r = np.sum(((f - mu) / e) ** 2) / max(len(f) - 1, 1)
        s = max(1.0, float(np.sqrt(chi2r)))
        scales[int(oid)] = s
        d.loc[d["oid"] == oid, "e"] *= s
    return d, scales


def time_from_transit(t, P, T0, shift=0.0):
    return (t - T0 - shift * P + 0.5 * P) % P - 0.5 * P


def depth(d, P, T0, T14, shift=0.0):
    t, f, e = d["btjd"].to_numpy(), d["f"].to_numpy(), d["e"].to_numpy()
    dt = time_from_transit(t, P, T0, shift)
    inn = np.abs(dt) < IN_FRAC * T14
    out = np.abs(dt) > OUT_FRAC * T14
    if inn.sum() == 0:
        return None
    w = 1 / e**2
    mi, mo = np.sum(w[inn] * f[inn]) / np.sum(w[inn]), np.sum(w[out] * f[out]) / np.sum(w[out])
    ei, eo = 1 / np.sqrt(np.sum(w[inn])), 1 / np.sqrt(np.sum(w[out]))
    dep = 1 - mi / mo
    err = np.hypot(ei / mo, mi * eo / mo**2)
    nights = len(np.unique(np.floor(t[inn] + 0.5)))
    return dict(depth=float(dep), formal_err=float(err), n_in=int(inn.sum()), n_out=int(out.sum()), nights=int(nights))


def calibrated(d, P, T0, T14):
    real = depth(d, P, T0, T14)
    if real is None:
        return None
    gap = 2 * T14 / P
    phases = [p for p in np.linspace(0, 1, N_CONTROL + 40, endpoint=False)
              if min(p, 1 - p) > gap and abs(p - 0.5) > gap][:N_CONTROL]
    ctrl = [depth(d, P, T0, T14, shift=p) for p in phases]
    cd = np.array([c["depth"] for c in ctrl if c is not None])
    robust = float(1.4826 * np.median(np.abs(cd - np.median(cd)))) if len(cd) > 10 else np.nan
    err = float(max(real["formal_err"], robust)) if np.isfinite(robust) else real["formal_err"]
    real.update(control_n=int(len(cd)), control_median=float(np.median(cd)) if len(cd) else None,
                control_robust_sd=robust, err=err)
    return real


def reading(r, D):
    d, s = r["depth"], r["err"]
    if d + 3 * s < D:
        return "excluded as the source"
    if abs(d - D) < 2 * s and d > 3 * s:
        return "consistent with being the source"
    return "inconclusive"


def main():
    t_start = time.time()
    fp = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())["fit_prior"]
    P, T0, T14 = fp["period"]["median"], fp["t0"]["median"], fp["t14_hours"]["median"] / 24.0
    sP = 0.5 * (fp["period"]["minus"] + fp["period"]["plus"])
    sT0 = 0.5 * (fp["t0"]["minus"] + fp["t0"]["plus"])
    raw, url = fetch()
    d, oids = prepare(raw)
    d, scales = scale_errors(d, P, T0, T14)
    res = {}
    for band in sorted(d["filtercode"].unique()):
        r = calibrated(d[d["filtercode"] == band], P, T0, T14)
        if r is not None:
            r["upper_3sigma"] = r["depth"] + 3 * r["err"]
            res[band] = r
    comb = calibrated(d, P, T0, T14)
    comb["upper_3sigma"] = comb["depth"] + 3 * comb["err"]
    comb["reading_at_D"] = reading(comb, D_NEEDED)
    comb["reading_at_D_half"] = reading(comb, D_NEEDED / 2)
    sec = depth(d, P, T0, T14, shift=0.5)
    t = d["btjd"].to_numpy()
    dt = time_from_transit(t, P, T0)
    inn = np.abs(dt) < IN_FRAC * T14
    n_ep = np.round((t[inn] - T0) / P)
    in_points = [dict(btjd=float(a), filter=str(b), flux=float(c), err=float(e_), dt_hours=float(x * 24),
                      ephemeris_sigma_hours=float(24 * np.hypot(sT0, n * sP)))
                 for a, b, c, e_, x, n in zip(t[inn], d["filtercode"].to_numpy()[inn], d["f"].to_numpy()[inn],
                                              d["e"].to_numpy()[inn], dt[inn], n_ep)]
    out = dict(tic=147362670, neighbour_gaia_dr3=NB_ID, position=dict(ra=RA, dec=DEC, epoch=2017.5),
               created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               script=str(Path(__file__).relative_to(ROOT)),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               service=url, client=UA["User-Agent"],
               ephemeris=dict(period=P, t0_btjd=T0, t14_hours=T14 * 24, sigma_period=sP, sigma_t0=sT0),
               n_rows_returned=int(len(raw)), n_good=int(len(d)), objects=oids, error_scales=scales,
               time_span_btjd=[float(t.min()), float(t.max())], per_filter=res, combined=comb, phase_0p5=sec,
               in_eclipse_points=in_points, needed_depth=D_NEEDED, seconds=round(time.time() - t_start, 1))
    OUT.with_suffix(".json").write_text(json.dumps(out, indent=1, default=float))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    colors = {"zg": "#2e7d32", "zr": "#c62828", "zi": "#6a1b9a"}
    for band, g in d.groupby("filtercode"):
        x = time_from_transit(g["btjd"].to_numpy(), P, T0) * 24
        ax[0].errorbar(x, g["f"], g["e"], fmt=".", ms=2, lw=0.3, alpha=0.4, color=colors.get(band, "k"), label=band)
        ax[1].errorbar(x, g["f"], g["e"], fmt=".", ms=3, lw=0.4, alpha=0.7, color=colors.get(band, "k"))
    for a in ax:
        a.axvspan(-IN_FRAC * T14 * 24, IN_FRAC * T14 * 24, color="0.85", zorder=0)
        a.axhline(1 - D_NEEDED, color="#c0392b", ls="--", lw=0.8)
        a.set_xlabel("hours from predicted mid-transit"); a.set_ylabel("relative flux")
    ax[0].set_title(f"Gaia DR3 {NB_ID} (G 13.8, 27\") in ZTF, folded on P = {P:.5f} d", fontsize=9, loc="left")
    ax[0].legend(fontsize=7, frameon=False)
    ax[1].set_xlim(-3 * T14 * 24, 3 * T14 * 24)
    ax[1].set_title(f"Zoom; shaded: in-eclipse window; dashed: 1.3% eclipse. Reading: {comb['reading_at_D']}",
                    fontsize=9, loc="left")
    lo = np.nanpercentile(d["f"], 0.5)
    for a in ax:
        a.set_ylim(min(lo, 1 - 2 * D_NEEDED), np.nanpercentile(d["f"], 99.5))
    fig.tight_layout(); fig.savefig(OUT.with_suffix(".png"), dpi=150)
    print(json.dumps(dict(n_good=len(d), objects=oids, per_filter=res, combined=comb, phase_0p5=sec), indent=1, default=float))


if __name__ == "__main__":
    main()
