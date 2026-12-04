"""First look at a candidate's public TESS light curves at a fixed ephemeris (step 2 of the vet-candidate skill).

    .venv/bin/python .claude/skills/vet-candidate/scripts/first_look.py --tic <TIC>
    .venv/bin/python .claude/skills/vet-candidate/scripts/first_look.py --tic 116156680 --record results/sgc/stress/TIC116156680.json

Generalized on 1 December 2026 from an earlier single-target script, which a helper agent wrote that day.

POST HOC by nature. It describes a signal already found; none of its checks has a pre-set pass/fail threshold. Write
down a rule before you read a number if the number will be used for a decision.

The package (src/newstars) is used unchanged, with two in-process substitutions:
- QLP files of sectors 74-79 are read under their v02 names (the official QLP timing correction);
- downloads use a generic client name.
Light curves are held in memory only. It writes <out>.json and <out>.png and refuses to overwrite. The default <out> is
results/validation/tic<TIC>_first_look_<YYYY-MM-DD>.

Inputs:
- The pipeline's record of the candidate: a stress-test or converged-stage JSON. By default the newest of
  results/converged*/seed7/TIC<TIC>.json, then results/*/stress/TIC<TIC>.json.
  - The ephemeris is held fixed at fit_prior.best, and the box width is the fitted T14 (median).
  - The trend mask is 2.4 x the search duration, as transitfit.masked_curve does.
  - The searched sectors are record["sectors"]. Every other QLP sector found at MAST is labeled "new" in the output, meaning absent
    from this record only. This does not prove that the data were previously unseen.
- Stellar mass and radius: from the record, with errors from the TIC row at MAST (10% and 5% if missing), and Gaia
  FLAME values when the record has them.

Checks:
- depth by sector and by calendar year, and searched against new sectors;
- QLP masked, and QLP's own detrended flux without the mask (the measurement of scripts/new_sectors_*.py);
- odd/even depths, and epochs split three ways (the 3P alias);
- box depth at every orbital phase: a secondary eclipse at 0.5 or elsewhere, and the P/2 and P/3 aliases; boxes of T14
  and 2 x T14;
- depth in QLP's small, default and large apertures;
- selected SPOC short-cadence and TESS-SPOC FFI PDCSAP, with the same masked one-day running median;
- the transit duration expected for the catalog star, and the impact parameter it implies;
- a variability-period screen from undetrended flux, not a rotation-period identification.
Box depths are inverse-variance weighted means. Errors are the rms of the same measurement at 200 random control
phases away from the transit. These are descriptive scatter estimates, not calibrated detection significances.
The detrending mask and event coverage differ between primary and control phases; odd/even and secondary statistics
are screening results, and phase-scan maxima have no look-elsewhere correction. QLP and SPOC rows of one sector
come from the same photons: compare them, never combine them.
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import io
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter

# Allow execution from the project root without requiring an editable installation.
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "src"))
from archive_io import json_safe, mast_rows

from newstars import lightcurve  # noqa: E402
from newstars.lightcurve import prepare  # noqa: E402
from newstars.pipeline import load_raw  # noqa: E402

V02 = set(range(74, 80))
UA = "generic-archive-client/1.0"
MAST = "https://mast.stsci.edu/api/v0"
N_CONTROL = 200

lightcurve.USER_AGENT = UA                     # generic client name for the package's own downloads
_base_uri = lightcurve.qlp_uri


def _qlp_uri_v02(tic: int, sector: int) -> str:
    uri = _base_uri(tic, sector)
    return uri.replace("_tess_v01_llc", "_tess_v02_llc") if int(sector) in V02 else uri


lightcurve.qlp_uri = _qlp_uri_v02

# set in main(): the target and the fixed ephemeris
TIC = P = T0 = DUR = None
MASK = RNG_SHIFTS = REC = None
SEARCHED: set = set()


def box(t, f, e, dur=None, shift=0.0, mod=None):
    """1 - weighted mean flux (weights 1/e^2) of the points within dur/2 of the (shifted) transit times;
    mod=(k, m) keeps epochs n % m == k."""
    dur = DUR if dur is None else dur
    x = t - T0 - shift
    n = np.floor(x / P + 0.5)
    inside = (np.abs(x - n * P) < 0.5 * dur) & np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
    if mod is not None:
        inside &= (n % mod[1]) == mod[0]
    if inside.sum() < 5:
        return np.nan, 0
    w = 1.0 / e[inside] ** 2
    return 1.0 - float((w * f[inside]).sum() / w.sum()), int(inside.sum())


def measure(t, f, e, dur=None, shift=0.0, mod=None) -> dict:
    d, n = box(t, f, e, dur, shift, mod)
    width = max(DUR, DUR if dur is None else dur)
    shifts = [s for s in RNG_SHIFTS if min(s % P, P - s % P) >= 1.5 * width]
    ctrl = np.array([box(t, f, e, dur, s, mod)[0] for s in shifts])
    ctrl = ctrl[np.isfinite(ctrl)]
    err = float(np.std(ctrl)) if len(ctrl) > 20 else np.nan
    x = t - T0 - shift
    epochs = np.floor(x / P + 0.5)
    valid = (np.abs(x - epochs * P) < 0.5 * (DUR if dur is None else dur))
    valid &= np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
    if mod is not None:
        valid &= (epochs % mod[1]) == mod[0]
    return dict(n_events=int(len(np.unique(epochs[valid]))), n_controls=len(ctrl), depth_ppm=1e6 * d, err_ppm=1e6 * err, snr=d / err if err else np.nan, n_points=n,
                control_mean_ppm=1e6 * float(np.mean(ctrl)) if len(ctrl) else np.nan)


def weighted(rows: list[dict]) -> dict:
    ok = [r for r in rows if np.isfinite(r.get("depth_ppm", np.nan)) and np.isfinite(r.get("err_ppm", np.nan)) and r.get("err_ppm", 0) > 0]
    if not ok:
        return {}
    w = np.array([1 / r["err_ppm"] ** 2 for r in ok])
    d = np.array([r["depth_ppm"] for r in ok])
    mean, err = float((w * d).sum() / w.sum()), float(1 / np.sqrt(w.sum()))
    chi2 = float((((d - mean) ** 2) * w).sum())
    from scipy.stats import chi2 as c2
    return dict(depth_ppm=mean, err_ppm=err, n=len(ok), chi2=chi2, dof=len(ok) - 1,
                p_consistent=float(c2.sf(chi2, len(ok) - 1)) if len(ok) > 1 else None)


def mast_call(service: str, params: dict) -> list[dict]:
    return mast_rows(requests, service, params, headers={"User-Agent": UA})


def qlp_sectors() -> list[int]:
    obs = mast_call("Mast.Caom.Filtered", {"columns": "provenance_name,sequence_number",
                                           "filters": [{"paramName": "target_name", "values": [str(TIC)]},
                                                       {"paramName": "provenance_name", "values": ["QLP"]}]})
    return sorted({int(o["sequence_number"]) for o in obs})


def tic_errors() -> dict:
    rows = mast_call("Mast.Catalogs.Filtered.Tic", {"columns": "*", "filters": [{"paramName": "ID", "values": [str(TIC)]}]})
    return rows[0] if rows else {}


def spoc_curves() -> list[dict]:
    """Select one cadence/product per provenance and sector, preferring 120-second SPOC."""
    out = []
    obs = mast_call("Mast.Caom.Filtered", {"columns": "obsid,provenance_name,sequence_number,t_exptime",
                                           "filters": [{"paramName": "target_name", "values": [str(TIC)]},
                                                       {"paramName": "provenance_name", "values": ["SPOC", "TESS-SPOC"]}]})
    selected = {}
    for o in obs:
        key = (int(o["sequence_number"]), o["provenance_name"])
        priority = (float(o["t_exptime"]) != 120, float(o["t_exptime"]))
        previous = selected.get(key)
        if previous is None or priority < (float(previous["t_exptime"]) != 120, float(previous["t_exptime"])):
            selected[key] = o
        elif float(o["t_exptime"]) == float(previous["t_exptime"]) and o["obsid"] != previous["obsid"]:
            raise RuntimeError(f"Multiple {key} observations at the same cadence; select a product explicitly")
    seen_uris = set()
    for key in sorted(selected):
        o = selected[key]
        product_count = 0
        for p in mast_call("Mast.Caom.Products", {"obsid": o["obsid"]}):
            if not str(p.get("productFilename", "")).endswith("_lc.fits"):
                continue
            if p["dataURI"] in seen_uris:
                continue
            seen_uris.add(p["dataURI"])
            product_count += 1
            if product_count > 1:
                raise RuntimeError(f"Multiple light-curve products for {key}; select one explicitly to avoid double counting")
            response = requests.get(f"{MAST}.1/Download/file", params={"uri": p["dataURI"]}, headers={"User-Agent": UA},
                                    timeout=300)
            response.raise_for_status()
            content = response.content
            with fits.open(io.BytesIO(content), memmap=False) as h:
                file_tic = h[0].header.get("TICID", h[1].header.get("TICID"))
                file_sector = h[0].header.get("SECTOR", h[1].header.get("SECTOR"))
                if file_tic is None or int(file_tic) != TIC or file_sector is None or int(file_sector) != key[0]:
                    raise RuntimeError(f"Unexpected target or sector in {p['dataURI']}")
                d = h[1].data
                t, f, sap, q = (np.array(d[k], float) for k in ("TIME", "PDCSAP_FLUX", "SAP_FLUX", "QUALITY"))
                hdr = h[1].header
                meta = {k: hdr.get(k) for k in ("CROWDSAP", "FLFRCSAP", "PDC_TOT", "PDC_COR", "PDC_VAR", "PDC_NOI", "PDC_EPT")}
                meta["product_uri"] = p["dataURI"]
                meta["cadence_seconds"] = float(o["t_exptime"])
                meta["selection_note"] = "One cadence per provenance/sector, preferring 120 s when present"
                meta["aperture_pixels"] = int(((np.array(h[2].data, dtype=np.int64) & 2) > 0).sum()) if len(h) > 2 else None
            del content
            ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
            if ok.sum() < 100:
                continue
            out.append(dict(source=f"{o['provenance_name']} ({float(o['t_exptime']):.0f} s)", sector=int(o["sequence_number"]),
                            t=t[ok], f=f[ok] / np.nanmedian(f[ok]), sap=sap[ok] / np.nanmedian(sap[ok]), meta=meta,
                            frac_quality_ok=float(ok.sum() / max(np.isfinite(t).sum(), 1))))
    return out


def detrend_masked(t, f):
    """One-day running median per orbit with the transits hidden; half a day dropped at each orbit end."""
    cad = float(np.median(np.diff(t)))
    size = int(round(1.0 / cad)) | 1
    x = t - T0
    in_tr = np.abs(x - np.floor(x / P + 0.5) * P) < 0.5 * MASK[2]
    trend = np.full_like(f, np.nan)
    keep = np.zeros(len(t), bool)
    for seg in np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > 0.5) + 1):
        if len(seg) < 50:
            continue
        v = np.where(in_tr[seg], np.nan, f[seg])
        good = np.isfinite(v)
        if good.sum() < 10:
            continue
        v[~good] = np.interp(np.flatnonzero(~good), np.flatnonzero(good), v[good])
        trend[seg] = median_filter(v, size=size, mode="nearest")
        ts = t[seg]
        keep[seg] = (ts - ts[0] >= 0.5) & (ts[-1] - ts >= 0.5)
    fd = f / trend
    keep &= np.isfinite(fd)
    resid = fd[keep] - 1
    sig = 1.4826 * np.median(np.abs(resid - np.median(resid)))
    keep &= ~((fd - 1) > 4 * sig)                 # upward outliers (flares), as prepare() clips
    return t[keep], fd[keep], float(sig)


def binned_rms(t, f, minutes=60.0):
    if not len(t):
        return np.nan
    key = np.floor(t / (minutes / 1440.0)).astype(np.int64)
    _, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
    m = np.bincount(inv, weights=f) / cnt
    good = cnt >= 0.6 * cnt.max()
    return float(1e6 * 1.4826 * np.median(np.abs(m[good] - np.median(m[good]))))


def rotation(t, f) -> dict:
    """Lomb-Scargle peak of undetrended flux between 0.3 and 13 days, and the 5-95 percentile spread."""
    ok = np.isfinite(f) & np.isfinite(t)
    t, f = t[ok], f[ok]
    if len(t) < 5 or np.ptp(t) <= 0 or np.std(f) == 0:
        return dict(period_d=np.nan, power=np.nan, spread_5_95_ppm=np.nan)
    freq = np.linspace(1 / 13.0, 1 / 0.3, 4000)
    power = LombScargle(t, f).power(freq, method="fast")
    k = int(np.argmax(power))
    return dict(period_d=float(1 / freq[k]), power=float(power[k]),
                spread_5_95_ppm=float(1e6 * (np.percentile(f, 95) - np.percentile(f, 5))))


def duration_check(tic_row: dict) -> dict:
    """Circular-orbit duration screen; incompatible geometry is reported, not clipped to b=0."""
    G, MSUN, RSUN = 6.674e-11, 1.989e30, 6.957e8
    rng = np.random.default_rng(3)
    k = REC["fit_prior"]["k"]["median"]
    star = REC["star"]
    m, r = float(star["mass"]), float(star["rad"])

    def err(key, value, frac):
        try:
            e = float(tic_row.get(key))
            return e if np.isfinite(e) and e > 0 else frac * value
        except (TypeError, ValueError):
            return frac * value

    if not all(np.isfinite(v) and v > 0 for v in (m, r, k)):
        raise ValueError("Duration screen needs finite positive stellar mass, radius and radius ratio")
    out = {"assumptions": "Circular orbit, catalog stellar parameters, fixed fitted radius ratio; not a binary exclusion",
           "catalog_errors_from": "TIC e_mass/e_rad where finite and positive; otherwise assumed 10% mass, 5% radius"}
    sets = {"TIC": (m, err("e_mass", m, 0.10), r, err("e_rad", r, 0.05))}
    gaia = star.get("gaia") or {}
    gaia_keys = ("mass_flame", "mass_flame_upper", "mass_flame_lower", "radius_flame", "radius_flame_upper", "radius_flame_lower")
    if all(isinstance(gaia.get(key), (int, float)) and np.isfinite(gaia[key]) and gaia[key] > 0 for key in gaia_keys):
        sets["Gaia FLAME"] = (gaia["mass_flame"], 0.5 * (gaia["mass_flame_upper"] - gaia["mass_flame_lower"]),
                              gaia["radius_flame"], 0.5 * (gaia["radius_flame_upper"] - gaia["radius_flame_lower"]))
    t14_free = REC["fit_free"]["t14_hours"]["median"]
    for name, (mm0, me, rr0, re_) in sets.items():
        mm, rr = rng.normal(mm0, me, 20000), rng.normal(rr0, re_, 20000)
        positive = (mm > 0) & (rr > 0)
        a_rs = (G * mm[positive] * MSUN * (P * 86400) ** 2 / (4 * np.pi ** 2)) ** (1 / 3) / (rr[positive] * RSUN)
        physical = a_rs > 1 + k
        if not physical.any():
            out[name] = dict(error="No sampled exterior circular-orbit geometry")
            continue
        t14max = P / np.pi * np.arcsin((1 + k) / a_rs[physical]) * 24
        a_med = float(np.median(a_rs[physical]))
        phi = np.pi * t14_free / 24 / P
        b2 = ((1 + k) ** 2 - a_med**2 * np.sin(phi)**2) / np.cos(phi)**2
        compatible = 0 < t14_free < P * 12 and 0 <= b2 < (1 + k)**2
        b = float(np.sqrt(b2)) if compatible else None
        out[name] = dict(mass=mm0, mass_err=me, radius=rr0, radius_err=re_, a_over_rstar=a_med,
                         t14_central_hours=float(np.median(t14max)),
                         t14_central_hours_16_84=[float(np.percentile(t14max, 16)), float(np.percentile(t14max, 84))],
                         t14_fit_free_hours=t14_free, implied_b=b,
                         circular_geometry_compatible_at_median=bool(compatible),
                         physical_draw_fraction=float(physical.sum() / 20000))
    out["fit_free_density_solar"] = REC["fit_free"].get("rho")
    out["catalog_density_solar"] = star.get("rho_reference")
    out["fit_free_density_tension_sigma"] = REC["fit_free"].get("rho_tension_sigma")
    return out


def find_record(tic: int) -> Path:
    paths = sorted(glob.glob(f"results/converged*/seed7/TIC{tic}.json"), key=os.path.getmtime, reverse=True)
    paths += sorted(glob.glob(f"results/*/stress/TIC{tic}.json"), key=os.path.getmtime, reverse=True)
    if not paths:
        sys.exit(f"no stress or converged record for TIC {tic}; pass --record")
    return Path(paths[0])


def year_of(t_btjd: float) -> int:
    return int(2000.0 + (t_btjd + 2457000.0 - 2451545.0) / 365.25)


def main() -> None:
    global TIC, P, T0, DUR, MASK, RNG_SHIFTS, REC, SEARCHED
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tic", type=int, required=True)
    ap.add_argument("--record", type=Path, default=None, help="stress or converged record JSON (default: found under results/)")
    ap.add_argument("--sectors", default=None, help="comma-separated QLP sectors to read (default: every QLP sector at MAST)")
    ap.add_argument("--out", default=None, help="output path without extension")
    ap.add_argument("--no-spoc", action="store_true", help="skip the SPOC and TESS-SPOC downloads")
    args = ap.parse_args()

    TIC = args.tic
    rec_path = args.record or find_record(TIC)
    REC = json.loads(Path(rec_path).read_text())
    if TIC <= 0 or int(REC.get("tic", -1)) != TIC:
        ap.error("--tic must be positive and match the selected record's tic")
    best = REC["fit_prior"]["best"]
    P, T0 = float(best["period"]), float(best["t0"])
    DUR = REC["fit_prior"]["t14_hours"]["median"] / 24.0
    MASK = (P, T0, 2.4 * float(REC["search"]["duration"]))
    if not all(np.isfinite(v) for v in (P, T0, DUR, MASK[2])) or not 0 < DUR < P / 6 or not 0 < MASK[2] < P:
        ap.error("Ephemeris/duration must be finite with 0 < T14 < P/6 and 0 < trend mask < P")
    RNG_SHIFTS = np.random.default_rng(1).uniform(1.5 * DUR, P - 1.5 * DUR, N_CONTROL)
    SEARCHED = {int(s) for s in REC.get("sectors", [])}
    out = Path(args.out or f"results/validation/tic{TIC}_first_look_{time.strftime('%Y-%m-%d')}")
    js, png = out.with_suffix(".json"), out.with_suffix(".png")
    if js.exists() or png.exists():
        sys.exit(f"{js} or {png} exists; choose another --out (results are never overwritten)")
    # MAST's listing can lag behind the files (it missed QLP sector 105 of TIC 116156680), so the searched sectors are
    # always included; load_raw records any that fail to download.
    sectors = [int(s) for s in args.sectors.split(",")] if args.sectors else sorted(set(qlp_sectors()) | SEARCHED)
    if not sectors or any(s <= 0 for s in sectors):
        ap.error("Sectors must be positive integers")
    sectors = sorted(set(sectors))
    print(f"TIC {TIC}: P {P:.6f} d, T0 {T0:.5f}, T14 {DUR * 24:.2f} h (record {rec_path}); QLP sectors {sectors}; "
          f"searched {sorted(SEARCHED)}", flush=True)

    start = time.time()
    res: dict = dict(tic=TIC, post_hoc=True, run_utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()),
                     script=".claude/skills/vet-candidate/scripts/first_look.py",
                     ephemeris=dict(period=P, t0_btjd=T0, t14_hours=DUR * 24, source=f"{rec_path} fit_prior best",
                                    period_err=REC["fit_prior"].get("period"), t0_err=REC["fit_prior"].get("t0")),
                     searched_sectors=sorted(SEARCHED), n_control=N_CONTROL,
                     script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                     archive_io_sha256=hashlib.sha256(Path(__file__).with_name("archive_io.py").read_bytes()).hexdigest(),
                     record_sha256=hashlib.sha256(Path(rec_path).read_bytes()).hexdigest(),
                     screening_note="Descriptive fixed-ephemeris screen only. Control scatter is not a calibrated significance; "
                                    "primary/control detrending and event coverage differ. All decisions require further vetting.",
                     new_sector_definition="Absent from the supplied record; not necessarily previously unseen")
    raws, failures = load_raw(TIC, sectors)
    res["qlp_sectors_read"] = sorted(r["sector"] for r in raws)
    res["qlp_download_failures"] = failures
    if not raws:
        sys.exit("no QLP light curve could be read")
    lc = prepare(raws, window_days=1.0, transit_mask=MASK)
    lc_plain = prepare(raws, window_days=1.0)
    years = {}
    for r in raws:
        good = r["q"] == 0
        years.setdefault(year_of(float(np.nanmedian(r["t"][good]))), set()).add(int(r["sector"]))
    rot = {f"QLP S{r['sector']}": rotation(r["t"][(r["q"] == 0)], r["fraw"][(r["q"] == 0)] / np.nanmedian(r["fraw"][(r["q"] == 0)]))
           for r in raws}
    del raws
    new = lambda s: int(s) not in SEARCHED  # noqa: E731

    # 1. depth by sector, by year, all; QLP masked (and QLP's own detrended flux, unmasked, for comparison)
    qlp_rows, plain_rows = [], []
    for s in lc.sectors:
        m = lc.sector == s
        qlp_rows.append(dict(source="QLP", sector=int(s), new=new(s), **measure(lc.t[m], lc.f[m], lc.e[m]),
                             point_rms_ppm=float(1e6 * np.median(lc.e[m])), rms_1h_ppm=binned_rms(lc.t[m], lc.f[m])))
    for s in lc_plain.sectors:
        m = lc_plain.sector == s
        plain_rows.append(dict(source="QLP unmasked", sector=int(s), new=new(s),
                               **measure(lc_plain.t[m], lc_plain.f[m], lc_plain.e[m]),
                               rms_1h_ppm=binned_rms(lc_plain.t[m], lc_plain.f[m])))
    res["qlp_by_sector"] = qlp_rows
    res["qlp_sector_consistency"] = weighted(qlp_rows)
    res["qlp_searched_sectors_by_sector"] = weighted([r for r in qlp_rows if not r["new"]])
    res["qlp_new_sectors_by_sector"] = weighted([r for r in qlp_rows if r["new"]])
    res["qlp_unmasked_by_sector"] = plain_rows
    res["qlp_unmasked_searched_sectors"] = weighted([r for r in plain_rows if not r["new"]])
    res["qlp_unmasked_new_sectors"] = weighted([r for r in plain_rows if r["new"]])
    res["qlp_unmasked_all"] = weighted(plain_rows)
    res["qlp_by_year"] = {f"{y} (S{', S'.join(str(s) for s in sorted(v))})":
                          measure(lc.t[np.isin(lc.sector, list(v))], lc.f[np.isin(lc.sector, list(v))], lc.e[np.isin(lc.sector, list(v))])
                          for y, v in sorted(years.items())}
    res["qlp_all"] = measure(lc.t, lc.f, lc.e)
    srch = np.isin(lc.sector, list(SEARCHED))
    res["qlp_searched_sectors_only"] = measure(lc.t[srch], lc.f[srch], lc.e[srch]) if srch.any() else {}

    # 2. odd/even and three-way split
    res["odd_even"] = {"even epochs": measure(lc.t, lc.f, lc.e, mod=(0, 2)), "odd epochs": measure(lc.t, lc.f, lc.e, mod=(1, 2))}
    res["odd_even"]["note"] = "Screen only: quadrature errors ignore covariance; compare event sets and all-data vs sensitivity analyses"
    a, b = res["odd_even"]["even epochs"], res["odd_even"]["odd epochs"]
    res["odd_even"]["difference_sigma"] = (a["depth_ppm"] - b["depth_ppm"]) / np.hypot(a["err_ppm"], b["err_ppm"])
    res["epochs_mod_3"] = {f"n % 3 == {k}": measure(lc.t, lc.f, lc.e, mod=(k, 3)) for k in range(3)}
    res["epochs_mod_3_consistency"] = weighted(list(res["epochs_mod_3"].values()))

    # 3. phase scan for a secondary eclipse and alias positions
    res["at_phase"] = {f"{ph:.3f}": measure(lc.t, lc.f, lc.e, shift=ph * P) for ph in (0.5, 1 / 3, 2 / 3)}
    res["at_phase_0.5_box_2xT14"] = measure(lc.t, lc.f, lc.e, dur=2 * DUR, shift=0.5 * P)
    scans = {}
    for label, dur in (("T14", DUR), ("2xT14", 2 * DUR)):
        phases = np.arange(0.0, 1.0, (DUR / 4) / P)
        depth = np.array([box(lc.t, lc.f, lc.e, dur, ph * P)[0] for ph in phases]) * 1e6
        away = np.abs(((phases + 0.5) % 1.0) - 0.5) * P > 1.5 * max(dur, DUR)
        sd = float(np.nanstd(depth[away]))
        k = int(np.nanargmax(np.where(away, depth, -np.inf)))
        scans[label] = dict(step_phase=float(phases[1]), n_positions=int(away.sum()), n_independent_approx=int(round(P * away.mean() / dur)),
                            scatter_ppm=sd, deepest_away_ppm=float(depth[k]), deepest_away_phase=float(phases[k]),
                            deepest_away_sigma=float(depth[k] / sd), primary_ppm=float(depth[0]), primary_sigma=float(depth[0] / sd),
                            phases=phases.round(4).tolist(), depth_ppm=depth.round(1).tolist())
    res["phase_scan"] = scans
    res["phase_scan_note"] = "Only T14 and 2*T14 widths; local scatter statistics, no trial-corrected false-alarm probability"

    # 4. apertures (QLP's own detrended fluxes, plain filter for all three, so they are treated alike)
    apert = {}
    for name, flux in (("small", lc_plain.fs), ("default", lc_plain.f), ("large", lc_plain.fl)):
        ok = np.isfinite(flux)
        apert[name] = measure(lc_plain.t[ok], flux[ok], lc_plain.e[ok])
    apert["large_minus_small_sigma"] = (apert["large"]["depth_ppm"] - apert["small"]["depth_ppm"]) / np.hypot(apert["large"]["err_ppm"], apert["small"]["err_ppm"])
    apert["note"] = ("The apertures share pixels. This quadrature-error statistic ignores covariance and is a screen, not an exclusion; "
                     "for a real test of where the light comes from use the corrected aperture test "
                     "(scripts/tic116156680_aperture_growth_v2.py)")
    res["qlp_apertures"] = apert

    # 5. SPOC 2-minute and TESS-SPOC, same masked detrending
    spoc_rows = []
    if not args.no_spoc:
        for x in spoc_curves():
            t, fd, sig = detrend_masked(x["t"], x["f"])
            if len(t) < 100:
                continue
            spoc_rows.append(dict(source=x["source"], sector=x["sector"], new=new(x["sector"]),
                                  **measure(t, fd, np.full(len(t), sig)), point_rms_ppm=1e6 * sig,
                                  rms_1h_ppm=binned_rms(t, fd), frac_quality_ok=x["frac_quality_ok"], **x["meta"]))
            rot[f"{x['source']} S{x['sector']} SAP"] = rotation(x["t"], x["sap"])
            rot[f"{x['source']} S{x['sector']} PDCSAP"] = rotation(x["t"], x["f"])
    res["spoc_by_sector"] = spoc_rows
    short_cadence = [r for r in spoc_rows if r["source"].startswith("SPOC")]
    two_min = [r for r in short_cadence if r["cadence_seconds"] == 120]
    res["spoc_selected_short_cadence_all"] = weighted(short_cadence)
    ffi = [r for r in spoc_rows if r["source"].startswith("TESS-SPOC")]
    res["spoc_2min_all"] = weighted(two_min)
    res["tess_spoc_ffi_searched_sectors"] = weighted([r for r in ffi if not r["new"]])
    res["tess_spoc_ffi_new_sectors"] = weighted([r for r in ffi if r["new"]])
    res["tess_spoc_ffi_all"] = weighted(ffi)
    res["note_qlp_vs_spoc"] = "QLP and SPOC rows of one sector come from the same photons, so they are compared, not combined"
    res["rotation"] = rot

    # 6. duration expected for the catalog star
    res["duration"] = duration_check(tic_errors())
    res["minutes"] = round((time.time() - start) / 60, 1)
    js.parent.mkdir(parents=True, exist_ok=True)
    with js.open("x") as handle:
        json.dump(json_safe(res), handle, indent=1, default=float, allow_nan=False)
    plot(lc, res, png)
    for r in qlp_rows + spoc_rows:
        print(f"{r['source']:18s} S{r['sector']:<3d}{' new' if r['new'] else '    '} {r['depth_ppm']:7.0f} +/- {r['err_ppm']:4.0f}"
              f"  rms1h {r['rms_1h_ppm']:5.0f}  n={r['n_points']}")
    for key in ("qlp_all", "qlp_searched_sectors_by_sector", "qlp_new_sectors_by_sector", "qlp_unmasked_new_sectors",
                "spoc_2min_all", "tess_spoc_ffi_new_sectors"):
        v = res[key]
        if v:
            print(f"{key:32s} {v['depth_ppm']:7.0f} +/- {v['err_ppm']:4.0f}")
    oe = res["odd_even"]
    print(f"odd/even: {oe['even epochs']['depth_ppm']:.0f} / {oe['odd epochs']['depth_ppm']:.0f} ppm, "
          f"{oe['difference_sigma']:.1f} sigma apart; phase 0.5: {res['at_phase']['0.500']['depth_ppm']:.0f} +/- "
          f"{res['at_phase']['0.500']['err_ppm']:.0f} ppm; deepest elsewhere {scans['T14']['deepest_away_sigma']:.1f} sigma "
          f"among ~{scans['T14']['n_independent_approx']} positions")
    print("variability-period screen:", {k: round(v["period_d"], 2) for k, v in rot.items()})
    d = res["duration"]["TIC"]
    print("circular-orbit duration screen:", d)
    print("->", js, png, f"({res['minutes']} min)")


def plot(lc, res, png) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    x = lc.t - T0
    ph = (x - np.floor(x / P + 0.5) * P) * 24
    half = max(8.0, 4 * DUR * 24)
    near = np.abs(ph) < half
    edges = np.arange(-half, half + 0.01, max(0.25, DUR * 24 / 8))
    idx = np.digitize(ph[near], edges)
    fb = np.array([lc.f[near][idx == i].mean() if (idx == i).sum() > 3 else np.nan for i in range(1, len(edges))])
    eb = np.array([lc.f[near][idx == i].std() / np.sqrt((idx == i).sum()) if (idx == i).sum() > 3 else np.nan for i in range(1, len(edges))])
    ctr = 0.5 * (edges[1:] + edges[:-1])
    ax[0, 0].errorbar(ctr, (fb - 1) * 1e6, eb * 1e6, fmt="o", ms=3, color="k")
    d = res["qlp_all"]["depth_ppm"]
    ax[0, 0].plot([-12 * DUR, -12 * DUR, 12 * DUR, 12 * DUR], [0, -d, -d, 0], color="tab:red")
    ax[0, 0].axhline(0, color="0.6", lw=0.8)
    ax[0, 0].set(xlabel="hours from mid-transit", ylabel="flux change (ppm)",
                 title=f"QLP, {len(lc.sectors)} sectors (box depth {d:.0f} ± {res['qlp_all']['err_ppm']:.0f} ppm)")
    s = res["phase_scan"]["T14"]
    ax[0, 1].plot(s["phases"], s["depth_ppm"], color="k", lw=0.8)
    for k_ in (1, 3):
        ax[0, 1].axhspan(-k_ * s["scatter_ppm"], k_ * s["scatter_ppm"], color="tab:blue", alpha=0.08)
    for p_ in (1 / 3, 0.5, 2 / 3):
        ax[0, 1].axvline(p_, color="tab:orange", lw=0.8, ls="--")
    ax[0, 1].set(xlabel="orbital phase of the box", ylabel="box depth (ppm)", title="Phase scan (T14); bands 1 and 3 × local scatter")
    style = {"QLP": (-0.2, "o", "k"), "SPOC": (0.0, "s", "tab:blue"), "TESS-SPOC": (0.2, "^", "tab:green")}
    rows = res["qlp_by_sector"] + res["spoc_by_sector"]
    allsec = sorted({r["sector"] for r in rows})
    for r in rows:
        dx, mk, col = style[r["source"].split(" ")[0]]
        ax[1, 0].errorbar(allsec.index(r["sector"]) + dx, r["depth_ppm"], r["err_ppm"], fmt=mk, color=col, ms=4,
                          mfc="none" if r["new"] else col)
    ax[1, 0].axhline(res["qlp_all"]["depth_ppm"], color="tab:red", lw=0.8)
    ax[1, 0].axhline(0, color="0.6", lw=0.8)
    ax[1, 0].set_xticks(range(len(allsec)), [f"S{s_}" for s_ in allsec], rotation=45 if len(allsec) > 10 else 0)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], marker=mk, color=col, linestyle="none", label=name)
               for name, (_, mk, col) in style.items() if any(r["source"].split(" ")[0] == name for r in rows)]
    ax[1, 0].legend(handles=handles, loc="best", fontsize=8)
    ax[1, 0].set(ylabel="box depth (ppm)",
                 title="By sector; open markers = absent from input record")
    groups = {**{k: v for k, v in res["odd_even"].items() if isinstance(v, dict)}, **res["epochs_mod_3"],
              **{f"phase {k}": v for k, v in res["at_phase"].items()}}
    for i, (k, v) in enumerate(groups.items()):
        ax[1, 1].errorbar(i, v["depth_ppm"], v["err_ppm"], fmt="o", color="k")
    ax[1, 1].set_xticks(range(len(groups)), list(groups), rotation=30, ha="right", fontsize=8)
    ax[1, 1].axhline(0, color="0.6", lw=0.8)
    ax[1, 1].axhline(res["qlp_all"]["depth_ppm"], color="tab:red", lw=0.8)
    ax[1, 1].set(ylabel="box depth (ppm)", title="odd/even, epochs mod 3, and alias phases (QLP)")
    fig.suptitle(f"TIC {TIC}: post hoc first look, fixed ephemeris P = {P:.5f} d ({time.strftime('%d %b %Y')})")
    fig.tight_layout()
    fig.savefig(png, dpi=90)
    plt.close(fig)


if __name__ == "__main__":
    main()
