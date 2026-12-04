"""Gaia DR4 per-visit (epoch) checks for TIC 147362670 and TIC 116156680 (2 December 2026, evening).

Why: the catalogue-level DR4 checks (scripts/tic147362670_gaia_dr4_check.py, scripts/tic116156680_gaia_dr4_check.py)
could only bound a companion on the transit orbit from summary statistics, and could not say whether the neighbours
dim at the transit times. The epoch requests had failed because they asked for DATA_STRUCTURE=INDIVIDUAL, which DR4
no longer accepts (the server's error page said so; the scripts cut that part off). With DATAMODEL_STANDARD they work.

Rules, fixed before any velocity or flux value was looked at (only column names, the time range of the velocity file
and the flag values of TIC 147362670's velocity file were seen):
1. Data: ESA DataLink (RELEASE "Gaia DR4", DATA_STRUCTURE DATAMODEL_STANDARD, CSV, the user's login, generic client
   name), read into memory: EPOCH_PHOTOMETRY for each target and its capable neighbours (TIC 147362670: the nine the
   LEO-Vetter pixel test did not exclude at 99.73%; TIC 116156680: the 12 capable neighbours of its image checks),
   EPOCH_PARAMETERS_RVS_SINGLE for each target.
2. Times: Gaia epoch times are barycentric JD (TCB) - 2455197.5, so BTJD = time - 1802.5 (TCB - TDB of about 20 s is
   ignored).
3. Ephemerides: TIC 147362670, converged stage seed 7 (P 9.2530746 +/- 1.0e-4 d, T0 2217.877134 +/- 0.0059, T14
   3.6185 h); TIC 116156680, the release (P 11.4674163 +/- 5.1e-5, T0 3199.03883 +/- 0.004, T14 2.2246 h). The timing
   uncertainty at each in-transit point's epoch is reported.
4. Photometry, per star: points with finite positive g_flux and g_flux_error. Out of transit: |dt| > 1.0 T14; in
   transit: |dt| < 0.35 T14. Flux normalised by the weighted mean of the out-of-transit points; errors scaled up (never
   down) so that those points have a reduced chi-square of 1. Depth = 1 - weighted mean of in-transit flux, with its
   error s. With D the eclipse depth the star would need to cause the dip (from the pipeline's source lists):
   - "excluded as the source": depth + 3 s < D;
   - "consistent with being the source": |depth - D| < 2 s and depth > 3 s;
   - "inconclusive": any other case, including no in-transit point.
   Every in-transit point is listed, and so is each star's faintest point with its time from transit. For the targets
   the same numbers are reported (their D is the transit depth itself, not a test).
5. Velocities, per target: points with rv_validity_flag true and outlier_status 0 (primary); all points with
   rv_validity_flag true (secondary). Model v = gamma - K sin(2 pi (t - Tc) / P), circular, phase fixed by the
   transit; weighted least squares, errors scaled by sqrt(reduced chi-square) when above 1. Bound: K_lim = |K| + 3 sK,
   converted to a companion mass with the circular mass function, sin i = 1 and the TIC host mass (0.89 and 0.424
   Msun). Also reported: a free-phase fit (gamma + A sin + B cos) and its amplitude. Eccentric orbits are not covered.
6. Nothing is changed after seeing the results; further runs are labelled exploratory.

Access note added before any data were analysed: a 10-source photometry request was dropped by the server four times
(no response), while single-source requests answer in about a minute; photometry is therefore requested one source at
a time. The data and the analysis are unchanged.
Second access note, also before any data were analysed: the run stopped because the server returned an empty archive
for one source; that star (DR3 2947768340239105920, 25.0" from TIC 147362670) has a different identifier in DR4
(2947768344542963584). Sources are now requested under their DR4 identifiers (gaiadr4.dr3_neighbourhood, saved by the
catalogue checks), and an empty answer is recorded instead of stopping the run.

Output: results/validation/gaia_dr4_epoch_checks_2026-12-02.json and .png. No epoch data are written to disk.
Run from the project root: .venv/bin/python scripts/gaia_dr4_epoch_checks.py
"""
from __future__ import annotations

import hashlib
import io
import json
import sys
import time
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import patient_gaia as pg  # noqa: E402

OUT = ROOT / "results/validation/gaia_dr4_epoch_checks_2026-12-02"
URL = "https://gea.esac.esa.int/data-server/data"
IN_FRAC, OUT_FRAC = 0.35, 1.0
LOG: list = []


def datalink(ids, rtype, tries=4):
    s = pg._session()
    params = dict(VALID_DATA="false", ID=",".join(str(i) for i in ids), RELEASE="Gaia DR4",
                  DATA_STRUCTURE="DATAMODEL_STANDARD", FORMAT="csv", RETRIEVAL_TYPE=rtype, USE_ZIP_ALWAYS="true")
    last = None
    for k in range(tries):
        t0 = time.time()
        try:
            r = s.post(URL, data=params, timeout=900)
            LOG.append(dict(retrieval=rtype, n_ids=len(ids), http=r.status_code, seconds=round(time.time() - t0, 1)))
            if r.status_code == 200 and r.content[:2] == b"PK":
                z = zipfile.ZipFile(io.BytesIO(r.content))
                if not z.namelist():                  # no product for this source: recorded, not retried
                    LOG[-1]["empty"] = True
                    return pd.DataFrame()
                return pd.concat([pd.read_csv(io.BytesIO(z.read(n)), comment="#") for n in z.namelist()], ignore_index=True)
            last = f"HTTP {r.status_code}"
        except Exception as exc:  # noqa: BLE001
            last = repr(exc)[:200]
        time.sleep(30 * (k + 1))
    raise RuntimeError(f"DataLink {rtype} failed: {last}")


def dt_from_transit(t, P, T0):
    return (t - T0 + 0.5 * P) % P - 0.5 * P


def photometry_test(g, P, T0, T14, sP, sT0, D):
    g = g[np.isfinite(g["g_flux"]) & (g["g_flux"] > 0) & np.isfinite(g["g_flux_error"]) & (g["g_flux_error"] > 0)]
    t = g["g_obs_time"].to_numpy() - 1802.5
    f, e = g["g_flux"].to_numpy(), g["g_flux_error"].to_numpy()
    dt = dt_from_transit(t, P, T0)
    out, inn = np.abs(dt) > OUT_FRAC * T14, np.abs(dt) < IN_FRAC * T14
    res = dict(n=int(len(t)), n_out=int(out.sum()), n_in=int(inn.sum()), needed_depth=D)
    if out.sum() < 5:
        res["reading"] = "inconclusive (too few points)"
        return res
    w = 1 / e[out] ** 2
    mu = np.sum(w * f[out]) / np.sum(w)
    chi2r = np.sum(((f[out] - mu) / e[out]) ** 2) / max(out.sum() - 1, 1)
    scale = max(1.0, float(np.sqrt(chi2r)))
    fn, en = f / mu, e * scale / mu
    res.update(error_scale=scale, out_scatter=float(np.std(fn[out])), median_error=float(np.median(en)))
    k = int(np.argmin(fn))
    res["faintest"] = dict(btjd=float(t[k]), flux=float(fn[k]), err=float(en[k]), dt_hours=float(dt[k] * 24),
                           phase=float(((t[k] - T0) / P) % 1.0))
    if inn.sum() == 0:
        res["reading"] = "inconclusive (no point in transit)"
        return res
    wi = 1 / en[inn] ** 2
    fi = np.sum(wi * fn[inn]) / np.sum(wi)
    s = float(1 / np.sqrt(np.sum(wi)))
    depth = float(1 - fi)
    n_ep = np.round((t[inn] - T0) / P)
    res.update(depth=depth, depth_err=s,
               in_points=[dict(btjd=float(a), dt_hours=float(b * 24), flux=float(c), err=float(d_),
                               timing_sigma_hours=float(24 * np.hypot(sT0, n * sP)))
                          for a, b, c, d_, n in zip(t[inn], dt[inn], fn[inn], en[inn], n_ep)])
    if depth + 3 * s < D:
        res["reading"] = "excluded as the source"
    elif abs(depth - D) < 2 * s and depth > 3 * s:
        res["reading"] = "consistent with being the source"
    else:
        res["reading"] = "inconclusive"
    return res


def k_for_mass(m2, p_days, m1):
    g, msun = 6.674e-11, 1.989e30
    return ((2 * np.pi * g / (p_days * 86400.0)) ** (1 / 3) * m2 * msun / ((m1 + m2) * msun) ** (2 / 3)) / 1000.0


def mass_for_k(k_kms, p_days, m1):
    lo, hi = 1e-6, 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if k_for_mass(mid, p_days, m1) < k_kms else (lo, mid)
    return 0.5 * (lo + hi)


def rv_fit(d, P, Tc, m1, primary=True):
    d = d[(d["rv_validity_flag"].astype(str) == "True") & np.isfinite(d["radial_velocity"])
          & np.isfinite(d["radial_velocity_error"])]
    if primary:
        d = d[d["outlier_status"] == 0]
    t = d["obs_time_rv"].to_numpy() - 1802.5
    v, e = d["radial_velocity"].to_numpy(), d["radial_velocity_error"].to_numpy()
    ph = 2 * np.pi * (t - Tc) / P
    out = dict(n=int(len(v)), time_span_days=float(t.max() - t.min()) if len(t) else 0.0)
    if len(v) < 5:
        return out
    w = 1 / e**2

    def wls(cols):
        a = np.column_stack(cols)
        cov = np.linalg.inv(a.T @ (a * w[:, None]))
        beta = cov @ (a.T @ (w * v))
        chi2r = float(np.sum(w * (v - a @ beta) ** 2) / max(len(v) - a.shape[1], 1))
        return beta, cov * max(1.0, chi2r), chi2r

    beta, cov, chi2r = wls([np.ones_like(v), -np.sin(ph)])
    k, sk = float(beta[1]), float(np.sqrt(cov[1, 1]))
    klim = abs(k) + 3 * sk
    m = mass_for_k(klim, P, m1)
    b2, c2, chi2r2 = wls([np.ones_like(v), np.sin(ph), np.cos(ph)])
    amp = float(np.hypot(b2[1], b2[2]))
    out.update(gamma=float(beta[0]), K=k, K_err=sk, reduced_chi2=chi2r, K_limit_3sigma=klim,
               mass_limit_msun=m, mass_limit_mjup=m * 1047.6, k_for_0p08_msun=k_for_mass(0.08, P, m1),
               free_phase_amplitude=amp, free_phase_reduced_chi2=chi2r2, median_error=float(np.median(e)),
               weighted_scatter=float(np.sqrt(np.sum(w * (v - np.sum(w * v) / np.sum(w)) ** 2) / np.sum(w))))
    return out


DR3_TO_DR4: dict = {}


def load_id_map():
    """DR3 -> DR4 identifiers from the DR4 catalogue checks (gaiadr4.dr3_neighbourhood, probable matches)."""
    for f in ("results/validation/tic147362670_gaia_dr4_check_2026-12-02.json",
              "results/validation/tic116156680_gaia_dr4_check.json"):
        for r in json.loads((ROOT / f).read_text())["dr3_to_dr4_match"].get("rows", []):
            if r.get("probable_match") or r["dr3_source_id"] == r["source_id"]:
                DR3_TO_DR4[int(r["dr3_source_id"])] = int(r["source_id"])


def main():
    t_start = time.time()
    load_id_map()
    cv = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())
    fp = cv["fit_prior"]
    pix = json.loads((ROOT / "results/validation/tic147362670_leo_pixel_2026-12-02.json").read_text())
    conv_nb = {n["source_id"]: n for n in cv["sources"]["neighbours"]}
    nb147 = [(int(n["source_id"]), conv_nb[n["source_id"]]["needed_depth"], round(n["sep_arcsec"], 1))
             for n in pix["result"]["neighbors"] if n["d2"] <= 11.83]
    ic = json.loads((ROOT / "results/validation/tic116156680_image_checks_2026-11-30.json").read_text())
    nb116 = [(int(s["source_id"]), s["needed_depth"], round(s["sep_arcsec"], 1)) for s in ic["which_star"]["stars"]
             if s.get("capable") and s.get("label")]
    cases = {
        "TIC 147362670": dict(target=2947768344538038912, m1=0.89, P=fp["period"]["median"], T0=fp["t0"]["median"],
                              T14=fp["t14_hours"]["median"] / 24, sP=0.5 * (fp["period"]["minus"] + fp["period"]["plus"]),
                              sT0=0.5 * (fp["t0"]["minus"] + fp["t0"]["plus"]), depth=cv["sources"]["target"]["flux_loss_ppm"] * 1e-6,
                              neighbours=nb147),
        "TIC 116156680": dict(target=5003812997795002752, m1=0.423925, P=11.4674163, T0=3199.03883, T14=2.224620888450813 / 24,
                              sP=5.14e-5, sT0=0.004, depth=ic["which_star"]["target"]["flux_loss_ppm"] * 1e-6, neighbours=nb116),
    }
    out = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               script=str(Path(__file__).relative_to(ROOT)),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               client="generic-archive-client/1.0", esa_access="logged in with the user's ESA account (credentials not recorded)",
               cases={})
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4))
    for ax, (name, c) in zip(axes, cases.items()):
        ids = [c["target"]] + [i for i, _, _ in c["neighbours"]]
        dr4 = {i: DR3_TO_DR4.get(i, i) for i in ids}          # DR3 identifiers -> DR4 identifiers
        parts = []
        for i in ids:
            p_ = datalink([dr4[i]], "EPOCH_PHOTOMETRY")
            if len(p_):
                p_["source_id"] = i                           # keep the DR3 identifier used everywhere else
                parts.append(p_)
        phot = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["source_id"])
        rvs = datalink([c["target"]], "EPOCH_PARAMETERS_RVS_SINGLE")
        res = dict(ephemeris={k: c[k] for k in ("P", "T0", "T14", "sP", "sT0")}, host_mass=c["m1"], stars={})
        for sid, D, sep in [(c["target"], c["depth"], 0.0)] + c["neighbours"]:
            g = phot[phot["source_id"] == sid]
            r = photometry_test(g, c["P"], c["T0"], c["T14"], c["sP"], c["sT0"], D)
            r.update(sep_arcsec=sep, role="target" if sid == c["target"] else "neighbour")
            res["stars"][str(sid)] = r
            if len(g):
                t = g["g_obs_time"].to_numpy() - 1802.5
                dt = dt_from_transit(t, c["P"], c["T0"]) / c["T14"]
                f = g["g_flux"].to_numpy() / np.nanmedian(g["g_flux"])
                if sid != c["target"]:
                    ax.plot(dt, 1 - (1 - f) / max(D, 1e-4), ".", ms=3, alpha=0.5)
        res["rv_primary"] = rv_fit(rvs, c["P"], c["T0"], c["m1"], primary=True)
        res["rv_all_valid"] = rv_fit(rvs, c["P"], c["T0"], c["m1"], primary=False)
        out["cases"][name] = res
        ax.axvspan(-IN_FRAC, IN_FRAC, color="0.85", zorder=0)
        ax.axhline(0, color="#c0392b", ls="--", lw=0.8)
        ax.set_xlim(-4, 4); ax.set_ylim(-2, 3)
        ax.set_xlabel("time from predicted transit (in units of T14)", fontsize=8)
        ax.set_ylabel("neighbour flux, in units of its needed eclipse depth\n(1 = normal, 0 = the eclipse needed)", fontsize=8)
        ax.set_title(f"{name}: Gaia DR4 epochs of the capable neighbours", fontsize=9, loc="left")
    out["query_log"] = LOG
    out["seconds"] = round(time.time() - t_start, 1)
    OUT.with_suffix(".json").write_text(json.dumps(out, indent=1, default=float))
    fig.tight_layout(); fig.savefig(OUT.with_suffix(".png"), dpi=150)
    for name, res in out["cases"].items():
        print("==", name)
        for sid, r in res["stars"].items():
            print(f"  {r['role'][:3]} {sid} sep {r['sep_arcsec']}\" n {r['n']} in {r['n_in']} D {r['needed_depth']:.4f} "
                  f"depth {r.get('depth', float('nan')):.4f} +/- {r.get('depth_err', float('nan')):.4f} -> {r['reading']}; "
                  f"faintest {r.get('faintest', {}).get('flux', float('nan')):.4f} at {r.get('faintest', {}).get('dt_hours', float('nan')):.1f} h")
        for key in ("rv_primary", "rv_all_valid"):
            v = res[key]
            print(f"  {key}: n {v['n']}, K {v.get('K', float('nan')):.3f} +/- {v.get('K_err', float('nan')):.3f} km/s, "
                  f"chi2r {v.get('reduced_chi2', float('nan')):.2f}, K_lim {v.get('K_limit_3sigma', float('nan')):.2f} -> "
                  f"{v.get('mass_limit_mjup', float('nan')):.1f} M_J (0.08 Msun gives {v.get('k_for_0p08_msun', float('nan')):.1f}); "
                  f"free-phase amp {v.get('free_phase_amplitude', float('nan')):.2f}")
    print("wrote", OUT.with_suffix(".json").relative_to(ROOT))


if __name__ == "__main__":
    main()
