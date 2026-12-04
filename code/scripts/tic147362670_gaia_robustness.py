"""How robust are the Gaia DR4 constraints on TIC 147362670? (2 December 2026, late evening)

Why: scripts/gaia_dr4_epoch_checks.py found the 27.1" neighbour (Gaia DR3 2947768237159283072, G 13.8) at normal
brightness in three Gaia epochs that fall inside predicted transits, and no velocity signal on the 9.25-d orbit. The
methodological review noted that the in-transit classification used a fixed timing prediction, that Gaia's quality flags and
the difference between Gaia's G band and TESS's band were not considered, and that the velocity bound assumed a
circular orbit without a trend. This script answers those four points. It adds no new data source.

Rules, fixed before the first run:
1. Data: the same Gaia DR4 epoch products as before (DataLink, DATAMODEL_STANDARD, one source per request, in memory):
   EPOCH_PHOTOMETRY of the neighbour and of the target, EPOCH_PARAMETERS_RVS_SINGLE of the target; Gaia DR3 G and BP-RP
   of both stars from ESA's TAP service.
2. Timing: 20,000 ephemerides drawn from the converged stage's seed-7 posterior, each parameter from a split normal with
   its lower and upper half-widths (P 9.2530746 -0.0000739/+0.0001239 d; T0 2217.877134 -0.005802/+0.005989 at the
   fit's reference epoch 2217.872, near the middle of the data, so P and T0 are drawn independently); numpy
   default_rng(20261202). Eclipse shape: trapezoid with T14 3.6185 h and T23 3.4611 h.
3. Neighbour photometry: normalised and error-scaled as before (out-of-transit weighted mean; errors scaled up so that
   points beyond 1 T14 from the median ephemeris have reduced chi-square 1). For each drawn ephemeris, the log
   likelihood ratio of "the neighbour loses depth D x shape(dt)" against "no eclipse" over all its epochs; the Bayes
   factor B = mean over draws of exp(lnL_eclipse - lnL_none). Also reported: for each epoch, the fraction of draws in
   which it falls inside T14 and inside T23; and the fraction of draws in which the neighbour test of
   scripts/gaia_dr4_epoch_checks.py (depth + 3 sigma < D, in-transit = |dt| < 0.35 T14) would read "excluded".
4. Depths tested: D_G = 1.34% (the pipeline's needed depth, from G magnitudes); D_T = the needed depth from TESS
   magnitudes (T = G - 0.00522555 c^3 + 0.0891337 c^2 - 0.633923 c + 0.0324473, c = BP-RP; Stassun et al. 2019) with the
   transit depth 397 ppm; and D_T / 2, standing for an eclipse half as deep in Gaia's band as in TESS's (a red eclipsed
   star). Reading per depth: "strongly disfavoured" if B < 0.01, "disfavoured" if B < 0.1, "not constrained" otherwise.
   The neighbour's light that falls outside the TESS aperture would make the needed depth larger, so these depths are
   lower limits.
5. Quality flags: the values of transit_acq_flags, transit_proc_flags, phot_ccd_proc_flags and xp_ccd_info_flags for the
   in-transit epochs, against their distribution over all epochs; the Bayes factors are recomputed without epochs whose
   flags differ from the most common value of every flag column. (Added before any result was seen: some of these
   columns are per-CCD arrays; each is summarised by the bitwise OR of its entries.)
6. Velocities (58 epochs with outlier_status 0, and all 65 valid ones): (a) circular orbit at the transit phase with a
   linear trend added; (b) eccentric orbits, e in {0, 0.1, ..., 0.6}, omega every 30 degrees, the time of periastron
   set so that the companion passes in front of the star at the transit time; for each, gamma, slope and K by weighted
   least squares on the fixed curve shape, K_lim = |K| + 3 sK, and the companion mass from the eccentric mass function
   (sin i = 1, host 0.89 Msun). Reported: the largest mass limit over the grid for e <= 0.3 and for e <= 0.6.
7. The DR4 astrometric acceleration is summarised from results/validation/tic147362670_gaia_dr4_check_2026-12-02.json
   without new analysis.
8. Nothing is changed after seeing the results; further runs are labelled exploratory.

Output: results/validation/tic147362670_gaia_robustness_2026-12-02.json.
Run from the project root: .venv/bin/python scripts/tic147362670_gaia_robustness.py
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import gaia_dr4_epoch_checks as E  # noqa: E402
import tic116156680_gaia_dr4_check as G  # noqa: E402

OUT = ROOT / "results/validation/tic147362670_gaia_robustness_2026-12-02.json"
TARGET, NB = 2947768344538038912, 2947768237159283072
T14, T23 = 3.618511524769819 / 24, 3.4610674010656854 / 24
DEPTH_LC, D_G, M1 = 397e-6, 0.013395, 0.89
N_DRAW, SEED = 20000, 20261202
FLAGS = ("transit_acq_flags", "transit_proc_flags", "phot_ccd_proc_flags", "xp_ccd_info_flags")


def flag_or(x):
    """Bitwise OR of a Gaia per-CCD flag array (string "(a, b, ...)" or a scalar); -1 if missing."""
    import re
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return -1
    vals = [int(v) for v in re.findall(r"-?\d+", str(x))]
    out = 0
    for v in vals:
        out |= v
    return out if vals else -1


def split_normal(rng, mu, lo, hi, n):
    z = rng.standard_normal(n)
    return mu + np.where(z < 0, z * lo, z * hi)


def shape(dt):
    x = np.abs(dt)
    return np.clip((0.5 * T14 - x) / (0.5 * (T14 - T23)), 0.0, 1.0)


def tess_mag(g, c):
    return g - 0.00522555 * c**3 + 0.0891337 * c**2 - 0.633923 * c + 0.0324473


def photometry(g, P0, T00):
    g = g[np.isfinite(g["g_flux"]) & (g["g_flux"] > 0) & np.isfinite(g["g_flux_error"]) & (g["g_flux_error"] > 0)].copy()
    t = g["g_obs_time"].to_numpy() - 1802.5
    f, e = g["g_flux"].to_numpy(), g["g_flux_error"].to_numpy()
    dt0 = E.dt_from_transit(t, P0, T00)
    out = np.abs(dt0) > T14
    w = 1 / e[out] ** 2
    mu = np.sum(w * f[out]) / np.sum(w)
    scale = max(1.0, float(np.sqrt(np.sum(((f[out] - mu) / e[out]) ** 2) / max(out.sum() - 1, 1))))
    return g, t, f / mu, e * scale / mu, scale


def bayes(t, fn, en, Ps, T0s, D, sel=None):
    if sel is not None:
        t, fn, en = t[sel], fn[sel], en[sel]
    lr = np.empty(len(Ps))
    excl = np.empty(len(Ps), bool)
    for i in range(0, len(Ps), 2000):
        P, T0 = Ps[i:i + 2000, None], T0s[i:i + 2000, None]
        dt = (t[None, :] - T0 + 0.5 * P) % P - 0.5 * P
        s = shape(dt)
        lr[i:i + 2000] = np.sum(-((fn - (1 - D * s)) ** 2 - (fn - 1) ** 2) / (2 * en**2), axis=1)
        inn = np.abs(dt) < 0.35 * T14
        w = np.where(inn, 1 / en**2, 0.0)
        sw = w.sum(axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            depth = 1 - (w * fn).sum(axis=1) / sw
            err = 1 / np.sqrt(sw)
        excl[i:i + 2000] = (sw > 0) & (depth + 3 * err < D)
    m = lr.max()
    B = float(np.exp(m) * np.mean(np.exp(lr - m))) if np.isfinite(m) else None
    return dict(bayes_factor_eclipse_vs_none=B, ln_lr_median=float(np.median(lr)), ln_lr_p95=float(np.percentile(lr, 95)),
                fraction_draws_old_test_excluded=float(excl.mean()),
                reading=None if B is None else ("strongly disfavoured" if B < 0.01 else "disfavoured" if B < 0.1
                                                else "not constrained"))


def rv_grid(d, P0, T00):
    d = d[(d["rv_validity_flag"].astype(str) == "True") & np.isfinite(d["radial_velocity"]) & np.isfinite(d["radial_velocity_error"])]
    res = {}
    for label, sub in (("primary_outlier_status_0", d[d["outlier_status"] == 0]), ("all_valid", d)):
        t = sub["obs_time_rv"].to_numpy() - 1802.5
        v, e = sub["radial_velocity"].to_numpy(), sub["radial_velocity_error"].to_numpy()
        w = 1 / e**2
        tc = t - np.mean(t)
        rows = []
        for ecc in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6):
            for om_deg in (range(0, 360, 30) if ecc > 0 else [90]):
                om = np.radians(om_deg)
                fc = np.pi / 2 - om                      # true anomaly at the companion's inferior conjunction (transit)
                Ec = 2 * np.arctan(np.sqrt((1 - ecc) / (1 + ecc)) * np.tan(fc / 2))
                Mc = Ec - ecc * np.sin(Ec)
                M = Mc + 2 * np.pi * (t - T00) / P0
                Ea = M.copy()
                for _ in range(50):
                    Ea = Ea - (Ea - ecc * np.sin(Ea) - M) / (1 - ecc * np.cos(Ea))
                f = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(Ea / 2), np.sqrt(1 - ecc) * np.cos(Ea / 2))
                curve = np.cos(f + om) + ecc * np.cos(om)   # star's RV for unit K (star recedes after transit)
                a = np.column_stack([np.ones_like(v), tc, curve])
                cov = np.linalg.inv(a.T @ (a * w[:, None]))
                beta = cov @ (a.T @ (w * v))
                chi2r = float(np.sum(w * (v - a @ beta) ** 2) / max(len(v) - 3, 1))
                cov *= max(1.0, chi2r)
                K, sK = float(beta[2]), float(np.sqrt(cov[2, 2]))
                klim = abs(K) + 3 * sK
                lo, hi = 1e-6, 2.0
                for _ in range(100):
                    mid = 0.5 * (lo + hi)
                    kk = E.k_for_mass(mid, P0, M1) / np.sqrt(1 - ecc**2)
                    lo, hi = (mid, hi) if kk < klim else (lo, mid)
                rows.append(dict(e=ecc, omega_deg=om_deg, K=K, K_err=sK, K_limit=klim, mass_limit_mjup=0.5 * (lo + hi) * 1047.6,
                                 slope_kms_per_yr=float(beta[1] * 365.25), slope_err=float(np.sqrt(cov[1, 1]) * 365.25),
                                 reduced_chi2=chi2r))
        circ = next(r for r in rows if r["e"] == 0.0)
        res[label] = dict(n=int(len(v)), circular_with_trend=circ,
                          max_mass_limit_e_le_0p3=max(r["mass_limit_mjup"] for r in rows if r["e"] <= 0.3),
                          max_mass_limit_e_le_0p6=max(r["mass_limit_mjup"] for r in rows),
                          worst_case=max(rows, key=lambda r: r["mass_limit_mjup"]), grid=rows)
    return res


def main():
    t_start = time.time()
    fp = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())["fit_prior"]
    P0, T00 = fp["period"]["median"], fp["t0"]["median"]
    rng = np.random.default_rng(SEED)
    Ps = split_normal(rng, P0, fp["period"]["minus"], fp["period"]["plus"], N_DRAW)
    T0s = split_normal(rng, T00, fp["t0"]["minus"], fp["t0"]["plus"], N_DRAW)
    col = {}
    for sid in (TARGET, NB):        # one query per star: 19-digit identifiers do not survive a float column
        r = G.esa(f"SELECT phot_g_mean_mag, bp_rp FROM gaiadr3.gaia_source WHERE source_id = {sid}").iloc[0]
        col[sid] = (float(r["phot_g_mean_mag"]), float(r["bp_rp"]))
    T_t, T_n = tess_mag(*col[TARGET]), tess_mag(*col[NB])
    D_T = DEPTH_LC * 10 ** (0.4 * (T_n - T_t))
    depths = {"D_G (pipeline, G mags)": D_G, "D_T (TESS mags)": D_T, "D_T / 2 (half as deep in G)": D_T / 2}
    phot = E.datalink([NB], "EPOCH_PHOTOMETRY")
    g, t, fn, en, scale = photometry(phot, P0, T00)
    for c in FLAGS:                 # per-CCD arrays given as "(0, 0, ..., 3584)": summarised by the bitwise OR
        if c in g:
            g[c] = [flag_or(x) for x in g[c]]
    # per-epoch membership over draws (epochs within 1 T14 of the median prediction)
    dt0 = E.dt_from_transit(t, P0, T00)
    near = np.flatnonzero(np.abs(dt0) < T14)
    members = []
    for k in near:
        dt = (t[k] - T0s + 0.5 * Ps) % Ps - 0.5 * Ps
        members.append(dict(btjd=float(t[k]), dt_median_h=float(dt0[k] * 24), flux=float(fn[k]), err=float(en[k]),
                            frac_inside_T14=float(np.mean(np.abs(dt) < 0.5 * T14)),
                            frac_inside_T23=float(np.mean(np.abs(dt) < 0.5 * T23)),
                            flags={c: int(g[c].iloc[k]) for c in FLAGS if c in g}))  # bitwise OR over CCDs
    modal = {c: Counter(g[c].astype(int)).most_common(1)[0][0] for c in FLAGS if c in g}
    flag_dist = {c: {str(k): v for k, v in Counter(g[c].astype(int)).most_common(6)} for c in FLAGS if c in g}
    typical = np.ones(len(t), bool)
    for c in modal:
        typical &= (g[c].astype(int).to_numpy() == modal[c])
    tests = {name: dict(all_epochs=bayes(t, fn, en, Ps, T0s, D), modal_flags_only=bayes(t, fn, en, Ps, T0s, D, typical))
             for name, D in depths.items()}
    rvs = E.datalink([TARGET], "EPOCH_PARAMETERS_RVS_SINGLE")
    rv = rv_grid(rvs, P0, T00)
    dr4 = json.loads((ROOT / "results/validation/tic147362670_gaia_dr4_check_2026-12-02.json").read_text())
    acc = dr4["non_single_star_tables"]["nss_acceleration_astro"]["rows"]
    out = dict(tic=147362670, created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               script=str(Path(__file__).relative_to(ROOT)),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               ephemeris=dict(P=P0, T0=T00, P_minus=fp["period"]["minus"], P_plus=fp["period"]["plus"],
                              T0_minus=fp["t0"]["minus"], T0_plus=fp["t0"]["plus"], n_draws=N_DRAW, seed=SEED),
               colours=dict(target=dict(G=col[TARGET][0], bp_rp=col[TARGET][1], T_est=T_t),
                            neighbour=dict(G=col[NB][0], bp_rp=col[NB][1], T_est=T_n)),
               depths_tested=depths, neighbour=dict(n_epochs=int(len(t)), error_scale=scale, epochs_near_transit=members,
                                                    modal_flags=modal, flag_distribution=flag_dist,
                                                    n_modal_flag_epochs=int(typical.sum()), tests=tests),
               velocities=rv, astrometric_acceleration_dr4=acc, query_log=E.LOG, seconds=round(time.time() - t_start, 1))
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print("colours:", out["colours"], "| D_T", round(D_T, 5))
    for m in members:
        print(f"  epoch BTJD {m['btjd']:.3f} dt {m['dt_median_h']:+.2f} h flux {m['flux']:.4f}+/-{m['err']:.4f} "
              f"inside T14 {m['frac_inside_T14']:.3f} T23 {m['frac_inside_T23']:.3f} flags {m['flags']}")
    print("modal flags", modal, "| modal-flag epochs", int(typical.sum()), "of", len(t))
    for name, v in tests.items():
        print(f"  {name}: B all {v['all_epochs']['bayes_factor_eclipse_vs_none']:.3g} ({v['all_epochs']['reading']}), "
              f"old-test excluded in {v['all_epochs']['fraction_draws_old_test_excluded']:.3f} of draws; "
              f"modal flags B {v['modal_flags_only']['bayes_factor_eclipse_vs_none']:.3g} ({v['modal_flags_only']['reading']})")
    for k, v in rv.items():
        c = v["circular_with_trend"]
        print(f"  RV {k}: n {v['n']}, circular+trend K {c['K']:.3f}+/-{c['K_err']:.3f}, limit {c['mass_limit_mjup']:.2f} M_J, "
              f"slope {c['slope_kms_per_yr']:.3f}+/-{c['slope_err']:.3f} km/s/yr; max limit e<=0.3 {v['max_mass_limit_e_le_0p3']:.2f}, "
              f"e<=0.6 {v['max_mass_limit_e_le_0p6']:.2f} M_J (worst e {v['worst_case']['e']}, w {v['worst_case']['omega_deg']})")
    print("wrote", OUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
