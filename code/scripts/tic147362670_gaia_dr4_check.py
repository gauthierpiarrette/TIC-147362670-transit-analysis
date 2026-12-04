"""Gaia DR4 catalogue check for TIC 147362670 (2 December 2026, DR4 release day).

Why: the LEO-Vetter pixel test (results/validation/tic147362670_leo_pixel_2026-12-02.json) could not exclude nine
capable Gaia neighbours at the 99.73% level, among them Gaia DR3 2947768237159283072 (G 13.8, 27.1") that would need
only a 1.3% eclipse. DR4 adds non-single-star solutions, variability classes, an eclipsing-binary table and a
planetary-transit table, and RVS statistics for the bright target (G 9.98).

Same queries and helper functions as scripts/tic116156680_gaia_dr4_check.py (imported): DR3-to-DR4 match, flags,
astrometric quality, the target's RVS statistics, every non-single-star table, variability classification,
eclipsing-binary, planetary-transit and exoplanet-candidate tables for the target and those nine neighbours; DR4 and
DR3 sources within 10" (new DR4 sources within 5" = no DR3 source within 1"); SEAPipe environment sources; DR4
planetary-transit, eclipsing-binary and exoplanet-candidate entries within 5 arcmin; the epoch-data retrieval status.
The indicative velocity bound uses the same simulation (host mass 0.89 Msun, P = 9.2531 d), with the noise sensitivity.

Output: results/validation/tic147362670_gaia_dr4_check_2026-12-02.json. Read-only queries; nothing cached.
Run from the project root: .venv/bin/python scripts/tic147362670_gaia_dr4_check.py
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
import tic116156680_gaia_dr4_check as G  # noqa: E402

OUT = ROOT / "results/validation/tic147362670_gaia_dr4_check_2026-12-02.json"
TARGET = 2947768344538038912
M1_SUN = 0.89
D997 = 11.83


def mass_for_k(k_kms, p_days, m1=M1_SUN):
    """Companion mass (Msun) giving semi-amplitude k_kms on a circular orbit, sin i = 1, around this host."""
    lo, hi = 1e-5, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if G.k_for_mass(mid, p_days, m1) < k_kms else (lo, mid)
    return 0.5 * (lo + hi)


def main():
    t_start = time.time()
    fp = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())
    P = fp["fit_prior"]["period"]["median"]
    conv = {x["source_id"]: x for x in fp["sources"]["neighbours"]}
    pix = json.loads((ROOT / "results/validation/tic147362670_leo_pixel_2026-12-02.json").read_text())
    nbs = [dict(source_id=int(n["source_id"]), sep_arcsec=n["sep_arcsec"], d2_leo_pixel=n["d2"],
                g_mag=conv[n["source_id"]]["g_mag"], needed_depth=conv[n["source_id"]]["needed_depth"])
           for n in pix["result"]["neighbors"] if n["d2"] <= D997]
    ids = [TARGET] + [n["source_id"] for n in nbs]
    idl = ",".join(str(i) for i in ids)
    esa, safe = G.esa, G.safe
    out = dict(tic=147362670, created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               script=str(Path(__file__).relative_to(ROOT)),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               helpers=dict(script="scripts/tic116156680_gaia_dr4_check.py",
                            sha256=hashlib.sha256((ROOT / "scripts/tic116156680_gaia_dr4_check.py").read_bytes()).hexdigest()),
               client=G.UA["User-Agent"], esa_access="logged in with the user's ESA account (credentials not recorded)",
               target_gaia_dr3=TARGET, period_days=P, neighbours_not_excluded_by_leo_pixel=nbs)
    out["dr3_to_dr4_match"] = safe(esa, f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({idl})")
    out["flags"] = safe(esa, f"SELECT source_id, non_single_star, phot_variable_flag, has_epoch_photometry, has_epoch_rv, "
                             f"has_epoch_rvs, has_rvs, sea_env_flag FROM gaiadr4.all_source_flags WHERE source_id IN ({idl})")
    out["astrometry"] = safe(esa, f"SELECT source_id, ref_epoch, ra, dec, parallax, phot_g_mean_mag, ruwe, ipd_frac_multi_peak, "
                                  f"ipd_gof_harmonic_amplitude, astrometric_excess_noise FROM gaiadr4.gaia_source WHERE source_id IN ({idl})")
    out["target_rvs"] = safe(esa, "SELECT source_id, radial_velocity_single, radial_velocity_single_error, rv_nb_transits, "
                                  "rv_nb_stat_transits_robust, rv_visibility_periods_used, rv_time_duration, rv_chisq_pvalue, "
                                  "rv_renormalised_gof, rv_uwe_robust, rv_amplitude_robust, rv_std_dev_robust, "
                                  "rv_interquartile_range_robust, rv_mean_of_errors_robust, rv_assumed_sb2, "
                                  "fraction_double_lined, has_systemic_rv, grvs_mag "
                                  f"FROM gaiadr4.all_source_rvs WHERE source_id = {TARGET}")
    nss = {}
    keep = ("source_id", "solution_type", "period", "eccentricity", "significance", "semi_amplitude_primary")
    for t in G.NSS_TABLES:
        r = safe(esa, f"SELECT * FROM gaiadr4.{t} WHERE source_id IN ({idl})")
        if r["status"] == "ok":
            r["rows"] = [{k: v for k, v in x.items() if k in keep} for x in r["rows"]]
        nss[t] = r
    nss["nss_resolved_pair"] = safe(esa, "SELECT source_id, source_id_secondary, solution_type, separation FROM "
                                         f"gaiadr4.nss_resolved_pair WHERE source_id IN ({idl}) OR source_id_secondary IN ({idl})")
    out["non_single_star_tables"] = nss
    out["variability"] = dict(
        classifier=safe(esa, "SELECT source_id, classifier_best_class_name, classifier_best_class_prob "
                             f"FROM gaiadr4.vari_classifier_result WHERE source_id IN ({idl})"),
        eclipsing_binary=safe(esa, f"SELECT source_id, frequency, derived_primary_ecl_depth FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({idl})"),
        planetary_transit=safe(esa, f"SELECT * FROM gaiadr4.vari_planetary_transit WHERE source_id IN ({idl})"),
        exoplanet_candidates=safe(esa, f"SELECT * FROM gaiadr4.gaia_exoplanet_candidates WHERE source_id IN ({idl})"),
        summary=safe(esa, "SELECT source_id, std_dev_mag_g_fov, mad_mag_g_fov, iqr_mag_g_fov, min_mag_g_fov, max_mag_g_fov, "
                          f"in_vari_planetary_transit FROM gaiadr4.vari_summary WHERE source_id IN ({idl})"))
    tgt = next((r for r in out["astrometry"].get("rows", []) if r["source_id"] == TARGET), None)
    if tgt:
        ra, dec = tgt["ra"], tgt["dec"]
        circ = lambda r_as: f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {r_as / 3600.0}))=1"  # noqa: E731
        dr4c = safe(esa, f"SELECT source_id, ra, dec, phot_g_mean_mag, ruwe FROM gaiadr4.gaia_source WHERE {circ(10)}")
        dr3c = safe(esa, f"SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE {circ(10)}")
        new5 = None
        if dr4c["status"] == "ok" and dr3c["status"] == "ok":
            new5 = []
            for s in dr4c["rows"]:
                s["sep_arcsec"] = float(3600 * np.hypot((s["ra"] - ra) * np.cos(np.radians(dec)), s["dec"] - dec))
                d3 = [3600 * np.hypot((d["ra"] - s["ra"]) * np.cos(np.radians(dec)), d["dec"] - s["dec"]) for d in dr3c["rows"]]
                if s["source_id"] != TARGET and s["sep_arcsec"] <= 5.0 and (not d3 or min(d3) > 1.0):
                    new5.append(s)
        env = safe(esa, "SELECT source_id, parent_source_id, phot_g_mean_mag, distance_to_parent_source FROM "
                        f"gaiadr4.gaia_source_environment WHERE parent_source_id = {TARGET} OR {circ(10)}")
        out["near_target"] = dict(dr4_within_10arcsec=dr4c, dr3_within_10arcsec=dr3c,
                                  new_dr4_sources_within_5arcsec=new5, environment_sources=env)
        c5 = f"CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', {ra}, {dec}, {5 / 60.0}))=1"
        out["within_5arcmin"] = dict(
            planetary_transit=safe(esa, "SELECT v.*, g.phot_g_mean_mag FROM gaiadr4.vari_planetary_transit AS v JOIN "
                                        f"gaiadr4.gaia_source AS g ON v.source_id = g.source_id WHERE {c5}"),
            eclipsing_binary=safe(esa, "SELECT v.source_id, v.frequency, v.derived_primary_ecl_depth, g.phot_g_mean_mag FROM "
                                       "gaiadr4.vari_eclipsing_binary AS v JOIN gaiadr4.gaia_source AS g "
                                       f"ON v.source_id = g.source_id WHERE {c5}"),
            exoplanet_candidates=safe(esa, "SELECT e.*, g.phot_g_mean_mag FROM gaiadr4.gaia_exoplanet_candidates AS e JOIN "
                                           f"gaiadr4.gaia_source AS g ON e.source_id = g.source_id WHERE {c5}"))
    out["epoch_data"] = dict(photometry=G.datalink(ids, "EPOCH_PHOTOMETRY", tries=1),
                             rvs_single_target=G.datalink([TARGET], "EPOCH_PARAMETERS_RVS_SINGLE", tries=1))
    rv = (out["target_rvs"].get("rows") or [None])[0]
    if rv and rv.get("rv_interquartile_range_robust") is not None:
        b = G.indicative_k_bound(rv["rv_interquartile_range_robust"], int(rv["rv_nb_stat_transits_robust"]),
                                 int(rv["rv_visibility_periods_used"]))
        for key in ("k_disfavoured_1pct_kms", "k_disfavoured_5pct_kms"):
            if b[key] is not None:
                m = mass_for_k(b[key], P)
                b[key.replace("_kms", "_mass")] = dict(msun=m, mjup=m * 1047.6)
        b["k_for_0p08_msun_companion_kms"] = G.k_for_mass(0.08, P, M1_SUN)
        b["k_for_13_mjup_companion_kms"] = G.k_for_mass(13 / 1047.6, P, M1_SUN)
        b["note"] = ("summary-statistics bound (noise ignored, random phases per visibility period, circular orbit, "
                     "sin i = 1, host mass 0.89 Msun); not a fitted orbit")
        out["indicative_rv_bound"] = b
    out["query_log"] = G.LOG
    out["seconds"] = round(time.time() - t_start, 1)
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print("wrote", OUT.relative_to(ROOT), "in", out["seconds"], "s")


if __name__ == "__main__":
    main()
