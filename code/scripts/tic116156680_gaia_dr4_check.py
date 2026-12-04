"""Gaia DR4 check for TIC 116156680 (2 December 2026, DR4 release day).

Requested by the user on 30 November (memory note "Gaia DR4 check requested"): epoch radial velocities and a
companion-mass limit on the 11.47-day orbit; RUWE and any orbital or acceleration solution; epoch photometry at the
transit times for the target and the 12 capable neighbours; new sources within 5"; any DR4 transit-candidate list.

What this script does (all read-only archive queries; nothing is cached; generic client name):
1. Availability: the gaiadr4 schema at ESA (gea.esac.esa.int, through the user's login, see scripts/patient_gaia.py)
   and at the Heidelberg mirror (gaia.ari.uni-heidelberg.de).
2. Target (Gaia DR3 5003812997795002752) and the 12 capable neighbours of
   results/validation/tic116156680_image_checks_2026-11-30.json: DR3-to-DR4 match (gaiadr4.dr3_neighbourhood), flags
   (all_source_flags), astrometric quality (gaia_source), the target's RVS statistics (all_source_rvs), every
   non-single-star table, the variability classification, eclipsing-binary, planetary-transit and exoplanet-candidate
   tables.
3. Sources near the target: DR4 gaia_source and DR3 gaia_source within 10" (new DR4 sources within 5" = no DR3 source
   within 1"), and SEAPipe environment sources (gaia_source_environment) within 10" or with the target as parent.
4. DR4 planetary-transit, eclipsing-binary and exoplanet-candidate entries within 5 arcmin.
5. Epoch data through ESA's DataLink service (EPOCH_PARAMETERS_RVS_SINGLE for the target, EPOCH_PHOTOMETRY for all 13
   stars), read into memory. Only the retrieval status, row counts and column names are recorded here; the epoch
   analysis (orbit fit at the transit ephemeris, photometry at transit times) is a separate step once the service
   answers.
6. Indicative velocity bound from the target's robust summary statistics, stated in advance: a circular orbit of
   semi-amplitude K adds K sin(phase) to every velocity. Ignoring measurement noise, the interquartile range of
   K sin(phase) over the robust transits is simulated with phases drawn at random for each visibility period
   (transits within a visibility period share a phase; numpy default_rng(20261202), 20,000 draws per K). K is
   "disfavoured" when fewer than 1% of draws give an interquartile range as small as the observed
   rv_interquartile_range_robust. Masses use the circular mass function with sin i = 1 (transiting) and the TIC host
   mass 0.424 Msun. This is a summary-statistics bound, not a fitted orbit; the epoch fit replaces it.
   Corrected after the first run: the first version called ignoring noise conservative ("noise only widens the
   spread"). That is not always true for a sinusoid, whose values pile up near +-K: a little noise can move the
   quartiles inward. Added after the first run, as a sensitivity check that does not change the bound: the fraction
   at the 1% and 5% bounds with Gaussian noise of 1, 2, 3, 4.4 and 6.3 km/s added to each velocity.

Output: results/validation/tic116156680_gaia_dr4_check.json.
Run from the project root: .venv/bin/python scripts/tic116156680_gaia_dr4_check.py
"""
from __future__ import annotations

import hashlib
import io
import json
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import patient_gaia as pg  # noqa: E402

OUT = ROOT / "results/validation/tic116156680_gaia_dr4_check.json"
UA = {"User-Agent": "generic-archive-client/1.0"}
HEIDELBERG = "https://gaia.ari.uni-heidelberg.de/tap/sync"
DATALINK = "https://gea.esac.esa.int/data-server/data"
TARGET = 5003812997795002752
M1_SUN = 0.423925
NSS_TABLES = ("nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_acceleration_astro", "nss_acceleration_astro_supp",
              "nss_non_linear_spectro", "nss_multiple_orbits", "nss_multiple_orbits_supp", "nss_vim_fl",
              "rvs_two_body_orbit")
LOG: list[dict] = []


def esa(adql: str) -> pd.DataFrame:
    s = pg._session()
    if s is None:
        raise RuntimeError("no ESA login session")
    t0 = time.time()
    r = s.post(pg.ESA_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, timeout=300)
    text = r.text.lstrip()
    LOG.append(dict(server="ESA (logged in)", query=adql, http=r.status_code, seconds=round(time.time() - t0, 1)))
    if r.status_code != 200 or text.startswith("<"):
        raise RuntimeError(f"ESA HTTP {r.status_code}: {text[:300]}")
    return pd.read_csv(io.StringIO(text))


def heidelberg(adql: str) -> pd.DataFrame:
    t0 = time.time()
    r = requests.post(HEIDELBERG, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                      headers=UA, timeout=300)
    LOG.append(dict(server="Heidelberg", query=adql, http=r.status_code, seconds=round(time.time() - t0, 1)))
    if r.status_code != 200 or r.text.lstrip().startswith("<"):
        raise RuntimeError(f"Heidelberg HTTP {r.status_code}: {r.text[:300]}")
    return pd.read_csv(io.StringIO(r.text))


def rows(df: pd.DataFrame) -> list[dict]:
    return json.loads(df.to_json(orient="records"))


def safe(fn, *a):
    try:
        return dict(status="ok", rows=rows(fn(*a)))
    except Exception as exc:  # recorded, never silently dropped
        return dict(status="failed", error=repr(exc)[:400])


def datalink(ids, rtype, tries=2):
    s = pg._session()
    params = dict(VALID_DATA="false", ID=",".join(str(i) for i in ids), RELEASE="Gaia DR4",
                  DATA_STRUCTURE="INDIVIDUAL", FORMAT="csv", RETRIEVAL_TYPE=rtype, USE_ZIP_ALWAYS="true")
    last = None
    for k in range(tries):
        t0 = time.time()
        try:
            r = s.post(DATALINK, data=params, timeout=600)
            LOG.append(dict(server="ESA DataLink", query=f"{rtype} for {len(ids)} ids", http=r.status_code,
                            seconds=round(time.time() - t0, 1)))
            if r.status_code == 200 and r.content[:2] == b"PK":
                z = zipfile.ZipFile(io.BytesIO(r.content))
                files = []
                for n in z.namelist():
                    try:
                        d = pd.read_csv(io.BytesIO(z.read(n)), comment="#")
                        files.append(dict(name=n, n_rows=int(len(d)), columns=list(d.columns)))
                    except Exception as exc:
                        files.append(dict(name=n, unreadable=repr(exc)[:200]))
                return dict(status="ok", files=files)
            text = r.text
            if "SERVICE ERROR" in text:
                text = "SERVICE ERROR - 500, context DataRetrieval" if "DataRetrieval" in text else "SERVICE ERROR"
            last = f"HTTP {r.status_code}: {text[:200]}"
        except Exception as exc:
            last = repr(exc)[:200]
        if k + 1 < tries:
            time.sleep(60)
    return dict(status="failed", error=last, attempts=tries)


def k_for_mass(m2_sun, p_days, m1_sun=M1_SUN):
    g, msun = 6.674e-11, 1.989e30
    return ((2 * np.pi * g / (p_days * 86400.0)) ** (1 / 3) * m2_sun * msun
            / ((m1_sun + m2_sun) * msun) ** (2 / 3)) / 1000.0


def mass_for_k(k_kms, p_days):
    lo, hi = 1e-5, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if k_for_mass(mid, p_days) < k_kms else (lo, mid)
    return 0.5 * (lo + hi)


def indicative_k_bound(iqr_obs, n_transits, n_periods, seed=20261202, n_draw=20000):
    rng = np.random.default_rng(seed)
    groups = np.array_split(np.arange(n_transits), n_periods)
    ks = np.arange(0.5, 30.01, 0.25)
    frac = []
    for k in ks:
        ph = rng.uniform(0, 2 * np.pi, (n_draw, n_periods))
        v = np.concatenate([np.repeat(ph[:, [j]], len(g), axis=1) for j, g in enumerate(groups)], axis=1)
        v = k * np.sin(v)
        iqr = np.percentile(v, 75, axis=1) - np.percentile(v, 25, axis=1)
        frac.append(float(np.mean(iqr <= iqr_obs)))
    frac = np.array(frac)
    k99 = float(ks[np.argmax(frac < 0.01)]) if (frac < 0.01).any() else None
    k95 = float(ks[np.argmax(frac < 0.05)]) if (frac < 0.05).any() else None
    sens = {}
    for k in (k99, k95):
        if k is None:
            continue
        row = {}
        for sig in (1.0, 2.0, 3.0, 4.4, 6.3):
            ph = rng.uniform(0, 2 * np.pi, (n_draw, n_periods))
            v = np.concatenate([np.repeat(ph[:, [j]], len(g), axis=1) for j, g in enumerate(groups)], axis=1)
            v = k * np.sin(v) + rng.normal(0.0, sig, v.shape)
            iqr = np.percentile(v, 75, axis=1) - np.percentile(v, 25, axis=1)
            row[f"noise_{sig:g}_kms"] = float(np.mean(iqr <= iqr_obs))
        sens[f"K_{k:g}_kms"] = row
    return dict(k_disfavoured_1pct_kms=k99, k_disfavoured_5pct_kms=k95, noise_sensitivity_added_after_first_run=sens,
                grid=[dict(k_kms=float(k), frac_iqr_as_small=float(f)) for k, f in zip(ks, frac) if k in (2, 4, 6, 8, 10, 12, 15, 20)])


def main():
    t_start = time.time()
    ic = json.loads((ROOT / "results/validation/tic116156680_image_checks_2026-11-30.json").read_text())
    eph = ic["ephemeris"]
    nbs = [s for s in ic["which_star"]["stars"] if s.get("capable") and s.get("label")]
    ids = [TARGET] + [int(s["source_id"]) for s in nbs]
    idl = ",".join(str(i) for i in ids)
    out = dict(tic=116156680, created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               script=str(Path(__file__).relative_to(ROOT)),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               client=UA["User-Agent"], esa_access="logged in with the user's ESA account (credentials not recorded)",
               target_gaia_dr3=TARGET, ephemeris=eph,
               neighbours=[dict(source_id=int(s["source_id"]), sep_arcsec=s["sep_arcsec"], g_mag=s["g_mag"],
                                needed_depth=s["needed_depth"], label=s["label"]) for s in nbs])
    # 1. availability
    av = {}
    for name, fn in (("ESA", esa), ("Heidelberg", heidelberg)):
        r = safe(fn, "SELECT table_name FROM tap_schema.tables WHERE schema_name = 'gaiadr4'")
        if r["status"] == "ok":
            names = sorted(x["table_name"] for x in r["rows"])
            av[name] = dict(status="ok", n_gaiadr4_tables=len(names),
                            has=dict((t, f"gaiadr4.{t}" in names) for t in
                                     ("gaia_source", "all_source_rvs", "vari_planetary_transit", "gaia_exoplanet_candidates",
                                      "nss_two_body_orbit", "vari_eclipsing_binary", "gaia_source_environment")))
        else:
            av[name] = r
    out["dr4_public"] = av
    # 2. target and neighbours
    out["dr3_to_dr4_match"] = safe(esa, f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({idl})")
    out["flags"] = safe(esa, f"SELECT source_id, non_single_star, phot_variable_flag, has_epoch_photometry, has_epoch_rv, "
                             f"has_epoch_rvs, has_epoch_astrometry, has_rvs, sea_env_flag FROM gaiadr4.all_source_flags "
                             f"WHERE source_id IN ({idl})")
    out["astrometry"] = safe(esa, f"SELECT source_id, ref_epoch, ra, dec, parallax, parallax_error, pmra, pmdec, "
                                  f"phot_g_mean_mag, ruwe, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, "
                                  f"astrometric_excess_noise, rv_nb_transits FROM gaiadr4.gaia_source WHERE source_id IN ({idl})")
    out["target_rvs"] = safe(esa, "SELECT source_id, radial_velocity_single, radial_velocity_single_error, rv_nb_transits, "
                                  "rv_nb_stat_transits, rv_nb_stat_transits_robust, rv_visibility_periods_used, "
                                  "rv_time_duration, rv_chisq_pvalue, rv_renormalised_gof, rv_uwe, rv_uwe_robust, "
                                  "rv_amplitude, rv_amplitude_robust, rv_min, rv_max, rv_min_robust, rv_max_robust, "
                                  "rv_median, rv_mad, rv_std_dev, rv_std_dev_robust, rv_interquartile_range, "
                                  "rv_interquartile_range_robust, rv_pc05_robust, rv_pc95_robust, rv_mean_of_errors, "
                                  "rv_mean_of_errors_robust, rv_mean_ccf_max_robust, rv_expected_sig_to_noise, "
                                  "rvs_spec_sig_to_noise, rv_template_teff, rv_assumed_sb2, fraction_double_lined, "
                                  "has_systemic_rv, scan_angle_signal_significance, grvs_mag "
                                  f"FROM gaiadr4.all_source_rvs WHERE source_id = {TARGET}")
    nss = {}
    for t in NSS_TABLES:
        nss[t] = safe(esa, f"SELECT * FROM gaiadr4.{t} WHERE source_id IN ({idl})")
        if nss[t]["status"] == "ok":   # keep the key columns only
            keep = ("source_id", "solution_type", "period", "period_error", "eccentricity", "significance",
                    "semi_amplitude_primary", "semi_amplitude_primary_error", "acceleration_ra", "acceleration_dec", "gof")
            nss[t]["rows"] = [{k: v for k, v in r.items() if k in keep} for r in nss[t]["rows"]]
    nss["nss_resolved_pair"] = safe(esa, "SELECT source_id, source_id_secondary, solution_type, separation "
                                         f"FROM gaiadr4.nss_resolved_pair WHERE source_id IN ({idl}) OR source_id_secondary IN ({idl})")
    out["non_single_star_tables"] = nss
    out["variability"] = dict(
        classifier=safe(esa, "SELECT source_id, classifier_name, classifier_best_class_name, classifier_best_class_prob "
                             f"FROM gaiadr4.vari_classifier_result WHERE source_id IN ({idl})"),
        eclipsing_binary=safe(esa, f"SELECT source_id, frequency, derived_primary_ecl_depth FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({idl})"),
        planetary_transit=safe(esa, f"SELECT * FROM gaiadr4.vari_planetary_transit WHERE source_id IN ({idl})"),
        exoplanet_candidates=safe(esa, f"SELECT * FROM gaiadr4.gaia_exoplanet_candidates WHERE source_id IN ({idl})"),
        target_summary=safe(esa, "SELECT source_id, std_dev_mag_g_fov, mad_mag_g_fov, iqr_mag_g_fov, min_mag_g_fov, "
                                 "max_mag_g_fov, abbe_mag_g_fov, time_duration_g_fov, in_vari_planetary_transit, "
                                 f"in_vari_flaring_star, in_vari_short_timescale FROM gaiadr4.vari_summary WHERE source_id = {TARGET}"))
    # 3. sources near the target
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
                sep = 3600 * np.hypot((s["ra"] - ra) * np.cos(np.radians(dec)), s["dec"] - dec)
                s["sep_arcsec"] = float(sep)
                near3 = [3600 * np.hypot((d["ra"] - s["ra"]) * np.cos(np.radians(dec)), d["dec"] - s["dec"]) for d in dr3c["rows"]]
                if s["source_id"] != TARGET and sep <= 5.0 and (not near3 or min(near3) > 1.0):
                    new5.append(s)
        env = safe(esa, "SELECT source_id, parent_source_id, ra, dec, phot_g_mean_mag, distance_to_parent_source, "
                        f"parent_env_flag, matched_to_parent FROM gaiadr4.gaia_source_environment WHERE parent_source_id = {TARGET} OR {circ(10)}")
        out["near_target"] = dict(dr4_within_10arcsec=dr4c, dr3_within_10arcsec=dr3c,
                                  new_dr4_sources_within_5arcsec=new5, environment_sources=env)
        # 4. transit / EB / exoplanet-candidate lists within 5 arcmin
        c5 = f"CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', {ra}, {dec}, {5 / 60.0}))=1"
        out["within_5arcmin"] = dict(
            planetary_transit=safe(esa, f"SELECT v.*, g.ra, g.dec, g.phot_g_mean_mag FROM gaiadr4.vari_planetary_transit AS v "
                                        f"JOIN gaiadr4.gaia_source AS g ON v.source_id = g.source_id WHERE {c5}"),
            eclipsing_binary=safe(esa, f"SELECT v.source_id, v.frequency, v.derived_primary_ecl_depth, g.phot_g_mean_mag "
                                       f"FROM gaiadr4.vari_eclipsing_binary AS v JOIN gaiadr4.gaia_source AS g "
                                       f"ON v.source_id = g.source_id WHERE {c5}"),
            exoplanet_candidates=safe(esa, f"SELECT e.*, g.phot_g_mean_mag FROM gaiadr4.gaia_exoplanet_candidates AS e "
                                           f"JOIN gaiadr4.gaia_source AS g ON e.source_id = g.source_id WHERE {c5}"))
    # 5. epoch data
    out["epoch_data"] = dict(rvs_single_target=datalink([TARGET], "EPOCH_PARAMETERS_RVS_SINGLE"),
                             photometry_13_stars=datalink(ids, "EPOCH_PHOTOMETRY"))
    # 6. indicative velocity bound
    rv = (out["target_rvs"].get("rows") or [None])[0]
    if rv:
        b = indicative_k_bound(rv["rv_interquartile_range_robust"], int(rv["rv_nb_stat_transits_robust"]),
                               int(rv["rv_visibility_periods_used"]))
        p = eph["period"]
        for key in ("k_disfavoured_1pct_kms", "k_disfavoured_5pct_kms"):
            if b[key] is not None:
                m = mass_for_k(b[key], p)
                b[key.replace("_kms", "_mass")] = dict(msun=m, mjup=m * 1047.6)
        b["k_for_0p08_msun_companion_kms"] = k_for_mass(0.08, p)
        b["k_for_13_mjup_companion_kms"] = k_for_mass(13 / 1047.6, p)
        b["note"] = ("summary-statistics bound under the stated assumptions (noise ignored, random phases per visibility "
                     "period, circular orbit, sin i = 1, host mass 0.424 Msun); not a fitted orbit")
        out["indicative_rv_bound"] = b
    out["query_log"] = LOG
    out["seconds"] = round(time.time() - t_start, 1)
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(dict(dr4_public=av, epoch=out["epoch_data"], rv=out.get("indicative_rv_bound")), indent=1, default=float)[:4000])
    print("wrote", OUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
