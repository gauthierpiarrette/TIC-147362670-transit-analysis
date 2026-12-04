"""External status of a TESS target in public archives, as of the day it is run (step 1 of the vet-candidate skill).

    .venv/bin/python .claude/skills/vet-candidate/scripts/archive_status.py --tic <TIC> --depth-ppm <ppm>

Generalized on 1 December 2026 from an earlier single-target script, which a helper agent wrote that day. It is
read-only against remote archives (local output is written):
- it queries public archives with a generic client name, never the user's;
- it keeps every download in memory;
- it writes one JSON file, by default results/validation/tic<TIC>_archive_status_<YYYY-MM-DD>.json, and refuses to
  overwrite.

Target. The TIC row comes from MAST. The Gaia DR3 source is the TIC's Gaia ID when it matches in position (after
proper motion) and in G; otherwise the nearest source within 10 arcsec that matches. All cone and box queries use the
Gaia DR3 position (epoch 2016).

Queries:
- ExoFOP-TESS: the target page (JSON), and the full TOI and CTOI lists (any entry within 10 arcmin).
- NASA Exoplanet Archive TAP: the TOI table by TIC, and the TOI and planet tables in a box of about 9 x 18 arcmin. These
  are box queries because the archive's cone queries were blocked by Cloudflare.
- SIMBAD TAP, objects within 3 arcmin: CDS, then the CfA mirror when CDS does not answer.
- MAST:
  - the star's observations and products, including any public DV products.
  - the SPOC TCE bulk catalogs of every single- and multi-sector run that includes a sector in which the star has SPOC
    2-minute or 20-second data, streamed line by line. Without those observations in the query response, the catalog
    scan is skipped. This is not a comprehensive search of internal mission pipeline reports.
- Gaia DR3, from the ARI Heidelberg TAP mirror (the ESA archive was unreliable around DR4):
  - the target's binarity and RV-variability columns, and its variability class;
  - eclipsing binaries within 5 arcmin, and two-body orbits;
  - every source within 150 arcsec, with the eclipse depth it would need to produce the dip if all its light fell in the
    aperture. That depth uses TESS magnitudes estimated from G and BP-RP (Stassun et al. 2019), so it rests on catalog
    brightness.
- VizieR, CfA mirror, within 150 arcsec: TESS EBs (Prsa+ 2022), ZTF periodic variables (Chen+ 2020), VSX, WDS.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
import time
from pathlib import Path

import requests

from archive_io import csv_rows, json_safe, mast_rows, vizier_tables

UA = {"User-Agent": "generic-archive-client/1.0"}
# Default: the Heidelberg mirror. VET_GAIA_TAP overrides it (2 Dec 2026: during the DR4 changeover Heidelberg answered
# HTTP 400 to DR3 queries and ESA's https://gea.esac.esa.int/tap-server/tap/sync worked). The server used is recorded.
GAIA_TAP = __import__("os").environ.get("VET_GAIA_TAP", "https://gaia.ari.uni-heidelberg.de/tap/sync")
S = requests.Session()
S.headers.update(UA)
T: dict = {}          # the target: tic, gaia_id, ra, dec (Gaia DR3, epoch 2016), depth


def sep_arcsec(ra1, de1, ra2, de2):
    ra1, de1, ra2, de2 = map(math.radians, (ra1, de1, ra2, de2))
    c = math.sin(de1) * math.sin(de2) + math.cos(de1) * math.cos(de2) * math.cos(ra1 - ra2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c)))) * 3600.0


def sexa(s: str, hours: bool) -> float:
    sign = -1.0 if s.strip().startswith("-") else 1.0
    a, b, c = (abs(float(x)) for x in s.split(":"))
    return sign * (a + b / 60 + c / 3600) * (15.0 if hours else 1.0)


def tap_csv(url: str, query: str, lang: str = "ADQL") -> list[dict]:
    r = S.post(url, data={"REQUEST": "doQuery", "LANG": lang, "FORMAT": "csv", "QUERY": query}, timeout=180)
    return csv_rows(r)


def mast_call(service: str, params: dict) -> list[dict]:
    return mast_rows(S, service, params)


# ---------- target ----------

def resolve_target(tic: int) -> dict:
    rows = mast_call("Mast.Catalogs.Filtered.Tic", {"columns": "*", "filters": [{"paramName": "ID", "values": [str(tic)]}]})
    if not rows:
        raise RuntimeError(f"TIC {tic} not found at MAST")
    row = rows[0]
    ra0, de0 = float(row["ra"]), float(row["dec"])            # TIC positions are at epoch 2000
    g_tic = float(row["GAIAmag"]) if row.get("GAIAmag") not in (None, "") else float("nan")
    cols = "source_id, ra, dec, pmra, pmdec, phot_g_mean_mag"

    def matches(x) -> bool:
        cosd = math.cos(math.radians(float(x["dec"])))
        pmra = float(x["pmra"] or 0.0)
        pmdec = float(x["pmdec"] or 0.0)
        ra00 = float(x["ra"]) - pmra * 16.0 / 3.6e6 / cosd
        de00 = float(x["dec"]) - pmdec * 16.0 / 3.6e6
        g = float(x["phot_g_mean_mag"]) if x["phot_g_mean_mag"] else float("nan")
        return sep_arcsec(ra0, de0, ra00, de00) < 2.0 and (math.isnan(g_tic) or math.isnan(g) or abs(g - g_tic) < 1.0)

    cand = []
    if row.get("GAIA") not in (None, ""):
        cand = [x for x in tap_csv(GAIA_TAP, f"SELECT {cols} FROM gaiadr3.gaia_source WHERE source_id = {int(row['GAIA'])}")
                if matches(x)]
    how = "TIC Gaia ID"
    if not cand:
        how = "nearest matching source within 10 arcsec"
        cand = [x for x in tap_csv(GAIA_TAP, f"SELECT {cols}, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra0}, {de0}))*3600 "
                                             f"AS sep FROM gaiadr3.gaia_source WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), "
                                             f"CIRCLE('ICRS', {ra0}, {de0}, {10 / 3600})) ORDER BY sep") if matches(x)]
    if not cand:
        raise RuntimeError(f"no Gaia DR3 source matches TIC {tic}")
    if len(cand) != 1:
        raise RuntimeError(f"ambiguous Gaia DR3 match for TIC {tic}: {len(cand)} sources; resolve manually")
    g = cand[0]
    return dict(tic=tic, gaia_id=int(g["source_id"]), ra=float(g["ra"]), dec=float(g["dec"]), gaia_match=how,
                tic_row={k: row.get(k) for k in ("Tmag", "GAIA", "GAIAmag", "Teff", "rad", "e_rad", "mass", "e_mass", "d",
                                                  "contratio", "disposition", "duplicate_id")})


# ---------- archives ----------

def exofop() -> dict:
    tic, ra, dec = T["tic"], T["ra"], T["dec"]
    out: dict = {}
    response = S.get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json", timeout=120)
    response.raise_for_status()
    t = response.json()
    if not isinstance(t, dict) or not isinstance(t.get("basic_info"), dict):
        raise RuntimeError("ExoFOP target response has no basic_info object")
    out["target_page"] = dict(url=f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}",
                              tois=t.get("tois"), ctois=t.get("ctois"), imaging=t.get("imaging"),
                              spectroscopy=t.get("spectroscopy"), time_series=t.get("time_series"), files=t.get("files"),
                              stellar_companions=t.get("stellar_companions"),
                              star_names=(t.get("basic_info") or {}).get("star_names"),
                              tic_contamination_ratio=(t.get("basic_info") or {}).get("tic_contamination_ratio"))
    toi = csv_rows(S.get("https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv",
                         timeout=300), required=("RA", "Dec", "TIC ID", "TOI"))
    near, unlocalized = [], 0
    for x in toi:
        try:
            s = sep_arcsec(ra, dec, sexa(x["RA"], True), sexa(x["Dec"], False))
        except (ValueError, KeyError, TypeError):
            s = float("nan")
        if not math.isfinite(s):
            unlocalized += 1
        if s < 600 or x.get("TIC ID", "").strip() == str(tic):
            near.append(dict(toi=x["TOI"], tic=x["TIC ID"], sep_arcsec=round(s, 1), period=x.get("Period (days)")))
    out["toi_list"] = dict(n_rows=len(toi), latest_alert=max((x.get("Date TOI Alerted (UTC)", "") for x in toi), default=None),
                           within_10_arcmin_or_same_tic=near, n_unlocalized_rows=unlocalized)
    ctoi = csv_rows(S.get("https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv",
                          timeout=300), required=("RA", "Dec", "TIC ID", "CTOI"))
    near, unlocalized = [], 0
    for x in ctoi:
        try:
            s = sep_arcsec(ra, dec, float(x["RA"]), float(x["Dec"]))
        except (ValueError, KeyError, TypeError):
            s = float("nan")
        if not math.isfinite(s):
            unlocalized += 1
        if s < 600 or x.get("TIC ID", "").strip() == str(tic):
            near.append(dict(ctoi=x["CTOI"], tic=x["TIC ID"], sep_arcsec=round(s, 1), period=x.get("Period (days)")))
    out["ctoi_list"] = dict(n_rows=len(ctoi), latest_lastmod=max((x.get("CTOI lastmod", "") for x in ctoi), default=None),
                            within_10_arcmin_or_same_tic=near, n_unlocalized_rows=unlocalized)
    if out["toi_list"]["n_unlocalized_rows"] or out["ctoi_list"]["n_unlocalized_rows"]:
        out["status"] = "partial"
        out["coverage_note"] = "Rows without usable coordinates were checked by TIC only, not proximity"
    return out


def nexsci() -> dict:
    tic, ra, dec = T["tic"], T["ra"], T["dec"]
    base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    hw = 0.15 / max(math.cos(math.radians(dec)), 0.05)       # about 9 arcmin of true angle in RA
    lo, hi = (ra - hw) % 360, (ra + hw) % 360
    ra_clause = f"ra between {lo:.4f} and {hi:.4f}" if lo <= hi else f"(ra >= {lo:.4f} or ra <= {hi:.4f})"
    box = f"({ra_clause}) and dec between {max(-90, dec - 0.15):.4f} and {min(90, dec + 0.15):.4f}"

    def q(sql):
        r = S.get(base, params={"query": sql, "format": "csv"}, timeout=120)
        fields = [column.strip().split()[-1] for column in sql.split(" from ")[0][7:].split(",")]
        return csv_rows(r, required=fields)

    return dict(toi_by_tic=q(f"select toi,tid,tfopwg_disp,pl_orbper from toi where tid={tic}"),
                toi_in_box=q(f"select toi,tid,ra,dec,pl_orbper from toi where {box}"),
                planets_in_box=q(f"select pl_name,hostname,tic_id,ra,dec,pl_orbper from pscomppars where {box}"),
                toi_table=q("select count(*) as n, max(rowupdate) as last_update from toi"),
                box=box)


def simbad() -> dict:
    ra, dec = T["ra"], T["dec"]
    query = ("SELECT b.main_id, b.otype, b.sp_type, b.nbref, DISTANCE(POINT('ICRS', b.ra, b.dec), "
             f"POINT('ICRS', {ra}, {dec}))*3600 AS sep FROM basic AS b WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), "
             f"CIRCLE('ICRS', {ra}, {dec}, 0.05)) = 1 ORDER BY sep")
    errors = []
    for url in ("https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.harvard.edu/simbad/sim-tap/sync"):
        try:
            return dict(server=url, within_3_arcmin=tap_csv(url, query), errors=errors)
        except Exception as exc:  # noqa: BLE001 - try the mirror
            errors.append(f"{url}: {repr(exc)[:160]}")
    return dict(status="error", server=None, within_3_arcmin=None, errors=errors)


def mast() -> dict:
    tic = T["tic"]
    obs = mast_call("Mast.Caom.Filtered", {"columns": "obsid,obs_id,provenance_name,sequence_number,t_exptime",
                                           "filters": [{"paramName": "target_name", "values": [str(tic)]},
                                                       {"paramName": "obs_collection", "values": ["TESS", "HLSP"]}]})
    short = sorted({int(o["sequence_number"]) for o in obs
                    if o["provenance_name"] == "SPOC" and o.get("t_exptime") and float(o["t_exptime"]) < 200})
    products, dv = [], []
    for o in obs:
        for p in mast_call("Mast.Caom.Products", {"obsid": o["obsid"]}):
            name = str(p.get("productFilename", ""))
            products.append(name)
            if re.search(r"_dv[rtms]\.|dvr|dvt|dvs|dvm", name):
                dv.append(name)
    tce = []
    if short:
        response = S.get("https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html", timeout=120)
        response.raise_for_status()
        page = response.text
        files = sorted(set(re.findall(r'href="(/missions/tess/catalogs/tce/[^"]+_dvr-tcestats\.csv)"', page)))
        if not files:
            raise RuntimeError("SPOC TCE index contains no recognized catalog links")
        for path in files:
            m = re.search(r"-s(\d{4})-s(\d{4})_dvr", path)
            if not m:
                continue
            lo, hi = int(m.group(1)), int(m.group(2))
            if not any(lo <= s <= hi for s in short):
                continue
            rows, hits = 0, []
            with S.get("https://archive.stsci.edu" + path, stream=True, timeout=600) as r:
                r.raise_for_status()
                r.encoding = r.encoding or "utf-8"
                lines = (line for line in r.iter_lines(decode_unicode=True) if line and not line.startswith("#"))
                reader = csv.DictReader(lines)
                if "ticid" not in (reader.fieldnames or []):
                    raise RuntimeError(f"TCE catalog has no ticid column: {path}")
                for row in reader:
                    if None in row or any(v is None for v in row.values()):
                        raise RuntimeError(f"Malformed TCE catalog row: {path}")
                    rows += 1
                    if row["ticid"].strip() == str(tic):
                        hits.append(row)
            tce.append(dict(file=path.rsplit("/", 1)[1], sectors=f"{lo}-{hi}", n_tces=rows, matches=hits))
            time.sleep(0.2)
    return dict(observations=[dict(obs_id=o["obs_id"], provenance=o["provenance_name"], sector=o["sequence_number"],
                                   exptime=o["t_exptime"]) for o in obs],
                spoc_short_cadence_sectors=short,
                tce_note=("No short-cadence SPOC observations returned; bulk TCE search not performed" if not short
                          else "Only linked public SPOC catalogs overlapping the returned sectors were searched"),
                scope_note="Absence of a public match does not establish a pipeline rejection or discovery priority",
                n_products=len(products), dv_products=dv, tce_catalogs=tce,
                tce_catalogs_with_match=[t["file"] for t in tce if t["matches"]])


def gaia() -> dict:
    gid, ra, dec, depth = T["gaia_id"], T["ra"], T["dec"], T["depth"]
    cols = ("source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, ruwe, astrometric_excess_noise, "
            "astrometric_excess_noise_sig, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, ipd_frac_odd_win, "
            "non_single_star, duplicated_source, radial_velocity, radial_velocity_error, rv_nb_transits, rv_chisq_pvalue, "
            "rv_renormalised_gof, rv_amplitude_robust, grvs_mag, phot_variable_flag, vbroad, vbroad_error")
    out = dict(server=GAIA_TAP)
    out["target"] = tap_csv(GAIA_TAP, f"SELECT {cols} FROM gaiadr3.gaia_source WHERE source_id = {gid}")
    out["vari_classifier"] = tap_csv(GAIA_TAP, "SELECT best_class_name, best_class_score, classifier_name FROM "
                                               f"gaiadr3.vari_classifier_result WHERE source_id = {gid}")
    out["vari_summary"] = tap_csv(GAIA_TAP, "SELECT num_selected_g_fov, std_dev_mag_g_fov, range_mag_g_fov, "
                                            "in_vari_rotation_modulation, in_vari_eclipsing_binary, in_vari_planetary_transit "
                                            f"FROM gaiadr3.vari_summary WHERE source_id = {gid}")
    out["nss_two_body_orbit"] = tap_csv(GAIA_TAP, f"SELECT nss_solution_type FROM gaiadr3.nss_two_body_orbit WHERE source_id = {gid}")
    out["eclipsing_binaries_within_5_arcmin"] = tap_csv(
        GAIA_TAP, "SELECT e.source_id, e.frequency, g.phot_g_mean_mag, DISTANCE(POINT('ICRS', g.ra, g.dec), "
                  f"POINT('ICRS', {ra}, {dec}))*3600 AS sep FROM gaiadr3.vari_eclipsing_binary AS e JOIN gaiadr3.gaia_source AS g "
                  f"ON g.source_id = e.source_id WHERE 1 = CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', {ra}, {dec}, 0.0833))")
    cone = tap_csv(GAIA_TAP, "SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, ruwe, ipd_frac_multi_peak, "
                             f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec}))*3600 AS sep FROM gaiadr3.gaia_source "
                             f"WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.041667)) ORDER BY sep")

    def tmag(g, bprp):  # Stassun et al. (2019), eq. 1; G - 0.43 without a colour
        if bprp in ("", None):
            return g - 0.43
        c = float(bprp)
        return g - 0.00522555 * c**3 + 0.0891337 * c**2 - 0.633923 * c + 0.0324473

    target = next(x for x in cone if int(x["source_id"]) == gid)
    t0 = tmag(float(target["phot_g_mean_mag"]), target["bp_rp"])
    rows = []
    for x in cone:
        if int(x["source_id"]) == gid:
            continue
        g = float(x["phot_g_mean_mag"]) if x["phot_g_mean_mag"] else float("nan")
        xra, xde = float(x["ra"]), float(x["dec"])
        pa = math.degrees(math.atan2((xra - ra) * math.cos(math.radians(dec)), xde - dec)) % 360
        dt = tmag(g, x["bp_rp"]) - t0
        rows.append(dict(source_id=x["source_id"], sep_arcsec=round(float(x["sep"]), 1), pa_deg=round(pa, 1), g=g,
                         bp_rp=x["bp_rp"] or None, parallax=x["parallax"] or None, ruwe=x["ruwe"] or None,
                         dtmag_est=round(dt, 2), eclipse_needed_if_all_light_in_aperture=round(depth * 10 ** (0.4 * dt), 4)))
    out["neighbours_within_150_arcsec"] = rows
    out["neighbours_able_if_fully_in_aperture"] = [r for r in rows if r["eclipse_needed_if_all_light_in_aperture"] <= 1.0]
    out["neighbours_brightness_unknown"] = [r for r in rows if not math.isfinite(r["dtmag_est"])]
    out["neighbour_note"] = ("Approximate screening only: depth times estimated target/neighbor flux ratio. "
                             "This ignores the neighbor contribution to total flux, target throughput, PRF, sky "
                             "subtraction and color-calibration validity. It cannot exclude a source. Missing "
                             "brightness is unknown, not incapable.")
    return out


def vizier() -> dict:
    ra, dec = T["ra"], T["dec"]
    base = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    out = {}
    for name, cat in (("tess_ebs_prsa2022", "J/ApJS/258/16"), ("ztf_periodic_chen2020", "J/ApJS/249/18"),
                      ("vsx", "B/vsx/vsx"), ("wds", "B/wds/wds")):
        r = S.get(base, params={"-source": cat, "-c": f"{ra} {dec}", "-c.rs": 150, "-out.max": 50, "-out.add": "_r"}, timeout=120)
        tables = vizier_tables(r)
        out[name] = dict(catalog=cat, http_status=r.status_code, n=sum(len(t["rows"]) for t in tables),
                         possibly_truncated=any(len(t["rows"]) >= 50 for t in tables),
                         raw_tsv=r.text, tables=tables)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tic", type=int, required=True)
    ap.add_argument("--depth-ppm", type=float, required=True,
                    help="transit depth used for the neighbour eclipse depths (the fitted or measured core depth)")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    if args.tic <= 0 or not math.isfinite(args.depth_ppm) or not 0 < args.depth_ppm < 1e6:
        ap.error("--tic must be positive and --depth-ppm must be finite and between 0 and 1,000,000")
    out = args.out or Path(f"results/validation/tic{args.tic}_archive_status_{time.strftime('%Y-%m-%d')}.json")
    if out.exists():
        sys.exit(f"{out} exists; choose another --out (results are never overwritten)")
    T.update(resolve_target(args.tic), depth=args.depth_ppm * 1e-6)
    print(f"TIC {T['tic']} = Gaia DR3 {T['gaia_id']} ({T['gaia_match']}), RA {T['ra']:.5f} Dec {T['dec']:.5f}", flush=True)
    res = dict(tic=T["tic"], gaia_dr3=str(T["gaia_id"]), gaia_match=T["gaia_match"], tic_row=T["tic_row"],
               depth_ppm_used=args.depth_ppm, run_utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), post_hoc=True,
               client=UA["User-Agent"], script=".claude/skills/vet-candidate/scripts/archive_status.py",
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               archive_io_sha256=hashlib.sha256(Path(__file__).with_name("archive_io.py").read_bytes()).hexdigest())
    for name, fn in (("exofop", exofop), ("nasa_exoplanet_archive", nexsci), ("simbad", simbad), ("gaia_dr3", gaia),
                     ("vizier", vizier), ("mast", mast)):
        start = time.time()
        try:
            res[name] = fn()
            res[name].setdefault("status", "ok")
        except Exception as exc:  # noqa: BLE001 - record the failure, carry on
            res[name] = dict(status="error", error=repr(exc)[:300])
        print(f"{name}: {res[name]['status']} ({time.time() - start:.0f} s)", flush=True)
    services = ("exofop", "nasa_exoplanet_archive", "simbad", "gaia_dr3", "vizier", "mast")
    res["failed_services"] = [name for name in services if res[name]["status"] != "ok"]
    res["status"] = "partial" if res["failed_services"] else "complete"
    res["scope_note"] = "Dated archive lookup; match periods/epochs manually. Errors are unknown, not no matches."
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x") as handle:
        json.dump(json_safe(res), handle, indent=1, allow_nan=False)
    print("Archive status:", res["status"], "| failed services:", res["failed_services"])
    print("->", out)


if __name__ == "__main__":
    main()
