"""Three requested checks for TIC 147362670 (2 December 2026), made as for TIC 116156680 on 30 November
(scripts/tic116156680_periodogram.py and scripts/tic116156680_controls.py, whose functions are imported unchanged).

Why: these three photometric checks were defined for this analysis for TIC 116156680: use all data simultaneously; check how significant the
signal is at the detected period compared with other signals over a wide range of periods (a periodogram); check all
possible secondary eclipses, even far from phase 0.5, since stellar binaries can have large eccentricity. The same checks
are made here for TIC 147362670 (bright K/M search; P = 9.2531 d; seen in the unused sectors 109-110; SURVIVES the
converged stage with seeds 7, 1, 2) before anything about it is shown to anyone.

Rules, fixed before the first run (2 December 2026, about 18:10 CET):
1. Light curve U (primary): one TESScut image-photometry extraction of all six sectors with data (6, 7, 33, 87, 109, 110):
   15x15-pixel cutouts read into memory (frames with QUALITY = 0), 1.8-pixel aperture around the TIC position, sky = the
   median of the pixels beyond 3.5 px, as in scripts/new_sectors_test.py; cadence numbers from the frame times; prepared
   with the pipeline's prepare() and its defaults, as the original search prepared its data (10-minute bins, 1-day running
   median without a transit mask, half-day edge trimming, clipping, per-sector MAD errors).
2. Glitch rule. Written after two consecutive unflagged points at 0.80 and 0.67 of the normal flux were found in sector 110
   of the LEO-Vetter inputs (BTJD 4360.267-4360.277, 4.3 d from any predicted transit); declared before any result of this
   script. Runs of consecutive points more than 10 MAD from the sector median (either direction) that last at most 30
   minutes from the start of the first point to the end of the last are removed, in every light curve here and before
   scrambling. The pipeline's preparation already removes isolated single-point dips; a stellar eclipse on this star at a
   period of days lasts hours, so no eclipse can be removed this way. Every removed run is listed with time and phase.
3. Periodograms (first and second requested checks): the pipeline's search.periodogram (BLS, durations from the catalog density
   M/R^3), 0.5 d to min(30 d, half the observed days), on the 30-minute rebinned light curve; SDE as in the search. Run on
   (i) the QLP light curves of the four searched sectors with the pipeline's preparation (what the search saw); (ii) QLP 6,
   7, 33, 87 plus TESScut 109 and 110 (all data at once, as in LEO-Vetter run B); (iii) light curve U. For each: S/N, SDE
   and rank among distinct peaks (harmonics merged with search.same_signal, positive depth) of the strongest point within
   0.1% of the converged period, and the strongest unrelated peak, with the event requirement of rule 4.
4. Scrambled-data controls on U (Kunimoto et al. 2025, same code as for TIC 116156680): 400 scrambles (order of orbits
   within sectors and of sectors permuted, gaps kept), numpy default_rng(20261202). Event requirement for real data and
   controls: at least three events with in-transit data and no single event above 0.8 of the combined S/N; the 30 strongest
   distinct peaks are checked in order. False-alarm estimate (k + 1)/(N + 1); "significant" if below 0.01.
5. Secondary scan (third requested check) on U: converged ephemeris (seed-7 medians: P, T0, T14) with points within 1.5 T14 of
   each predicted transit removed; boxes of T14 x (0.5, 0.75, 1, 1.5, 2, 3) at all phases (step 0.125 T14/P) wherever the box
   edge stays at least 1 T14 from the transit; the same event requirement; the strongest real box against the maxima of the
   same scan on the 400 scrambles. "significant secondary" if the false-alarm estimate is below 0.01. Also reported: the box
   at phase 0.5 with duration T14, and for each duration the median and 95th percentile over phase of the 3-sigma depth
   limit (depth + 3 sigma).
6. Nothing is changed after seeing the results; any further run is labelled exploratory.

Also written, for the LEO-Vetter runs of scripts/tic147362670_leo_vetter_more.py, to the folder given by --leo-out (which
holds the inputs of scripts/tic147362670_leo_inputs.py): runC.csv, light curve U prepared with the transits masked over
2.4 search durations and rule 2 applied; runB2_new.csv, run B's TESScut part with rule 2 applied.

Output: results/validation/tic147362670_requested_checks_2026-12-02.json and .png. Images and light curves are read into memory
only. Run from the project root:
    scripts/guarded.sh .venv/bin/python scripts/tic147362670_requested_checks.py --leo-out <scratch folder>
"""
from __future__ import annotations

import argparse
import hashlib
import json
import multiprocessing as mp
import sys
import time
from dataclasses import replace
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import tic116156680_controls as C  # noqa: E402
from newstars.lightcurve import prepare  # noqa: E402
from newstars.search import same_signal, stellar_density  # noqa: E402

TIC = 147362670
OUT = ROOT / "results/validation/tic147362670_requested_checks_2026-12-02"
QLP_SECTORS, NEW_SECTORS = [6, 7, 33, 87], [109, 110]
N_CONTROLS, SEED, WORKERS = 400, 20261202, 5
GLITCH_MAD, GLITCH_MAX_D = 10.0, 30.0 / 1440.0


def ephemeris():
    fp = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())["fit_prior"]
    cand = {int(c["tic"]): c for c in json.loads((ROOT / "results/bright_km100/candidates.json").read_text())}[TIC]
    arch = json.loads((ROOT / "results/bright_km100/vet/TIC147362670_archive_status_2026-12-02.json").read_text())
    row = arch.get("tic_row") or {}
    return dict(P=fp["period"]["median"], T0=fp["t0"]["median"], T14=fp["t14_hours"]["median"] / 24.0,
                search_dur=float(cand["duration"]), ra=float(cand["ra"]), dec=float(cand["dec"]),
                rad=float(row["rad"]), mass=float(row["mass"]))


def set_constants(eph):
    """Point the imported functions of tic116156680_controls at this star (module globals, read at call time)."""
    C.P, C.T0, C.T14 = eph["P"], eph["T0"], eph["T14"]
    C.SEC_FEATURE_PHASE = 0.5


def tesscut_raw(s, ra, dec):
    from newstars import pixels

    c = pixels.fetch_cutout(ra, dec, s)
    t, flux = c["t"], c["flux"]
    ny, nx = flux.shape[1:]
    tx, ty = c["wcs"].all_world2pix([[ra, dec]], 0)[0]
    yy, xx = np.mgrid[:ny, :nx]
    r = np.hypot(xx - tx, yy - ty)
    sky = np.median(flux[:, r > 3.5], axis=1)
    phot = {rad: (flux[:, r <= rad] - sky[:, None]).sum(axis=1) for rad in (1.5, 1.8, 2.2)}
    dt = float(np.median(np.diff(t)))
    cad = np.round((t - t[0]) / dt).astype(np.int64)
    n = len(t)
    del c, flux
    return dict(sector=s, t=t, f=phot[1.8], fraw=phot[1.8], fs=phot[1.5], fl=phot[2.2], x=np.zeros(n), y=np.zeros(n),
                q=np.zeros(n, int), cad=cad), dict(sector=s, n_frames=n, cadence_s=round(dt * 86400.0, 1),
                                                    target_pixel=[float(tx), float(ty)])


def subset(lc, keep):
    return replace(lc, **{k: getattr(lc, k)[keep] for k in lc.__dataclass_fields__})


def glitch_rule(t, f, sector, dt, P, T0):
    """Rule 2. Returns (keep mask, list of removed runs, list of long runs kept)."""
    keep = np.ones(len(t), bool)
    removed, kept_long = [], []
    for s in np.unique(sector):
        idx = np.flatnonzero(sector == s)
        idx = idx[np.argsort(t[idx])]
        r = f[idx]
        med = np.median(r)
        mad = 1.4826 * np.median(np.abs(r - med))
        out = np.abs(r - med) > GLITCH_MAD * mad
        if not out.any():
            continue
        pos = np.flatnonzero(out)
        for run in np.split(pos, np.flatnonzero(np.diff(pos) > 1) + 1):
            ii = idx[run]
            span = float(t[ii[-1]] - t[ii[0]] + dt[ii[-1]])
            ph = float(((t[ii].mean() - T0) / P) % 1.0)
            info = dict(sector=int(s), t_first=float(t[ii[0]]), t_last=float(t[ii[-1]]), n_points=int(len(ii)),
                        span_min=round(span * 1440.0, 1), flux=[round(float(v), 5) for v in f[ii]],
                        mad_ppm=round(float(mad) * 1e6, 1), phase=round(ph, 4))
            if span <= GLITCH_MAX_D + 1e-3:
                keep[ii] = False
                removed.append(info)
            else:
                kept_long.append(info)
    return keep, removed, kept_long


def clean(lc, P, T0):
    keep, removed, kept_long = glitch_rule(lc.t, lc.f, lc.sector, lc.dt, P, T0)
    return subset(lc, keep), dict(removed_runs=removed, long_runs_kept=kept_long, n_removed=int((~keep).sum()))


def periodogram_summary(label, lc, rho, P):
    res = C.search(lc, rho, keep_curve=True)
    sig = res["signal"]
    unrelated = next((p for p in res["peaks"] if not same_signal(p["period"], P)), None)
    unrelated_passing = next((p for p in res["peaks"] if not same_signal(p["period"], P) and p["passes"]), None)
    rename = lambda d: {("same_as_candidate" if k == "same_as_11p47" else k): v for k, v in d.items()}  # noqa: E731
    out = dict(label=label, n_points=int(len(lc)), sectors=sorted(set(int(s) for s in lc.sector)),
               obs_days=float(lc.obs_days), n_periods=res["n_periods"], pmax=res["pmax"], signal=sig,
               strongest_qualifying_snr=res["statistic"],
               strongest_unrelated=rename(unrelated) if unrelated else None,
               strongest_unrelated_passing=rename(unrelated_passing) if unrelated_passing else None,
               top_peaks=[rename(p) for p in res["peaks"][:10]])
    print(f"{label}: {len(lc)} points; {P:.4f} d S/N {sig['snr']:.2f} SDE {sig['sde']:.2f} rank "
          f"{sig['rank_among_distinct_peaks']} passes {sig['passes']}; strongest unrelated "
          f"{unrelated['period'] if unrelated else None} S/N {unrelated['snr'] if unrelated else None}", flush=True)
    return out, res["curve"]


def _init(lc, rho, eph):
    set_constants(eph)
    C._init(lc, rho)


def plot(curves, pg, real_sec, controls, fap_search, fap_sec, eph):
    fig, ax = plt.subplots(2, 3, figsize=(14, 7.6))
    cs = np.array([c["statistic"] if c["statistic"] is not None else np.nan for c in controls])
    titles = {"i": "(a) QLP, sectors 6, 7, 33, 87 (what the search saw)",
              "ii": "(b) QLP 6-87 + TESScut 109, 110 (all data)",
              "iii": "(c) One TESScut extraction, all six sectors"}
    for a, key in zip(ax[0], ("i", "ii", "iii")):
        period, snr = curves[key]
        a.plot(period, snr, color="#1f5fa8", lw=0.4, rasterized=True)
        s = pg[key]["signal"]
        a.annotate(f"{eph['P']:.3f} d: S/N {s['snr']:.1f}, SDE {s['sde']:.1f}", xy=(s["period"], s["snr"]),
                   xytext=(s["period"] * 1.25, s["snr"] + 0.6), fontsize=8, color="#c0392b",
                   arrowprops=dict(arrowstyle="->", color="#c0392b", lw=0.8))
        if key == "iii":
            a.axhline(np.nanpercentile(cs, 99), color="0.4", ls="--", lw=0.8,
                      label="99th percentile, scrambled copies")
            a.legend(fontsize=7, frameon=False, loc="upper left")
        a.set_xscale("log"); a.set_xlabel("period (days)", fontsize=8); a.set_ylabel("BLS S/N", fontsize=8)
        a.set_xticks([0.5, 1, 2, 5, 10, 20, 30]); a.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "30"])
        a.set_title(titles[key], fontsize=9, loc="left")
    b = ax[1, 0]
    b.hist(cs[np.isfinite(cs)], bins=30, color="0.6")
    b.axvline(pg["iii"]["signal"]["snr"], color="#c0392b", lw=1.5)
    b.set_xlabel("strongest qualifying peak, BLS S/N", fontsize=8); b.set_ylabel("scrambled copies", fontsize=8)
    b.set_title(f"(d) {len(cs)} scrambled copies of (c): {fap_search[0]} reach the real S/N", fontsize=9, loc="left")
    c = ax[1, 1]
    grid, ssnr = real_sec["grid"], real_sec["snr"]
    for fac in C.DUR_FACTORS:
        m = grid[:, 0] == fac
        c.plot(grid[m, 1], ssnr[m], lw=0.6, label=f"{fac * eph['T14'] * 24:.1f} h")
    secs = np.array([x["secondary"]["snr"] if x["secondary"] else np.nan for x in controls])
    c.axhline(np.nanpercentile(secs, 99), color="0.4", ls="--", lw=0.8)
    c.axvline(0.5, color="k", ls=":", lw=0.6)
    c.set_xlabel("orbital phase (transit at 0)", fontsize=8); c.set_ylabel("box S/N (dimming)", fontsize=8)
    c.set_title("(e) Secondary-eclipse scan, all phases, six durations", fontsize=9, loc="left")
    c.legend(fontsize=6.5, frameon=False, ncol=3, loc="lower left")
    d = ax[1, 2]
    d.hist(secs[np.isfinite(secs)], bins=30, color="0.6")
    if real_sec["best"]:
        d.axvline(real_sec["best"]["snr"], color="#c0392b", lw=1.5)
    d.set_xlabel("strongest qualifying box, S/N", fontsize=8); d.set_ylabel("scrambled copies", fontsize=8)
    d.set_title(f"(f) Secondary maxima: {fap_sec[0]} of {len(secs)} copies reach the real one", fontsize=9, loc="left")
    for a_ in ax.flat:
        a_.tick_params(labelsize=7)
    fig.suptitle(f"TIC {TIC}: periodograms with all data, scrambled controls and an all-phase secondary scan",
                 fontsize=10.5, x=0.05, ha="left")
    fig.tight_layout()
    fig.savefig(OUT.with_suffix(".png"), dpi=150)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--leo-out", type=Path, required=True)
    a = ap.parse_args()
    t_start = time.time()
    from converged_stage import _patient_cutouts
    from newstars.pipeline import load_raw

    _patient_cutouts()
    eph = ephemeris()
    set_constants(eph)
    P, T0 = eph["P"], eph["T0"]
    rho = stellar_density(dict(rad=eph["rad"], mass=eph["mass"]))
    qlp, qlp_fail = load_raw(TIC, QLP_SECTORS)
    tc, tc_info = {}, []
    for s in QLP_SECTORS + NEW_SECTORS:
        tc[s], info = tesscut_raw(s, eph["ra"], eph["dec"])
        tc_info.append(info)
        print(f"TESScut sector {s}: {info['n_frames']} frames, {info['cadence_s']} s", flush=True)
    lcs, cleaning = {}, {}
    for key, raws in (("i", qlp), ("ii", qlp + [tc[s] for s in NEW_SECTORS]),
                      ("iii", [tc[s] for s in QLP_SECTORS + NEW_SECTORS])):
        lcs[key], cleaning[key] = clean(prepare(raws), P, T0)
    # LEO-Vetter inputs (rule 2 applied)
    mask = (P, T0, 2.4 * eph["search_dur"])
    lcm, cleaning["runC_masked"] = clean(prepare([tc[s] for s in QLP_SECTORS + NEW_SECTORS], window_days=1.0,
                                                  transit_mask=mask), P, T0)
    pd.DataFrame(dict(t=lcm.t, f=lcm.f, e=lcm.e, sector=lcm.sector)).to_csv(a.leo_out / "runC.csv", index=False)
    b = pd.read_csv(a.leo_out / "runB_new.csv")
    keep, rem, longk = glitch_rule(b.t.to_numpy(), b.f.to_numpy(), b.sector.to_numpy(),
                                   np.full(len(b), 10.0 / 1440.0), P, T0)
    b[keep].to_csv(a.leo_out / "runB2_new.csv", index=False)
    cleaning["runB2_new"] = dict(removed_runs=rem, long_runs_kept=longk, n_removed=int((~keep).sum()))
    for k, v in cleaning.items():
        print(f"glitch rule on {k}: removed {v['n_removed']} points in {len(v['removed_runs'])} runs; "
              f"long runs kept: {len(v['long_runs_kept'])}", flush=True)
    del tc, qlp
    pg, curves = {}, {}
    for key in ("i", "ii", "iii"):
        pg[key], curves[key] = periodogram_summary(key, lcs[key], rho, P)
    lc = lcs["iii"]
    keep_sec = ~C.transit_points(lc.t)
    real_sec = C.secondary_scan(lc.t[keep_sec], lc.f[keep_sec], lc.e[keep_sec], full=True)
    print(f"secondary scan, real: {real_sec['best']}", flush=True)
    specs = C.draw_specs(lc, N_CONTROLS, SEED)
    ctx = mp.get_context("spawn")
    with ctx.Pool(WORKERS, initializer=_init, initargs=(lc, rho, dict(eph))) as pool:
        controls = []
        for n, r in enumerate(pool.imap_unordered(C._control, list(enumerate(specs)), chunksize=2), 1):
            controls.append(r)
            if n % 25 == 0:
                print(f"  {n}/{N_CONTROLS} controls, {time.time() - t_start:.0f} s", flush=True)
    controls.sort(key=lambda r: r["k"])
    sig = pg["iii"]["signal"]
    real_stat = sig["snr"] if sig["passes"] else None
    fap_search = C.fap([c["statistic"] for c in controls], real_stat) if real_stat is not None else (None, None)
    sec_real = real_sec["best"]["snr"] if real_sec["best"] else -np.inf
    fap_sec = C.fap([c["secondary"]["snr"] if c["secondary"] else None for c in controls], sec_real)
    pct = lambda v: {p: float(np.nanpercentile(v, p)) for p in (50, 90, 99)}  # noqa: E731
    stats = [c["statistic"] if c["statistic"] is not None else np.nan for c in controls]
    secs = [c["secondary"]["snr"] if c["secondary"] else np.nan for c in controls]
    out = dict(
        tic=TIC, created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        script=str(Path(__file__).relative_to(ROOT)),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        imported_functions=dict(script="scripts/tic116156680_controls.py",
                                sha256=hashlib.sha256((ROOT / "scripts/tic116156680_controls.py").read_bytes()).hexdigest()),
        ephemeris=dict(period=P, t0_btjd=T0, t14_hours=eph["T14"] * 24.0, search_duration_days=eph["search_dur"],
                       source="results/converged_bright_cloud/seed7/TIC147362670.json fit_prior medians"),
        star=dict(rad=eph["rad"], mass=eph["mass"], rho_solar=rho), qlp_download_failures=qlp_fail,
        tesscut=tc_info, glitch_rule=cleaning, periodograms=pg,
        controls_search=dict(statistic_real=real_stat, controls_n=len(controls), controls_reaching_real=fap_search[0],
                             false_alarm_estimate=fap_search[1], controls_percentiles=pct(stats),
                             reading=None if fap_search[1] is None else
                             ("significant" if fap_search[1] < 0.01 else "not significant")),
        secondary=dict(best=real_sec["best"], phase_0p5_T14=real_sec["phase_04345_T14"],
                       upper_limits_3sigma=real_sec["upper_limits_3sigma"], controls_reaching_real=fap_sec[0],
                       false_alarm_estimate=fap_sec[1], controls_percentiles=pct(secs),
                       reading="significant secondary" if fap_sec[1] < 0.01 else "no significant secondary"),
        controls=[dict(k=c["k"], statistic=c["statistic"], secondary=c["secondary"],
                       top_peak=None if c["top_peak"] is None else
                       {("same_as_candidate" if k == "same_as_11p47" else k): v for k, v in c["top_peak"].items()})
                  for c in controls],
        seconds=round(time.time() - t_start, 1))
    OUT.with_suffix(".json").write_text(json.dumps(out, indent=1, default=float))
    plot(curves, pg, real_sec, controls, fap_search, fap_sec, eph)
    print("search controls:", out["controls_search"]["reading"], "| FA estimate", fap_search[1],
          "| controls reaching:", fap_search[0])
    print("secondary:", out["secondary"]["reading"], "| best", real_sec["best"], "| FA estimate", fap_sec[1])
    print("wrote", OUT.with_suffix(".json").relative_to(ROOT), "and .png")


if __name__ == "__main__":
    main()
