"""Scrambled-data controls for TIC 116156680: one image-photometry light curve of all seven sectors, a BLS search
calibrated against scrambled copies, and a secondary-eclipse scan over phase and duration.

Why: three photometric checks were defined for this analysis: using all data at once, checking how significant the 11.47-day signal is
against other periods, and checking for secondary eclipses at all phases, since eccentric binaries can put them far
from phase 0.5. A reviewer asked for one extraction across all sectors and for scrambled-data controls that break the
transit timing while keeping the noise, with the same search and event requirements for real data and controls.
Kunimoto et al. (2025, AJ 170, 280, Sect. V.4) did not use inverted TESS light curves (flare-like events in M dwarfs,
and scattered light that is not symmetric under inversion) and scrambled the order of orbits within sectors and of
sectors instead. Our own inverted control was dominated by one brightening, so it is not used here.

Rules, fixed before the first run:
1. Light curve: the released TESScut photometry of all seven sectors (2, 29, 69, 96, 105, 106, 107; 1.8-pixel
   aperture, flux_r1p8; frames as released, QUALITY = 0), prepared with the pipeline's prepare() and its defaults, as
   the original search prepared its data: 10-minute bins, 1-day running median without a transit mask, half-day edge
   trimming, clipping, per-sector MAD errors.
2. Search: the pipeline's search.periodogram from 0.5 d to min(30 d, half the observed days) on the 30-minute
   rebinned light curve, with the catalog density. Statistic: BLS S/N.
3. Event requirement, the same for real data and controls: a peak counts only if at least three of its events have
   in-transit data and no single event dominates (largest single-event S/N at most 0.8 of the combined S/N, LEO-Vetter's
   single-event threshold). Event and combined S/N are box estimates on the 30-minute light curve at the peak's BLS
   period, epoch and duration: out-of-transit weighted mean minus in-transit weighted mean, divided by the white-noise
   error of the in-transit mean. The 30 strongest distinct positive-depth peaks (harmonics merged with
   search.same_signal) are checked in order; a periodogram's statistic is the S/N of the strongest peak that passes.
4. Controls: 400 scrambled copies of the light curve, following Kunimoto et al. (2025): within each sector the order of
   its contiguous segments (orbits; split on gaps longer than 0.5 d) is randomly permuted, and the order of the seven
   sectors is randomly permuted. The pieces are laid out again in time with the original gaps (the k-th gap between
   pieces stays the k-th gap), so time sampling, cadences, noise, flares and systematics are kept, and the real dips
   move to times that no common period lines up. numpy default_rng(20261130); the same 400 scrambles serve rules 5
   and 6. An identity scramble is redrawn.
5. Search result: the real statistic is the S/N of the 11.47-day peak (the strongest positive-depth periodogram point
   within 0.1% of 11.4674163 d), if it passes rule 3. False-alarm estimate: (k + 1) / (N + 1), k = number of controls
   whose statistic is at least the real one. Reading: "significant" if the estimate is below 0.01, otherwise "not
   significant".
6. Secondary scan: published ephemeris (P = 11.4674163 d, T0 = 3199.03883 BTJD, T14 = 2.2246 h); the light curve of
   rule 1 without points within 1.5 T14 of each predicted mid-transit. Boxes of duration T14 x (0.5, 0.75, 1, 1.5, 2, 3)
   on a phase grid of step 0.25 x 0.5 T14 / P, wherever the box edge stays at least 1 T14 from mid-transit. Box S/N as
   in rule 3 but on the 10-minute data, with the same event requirement (events = orbits with data in the box). The
   real maximum over passing boxes is compared with the maxima of the same scan on the 400 scrambles of the same
   transit-removed light curve (points removed at their original times, then scrambled). Reading: "significant
   secondary" if the false-alarm estimate is below 0.01, otherwise "no significant secondary". Also reported: the
   strongest box, the box at phase 0.4345 with duration T14 (the earlier feature), and for each duration the median
   and 95th percentile over phases of the 3-sigma depth upper limit (depth + 3 sigma).
7. Nothing is changed after seeing the results. Any further run is labelled exploratory.

Output: results/validation/tic116156680_controls_2026-11-30.json and .png. Local files only; no network.
Run from the project root (about 10 minutes on 7 cores):
    scripts/guarded.sh .venv/bin/python scripts/tic116156680_controls.py
"""
from __future__ import annotations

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
from newstars.lightcurve import LightCurve, prepare, rebin  # noqa: E402
from newstars.search import periodogram, same_signal, stellar_density  # noqa: E402

CSV = ROOT / "public_release/tess-transit-signals/supplement/new_sectors/data"
OUT = ROOT / "results/validation/tic116156680_controls_2026-11-30"
SECTORS = [2, 29, 69, 96, 105, 106, 107]
P, T0, T14 = 11.4674163, 3199.03883, 2.224620888450813 / 24.0
STAR = dict(rad=0.429121, mass=0.423925)
N_CONTROLS, SEED, N_PEAKS, WORKERS = 400, 20261130, 30, 7
DUR_FACTORS = (0.5, 0.75, 1.0, 1.5, 2.0, 3.0)
SEC_FEATURE_PHASE = 0.4345


def tesscut_raw(s):
    c = pd.read_csv(CSV / f"TIC116156680_s{s:03d}_aperture.csv")
    n = len(c)
    return dict(sector=s, t=c["btjd"].to_numpy(float), f=c["flux_r1p8"].to_numpy(float),
                fraw=c["flux_r1p8"].to_numpy(float), fs=c["flux_r1p5"].to_numpy(float),
                fl=c["flux_r2p2"].to_numpy(float), x=np.zeros(n), y=np.zeros(n), q=np.zeros(n, int),
                cad=c["fits_row"].to_numpy(int))


def uniform_lc():
    return prepare([tesscut_raw(s) for s in SECTORS])


# ---------- scrambling (rule 4) ----------

def pieces(lc):
    """Per sector (in time order), the index arrays of its contiguous segments (gaps > 0.5 d)."""
    out = []
    for s in sorted(set(int(v) for v in lc.sector), key=lambda s: lc.t[lc.sector == s].min()):
        idx = np.flatnonzero(lc.sector == s)
        idx = idx[np.argsort(lc.t[idx])]
        breaks = np.flatnonzero(np.diff(lc.t[idx]) > 0.5) + 1
        out.append((s, np.split(idx, breaks)))
    return out


def draw_specs(lc, n, seed):
    rng = np.random.default_rng(seed)
    pcs = pieces(lc)
    specs = []
    while len(specs) < n:
        sector_order = rng.permutation(len(pcs))
        seg_orders = [rng.permutation(len(segs)) for _, segs in pcs]
        identity = (np.all(sector_order == np.arange(len(pcs)))
                    and all(np.all(o == np.arange(len(o))) for o in seg_orders))
        if not identity:
            specs.append((sector_order, seg_orders))
    return specs


def new_times(lc, spec):
    """Time stamps after reordering segments within sectors and the sectors themselves, gaps kept in place."""
    pcs = pieces(lc)
    sector_order, seg_orders = spec
    t = lc.t
    sector_gaps = [t[pcs[i + 1][1][0][0]] - t[pcs[i][1][-1][-1]] for i in range(len(pcs) - 1)]
    new_t = np.empty_like(t)
    cursor = t[pcs[0][1][0][0]]
    for k, i in enumerate(sector_order):
        segs = pcs[i][1]
        seg_gaps = [t[segs[j + 1][0]] - t[segs[j][-1]] for j in range(len(segs) - 1)]
        for m, j in enumerate(seg_orders[i]):
            idx = segs[j]
            new_t[idx] = t[idx] - t[idx[0]] + cursor
            cursor = new_t[idx[-1]] + (seg_gaps[m] if m < len(seg_gaps) else 0.0)
        if k < len(sector_gaps):
            cursor += sector_gaps[k]
    return new_t


def retimed(lc, t_new, keep=None):
    keep = np.ones(len(lc), bool) if keep is None else keep
    o = np.argsort(t_new[keep])
    sel = np.flatnonzero(keep)[o]
    return replace(lc, **{k: getattr(lc, k)[sel] for k in lc.__dataclass_fields__ if k != "t"}, t=t_new[sel])


# ---------- search with the event requirement (rules 2, 3, 5) ----------

def event_check(t, f, e, period, t0, dur):
    ph = ((t - t0) / period + 0.5) % 1.0 - 0.5
    inn = np.abs(ph) * period < 0.5 * dur
    if inn.sum() == 0 or (~inn).sum() == 0:
        return dict(n_events=0, mes=np.nan, max_ses=np.nan, passes=False)
    w = 1.0 / e**2
    mu_out = float(np.sum(w[~inn] * f[~inn]) / np.sum(w[~inn]))
    ep = np.round((t[inn] - t0) / period).astype(np.int64)
    _, inv = np.unique(ep, return_inverse=True)
    sw = np.bincount(inv, weights=w[inn])
    swf = np.bincount(inv, weights=w[inn] * f[inn])
    ses = (mu_out - swf / sw) * np.sqrt(sw)
    mes = float((mu_out - swf.sum() / sw.sum()) * np.sqrt(sw.sum()))
    passes = bool(len(sw) >= 3 and mes > 0 and ses.max() / mes <= 0.8)
    return dict(n_events=int(len(sw)), mes=mes, max_ses=float(ses.max()), passes=passes)


def distinct_peaks(period, snr, depth, n=N_PEAKS):
    score = np.where((depth > 0) & np.isfinite(snr), snr, -np.inf)
    order = np.argsort(score)[::-1]
    picked = []
    for i in order[:20000]:
        if not np.isfinite(score[i]):
            break
        if any(same_signal(period[i], period[j]) for j in picked):
            continue
        picked.append(int(i))
        if len(picked) >= n:
            break
    return picked


def search(lc, rho, keep_curve=False):
    t, f, e = rebin(lc, 30.0)
    pmax = min(30.0, 0.5 * lc.obs_days)
    dts = np.diff(t)
    min_dur = 2.0 * float(np.median(dts[dts < 0.1]))
    period, snr, depth, dur, t0 = periodogram(t, f, e, rho, 0.5, pmax, min_dur=min_dur)
    peaks = distinct_peaks(period, snr, depth)
    checked, stat = [], None
    for i in peaks:
        c = event_check(t, f, e, period[i], t0[i], dur[i])
        checked.append(dict(period=float(period[i]), snr=float(snr[i]), depth_ppm=float(depth[i] * 1e6),
                            duration_h=float(dur[i] * 24), same_as_11p47=bool(same_signal(period[i], P)), **c))
        if c["passes"] and stat is None:
            stat = float(snr[i])
    res = dict(statistic=stat, peaks=checked, pmax=pmax, n_periods=int(len(period)))
    if keep_curve:
        near = np.abs(period / P - 1) < 0.001
        k = np.flatnonzero(near)[np.nanargmax(np.where(depth[near] > 0, snr[near], -np.inf))]
        c = event_check(t, f, e, period[k], t0[k], dur[k])
        good = np.isfinite(snr)
        med = float(np.median(snr[good]))
        mad = 1.4826 * float(np.median(np.abs(snr[good] - med)))
        rank = next((n + 1 for n, i in enumerate(peaks) if same_signal(period[i], P)), None)
        res["signal"] = dict(period=float(period[k]), t0=float(t0[k]), snr=float(snr[k]),
                             sde=float((snr[k] - med) / mad), depth_ppm=float(depth[k] * 1e6),
                             duration_h=float(dur[k] * 24), rank_among_distinct_peaks=rank, **c)
        res["curve"] = (period, snr)
    return res


# ---------- secondary scan (rule 6) ----------

def transit_points(t):
    return np.abs((t - T0 + 0.5 * P) % P - 0.5 * P) < 1.5 * T14


def secondary_scan(t, f, e, full=False):
    w = 1.0 / e**2
    phase = ((t - T0) / P) % 1.0
    o = np.argsort(phase)
    ph, fs, ws, ts = phase[o], f[o], w[o], t[o]
    cw = np.r_[0.0, np.cumsum(ws)]
    cwf = np.r_[0.0, np.cumsum(ws * fs)]
    sw_all, swf_all = cw[-1], cwf[-1]
    step = 0.25 * 0.5 * T14 / P
    centers = np.arange(0.0, 1.0, step)
    boxes = []
    for fac in DUR_FACTORS:
        d = fac * T14
        h = 0.5 * d / P
        dist = np.minimum(centers, 1.0 - centers) * P - 0.5 * d
        cs = centers[dist >= T14]
        lo, hi = cs - h, cs + h
        a = np.searchsorted(ph, lo % 1.0, "left")
        b = np.searchsorted(ph, hi % 1.0, "right")
        wrap = (lo < 0) | (hi >= 1.0)
        sw = np.where(wrap, cw[-1] - cw[a] + cw[b], cw[b] - cw[a])
        swf = np.where(wrap, cwf[-1] - cwf[a] + cwf[b], cwf[b] - cwf[a])
        with np.errstate(invalid="ignore", divide="ignore"):
            mu_in = swf / sw
            mu_out = (swf_all - swf) / (sw_all - sw)
            depth = mu_out - mu_in
            sig = 1.0 / np.sqrt(sw)
        for c, aa, bb, wr, dp, sg in zip(cs, a, b, wrap, depth, sig):
            boxes.append((fac, c, aa, bb, wr, dp, sg))
    arr = np.array([(bx[0], bx[1], bx[5], bx[6]) for bx in boxes])
    snr = arr[:, 2] / arr[:, 3]
    order = np.argsort(np.where(np.isfinite(snr), snr, -np.inf))[::-1]
    best = None
    for n in order:
        fac, c, aa, bb, wr, dp, sg = boxes[n]
        if not np.isfinite(snr[n]):
            break
        idx = np.r_[np.arange(aa, len(ph)), np.arange(0, bb)] if wr else np.arange(aa, bb)
        mu_out = (swf_all - np.sum(ws[idx] * fs[idx])) / (sw_all - np.sum(ws[idx]))
        ep = np.round((ts[idx] - (T0 + c * P)) / P).astype(np.int64)
        _, inv = np.unique(ep, return_inverse=True)
        s1 = np.bincount(inv, weights=ws[idx])
        s2 = np.bincount(inv, weights=ws[idx] * fs[idx])
        ses = (mu_out - s2 / s1) * np.sqrt(s1)
        if len(s1) >= 3 and snr[n] > 0 and ses.max() / snr[n] <= 0.8:
            best = dict(snr=float(snr[n]), phase=float(c), duration_h=float(fac * T14 * 24),
                        depth_ppm=float(dp * 1e6), err_ppm=float(sg * 1e6), n_events=int(len(s1)),
                        max_ses_over_mes=float(ses.max() / snr[n]))
            break
    if not full:
        return best
    limits = {}
    for fac in DUR_FACTORS:
        m = arr[:, 0] == fac
        ul = (arr[m, 2] + 3.0 * arr[m, 3]) * 1e6
        limits[f"{fac:g}xT14"] = dict(duration_h=float(fac * T14 * 24), median_ppm=float(np.nanmedian(ul)),
                                      p95_ppm=float(np.nanpercentile(ul, 95)))
    m = arr[:, 0] == 1.0
    k = np.flatnonzero(m)[np.argmin(np.abs(arr[m, 1] - SEC_FEATURE_PHASE))]
    feature = dict(phase=float(arr[k, 1]), depth_ppm=float(arr[k, 2] * 1e6), err_ppm=float(arr[k, 3] * 1e6),
                   snr=float(snr[k]))
    return dict(best=best, upper_limits_3sigma=limits, phase_04345_T14=feature, grid=arr, snr=snr)


# ---------- workers ----------

_BASE = {}


def _init(lc, rho):
    _BASE["lc"], _BASE["rho"] = lc, rho


def _control(args):
    k, spec = args
    lc, rho = _BASE["lc"], _BASE["rho"]
    t_new = new_times(lc, spec)
    scr = retimed(lc, t_new)
    s = search(scr, rho)
    keep = ~transit_points(lc.t)
    scr2 = retimed(lc, t_new, keep)
    sec = secondary_scan(scr2.t, scr2.f, scr2.e)
    return dict(k=k, statistic=s["statistic"], top_peak=s["peaks"][0] if s["peaks"] else None,
                secondary=sec)


def fap(stats, real):
    v = np.array([np.nan if s is None else s for s in stats], float)
    v = np.where(np.isfinite(v), v, -np.inf)
    k = int(np.sum(v >= real))
    return k, (k + 1) / (len(v) + 1)


def plot(real, real_sec, controls, fap_search, fap_sec):
    fig, ax = plt.subplots(2, 2, figsize=(10, 7.2))
    period, snr = real["curve"]
    a = ax[0, 0]
    a.plot(period, snr, color="#1f5fa8", lw=0.4, rasterized=True)
    cs = np.array([c["statistic"] if c["statistic"] is not None else np.nan for c in controls])
    a.axhline(np.nanpercentile(cs, 99), color="0.4", ls="--", lw=0.8, label="99th percentile of scrambled controls")
    s = real["signal"]
    a.annotate(f"11.47 d: S/N {s['snr']:.1f}", xy=(s["period"], s["snr"]), xytext=(s["period"] * 1.3, s["snr"] + 0.5),
               fontsize=8, color="#c0392b", arrowprops=dict(arrowstyle="->", color="#c0392b", lw=0.8))
    a.set_xscale("log"); a.set_xlabel("period (days)", fontsize=8); a.set_ylabel("BLS S/N", fontsize=8)
    a.set_xticks([0.5, 1, 2, 5, 10, 20, 30]); a.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "30"])
    a.set_title("(a) Seven sectors, one image-photometry extraction", fontsize=9, loc="left")
    a.legend(fontsize=7, frameon=False, loc="upper left")
    b = ax[0, 1]
    b.hist(cs[np.isfinite(cs)], bins=30, color="0.6")
    b.axvline(s["snr"], color="#c0392b", lw=1.5)
    b.set_xlabel("strongest qualifying peak, BLS S/N", fontsize=8); b.set_ylabel("scrambled copies", fontsize=8)
    b.set_title(f"(b) {len(cs)} scrambled copies: {fap_search[0]} reach the real S/N", fontsize=9, loc="left")
    c = ax[1, 0]
    grid, ssnr = real_sec["grid"], real_sec["snr"]
    for fac in DUR_FACTORS:
        m = grid[:, 0] == fac
        c.plot(grid[m, 1], ssnr[m], lw=0.6, label=f"{fac * T14 * 24:.1f} h")
    secs = np.array([x["secondary"]["snr"] if x["secondary"] else np.nan for x in controls])
    c.axhline(np.nanpercentile(secs, 99), color="0.4", ls="--", lw=0.8)
    c.axvline(0.5, color="k", ls=":", lw=0.6); c.axvline(SEC_FEATURE_PHASE, color="#c0392b", ls=":", lw=0.6)
    c.set_xlabel("orbital phase (transit at 0)", fontsize=8); c.set_ylabel("box S/N (dimming)", fontsize=8)
    c.set_title("(c) Secondary-eclipse scan, six durations", fontsize=9, loc="left")
    c.legend(fontsize=6.5, frameon=False, ncol=3, loc="lower left")
    d = ax[1, 1]
    d.hist(secs[np.isfinite(secs)], bins=30, color="0.6")
    if real_sec["best"]:
        d.axvline(real_sec["best"]["snr"], color="#c0392b", lw=1.5)
    d.set_xlabel("strongest qualifying box, S/N", fontsize=8); d.set_ylabel("scrambled copies", fontsize=8)
    d.set_title(f"(d) Secondary scan maxima: {fap_sec[0]} of {len(secs)} reach the real one", fontsize=9, loc="left")
    for a_ in ax.flat:
        a_.tick_params(labelsize=7)
    fig.suptitle("TIC 116156680: search and secondary scan against scrambled copies (Kunimoto et al. 2025 method)",
                 fontsize=10, x=0.06, ha="left")
    fig.tight_layout()
    fig.savefig(OUT.with_suffix(".png"), dpi=150)


def main():
    t_start = time.time()
    rho = stellar_density(STAR)
    lc = uniform_lc()
    real = search(lc, rho, keep_curve=True)
    keep = ~transit_points(lc.t)
    real_sec = secondary_scan(lc.t[keep], lc.f[keep], lc.e[keep], full=True)
    print(f"real: {len(lc)} points, sectors {sorted(set(int(s) for s in lc.sector))}; 11.47 d S/N "
          f"{real['signal']['snr']:.2f} (passes {real['signal']['passes']}); strongest secondary "
          f"{real_sec['best']}", flush=True)
    specs = draw_specs(lc, N_CONTROLS, SEED)
    ctx = mp.get_context("spawn")
    with ctx.Pool(WORKERS, initializer=_init, initargs=(lc, rho)) as pool:
        controls = []
        for n, r in enumerate(pool.imap_unordered(_control, list(enumerate(specs)), chunksize=2), 1):
            controls.append(r)
            if n % 25 == 0:
                print(f"  {n}/{N_CONTROLS} controls, {time.time() - t_start:.0f} s", flush=True)
    controls.sort(key=lambda r: r["k"])
    sig = real["signal"]
    real_stat = sig["snr"] if sig["passes"] else None
    fap_search = fap([c["statistic"] for c in controls], real_stat) if real_stat is not None else (None, None)
    sec_real = real_sec["best"]["snr"] if real_sec["best"] else -np.inf
    fap_sec = fap([c["secondary"]["snr"] if c["secondary"] else None for c in controls], sec_real)
    out = dict(
        tic=116156680, created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        script=str(Path(__file__).relative_to(ROOT)),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        light_curve=dict(n_points=int(len(lc)), sectors=sorted(set(int(s) for s in lc.sector)),
                         obs_days=float(lc.obs_days), pieces=[(int(s), len(segs)) for s, segs in pieces(lc)]),
        search=dict(signal=sig, statistic_real=real_stat, strongest_qualifying_real=real["statistic"],
                    peaks=real["peaks"][:10], n_periods=real["n_periods"], pmax=real["pmax"],
                    controls_n=len(controls), controls_reaching_real=fap_search[0], false_alarm_estimate=fap_search[1],
                    controls_percentiles={p: float(np.nanpercentile(
                        [c["statistic"] if c["statistic"] is not None else np.nan for c in controls], p))
                        for p in (50, 90, 99)},
                    reading=None if fap_search[1] is None else
                    ("significant" if fap_search[1] < 0.01 else "not significant")),
        secondary=dict(best=real_sec["best"], phase_04345_T14=real_sec["phase_04345_T14"],
                       upper_limits_3sigma=real_sec["upper_limits_3sigma"], controls_reaching_real=fap_sec[0],
                       false_alarm_estimate=fap_sec[1],
                       controls_percentiles={p: float(np.nanpercentile(
                           [c["secondary"]["snr"] if c["secondary"] else np.nan for c in controls], p))
                           for p in (50, 90, 99)},
                       reading="significant secondary" if fap_sec[1] < 0.01 else "no significant secondary"),
        controls=[dict(k=c["k"], statistic=c["statistic"], top_peak=c["top_peak"], secondary=c["secondary"])
                  for c in controls],
        seconds=round(time.time() - t_start, 1))
    OUT.with_suffix(".json").write_text(json.dumps(out, indent=1, default=float))
    plot(real, real_sec, controls, fap_search, fap_sec)
    print("search:", out["search"]["reading"], "| FA estimate", out["search"]["false_alarm_estimate"],
          "| controls reaching:", fap_search[0])
    print("secondary:", out["secondary"]["reading"], "| best", real_sec["best"], "| FA estimate",
          out["secondary"]["false_alarm_estimate"])
    print("wrote", OUT.with_suffix(".json").relative_to(ROOT), "and .png")


if __name__ == "__main__":
    main()
