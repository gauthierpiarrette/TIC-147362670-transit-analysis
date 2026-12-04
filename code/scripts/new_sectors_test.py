"""Out-of-sample check of a candidate in TESS sectors that played no part in finding it (parameterized, 2 Dec 2026).

    .venv/bin/python scripts/new_sectors_test.py --tic 147362670 --run results/bright_km100 --old 6 7 33 87 --new 109 110

A copy of scripts/new_sectors_check.py (TIC 116156680, 30 November 2026) with the star, ephemeris and sectors as
arguments; the measurement and the decision rule are unchanged. The ephemeris is the fit_prior posterior median of the
star's stress record (<run>/stress/TIC<id>.json); the measurement window is the search duration of its candidates.json
entry. The prediction and rule were written down before the new sectors were opened:
results/validation/bright_new_sectors_prediction_2026-12-02.md.

Each predicted transit is measured with image photometry (newstars.pixels.aperture_depths: 1.8-pixel aperture, sky
beyond 3.5 pixels, a line plus a step fitted to every transit). The depth is compared with the same measurement in the
old sectors, and its noise is taken from the same measurement repeated at shifted times in the new sectors.

Decision rule (as in new_sectors_check.py):
  seen          new depth >= 3 sigma above zero and within 2 sigma of the old depth
  contradicted  new depth < 2 sigma above zero and more than 3 sigma below the old depth
  inconclusive  otherwise
sigma is the larger of the formal error and the robust scatter of the shifted-time controls.

Differences from new_sectors_check.py: no reproduction step (there is no saved odd/even image test to reproduce);
TESScut downloads are retried patiently (converged_stage._patient_cutouts; only the download is repeated); the figure's
vertical range follows the expected depth. Cutouts are read into memory only. Refuses to overwrite its outputs.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from newstars import code_fingerprint, pixels  # noqa: E402

G: dict = {}


def combined(rows: np.ndarray) -> tuple[float, float, int]:
    if len(rows) == 0:
        return float("nan"), float("nan"), 0
    w = 1.0 / rows[:, 3] ** 2
    return float((rows[:, 2] * w).sum() / w.sum()), float(w.sum() ** -0.5), len(rows)


def depths(cuts: list[dict], period: float, t0: float) -> np.ndarray:
    rows = [pixels.aperture_depths(c, G["ra"], G["dec"], period, t0, G["dur"]) for c in cuts]
    return np.concatenate(rows) if rows else np.zeros((0, 4))


def control_depths(cuts: list[dict], period: float, t0: float) -> np.ndarray:
    out = []
    dur = G["dur"]
    for sh in np.arange(5.0 * dur, period - 5.0 * dur, dur):
        d, _, n = combined(depths(cuts, period, t0 + sh))
        if n:
            out.append(d)
    return np.array(out)


def robust_std(x: np.ndarray) -> float:
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def photometry(cut: dict) -> tuple[np.ndarray, np.ndarray]:
    t, flux = cut["t"], cut["flux"]
    ny, nx = flux.shape[1:]
    tx, ty = cut["wcs"].all_world2pix([[G["ra"], G["dec"]]], 0)[0]
    yy, xx = np.mgrid[:ny, :nx]
    r = np.hypot(xx - tx, yy - ty)
    sky = np.median(flux[:, r > 3.5], axis=1)
    return t, (flux[:, r <= 1.8] - sky[:, None]).sum(axis=1)


def flatten(t: np.ndarray, f: np.ndarray) -> np.ndarray:
    P, T0, T14 = G["period"], G["t0"], G["t14"]
    order = np.argsort(t)
    t, f = t[order], f[order]
    phase = ((t - T0 + 0.5 * P) % P) - 0.5 * P
    keep = np.abs(phase) > 1.5 * T14
    tk, fk = t[keep], f[keep]
    lo, hi = np.searchsorted(tk, t - 0.5), np.searchsorted(tk, t + 0.5)
    rel = np.full(len(t), np.nan)
    for i in range(len(t)):
        if hi[i] - lo[i] >= 20:
            rel[i] = f[i] / np.median(fk[lo[i]:hi[i]]) - 1.0
    out = np.full(len(t), np.nan)
    out[order] = rel
    return out


def plot(path: Path, panels, expect_ppm: float, title: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    P, T0, T14 = G["period"], G["t0"], G["t14"]
    span = max(3.0 * T14 * 24, 3.0)
    fig, axes = plt.subplots(1, len(panels), figsize=(10, 4), sharey=True)
    for ax, (ttl, t, rel) in zip(np.atleast_1d(axes), panels):
        hours = (((t - T0 + 0.5 * P) % P) - 0.5 * P) * 24.0
        m = np.isfinite(rel) & (np.abs(hours) < span)
        ax.scatter(hours[m], rel[m] * 1e6, s=2, color="0.75", rasterized=True)
        edges = np.arange(-span, span + 1e-4, max(T14 * 24 / 6.0, 0.2))
        idx = np.digitize(hours[m], edges)
        bx, by, be = [], [], []
        for k in range(1, len(edges)):
            v = rel[m][idx == k] * 1e6
            if len(v) >= 4:
                bx.append(0.5 * (edges[k - 1] + edges[k])); by.append(v.mean()); be.append(v.std(ddof=1) / np.sqrt(len(v)))
        ax.errorbar(bx, by, yerr=be, fmt="o", ms=4, color="#1f3a5f", elinewidth=0.8)
        ax.axvspan(-0.5 * T14 * 24, 0.5 * T14 * 24, color="#f2d7d5", alpha=0.5, lw=0)
        ax.axhline(0.0, color="0.4", lw=0.8)
        ax.axhline(-expect_ppm, color="#b03a2e", lw=0.8, ls="--")
        ax.set_title(ttl, fontsize=9)
        ax.set_xlabel("Hours from predicted mid-transit")
        lim = max(1500.0, 4.0 * abs(expect_ppm))
        ax.set_ylim(-lim, 0.8 * lim)
    np.atleast_1d(axes)[0].set_ylabel("Relative flux (ppm), image photometry")
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tic", type=int, required=True)
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--old", type=int, nargs="+", required=True)
    ap.add_argument("--new", type=int, nargs="+", required=True)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--prediction", default="results/validation/bright_new_sectors_prediction_2026-12-02.md")
    a = ap.parse_args()
    out_json = a.out or Path(f"results/validation/TIC{a.tic}_new_sectors_2026-12-02.json")
    if out_json.exists():
        sys.exit(f"{out_json} exists; refusing to overwrite")
    rec = json.loads((a.run / "stress" / f"TIC{a.tic}.json").read_text())
    cand = {int(c["tic"]): c for c in json.loads((a.run / "candidates.json").read_text())}[a.tic]
    fp = rec["fit_prior"]
    G.update(ra=float(cand["ra"]), dec=float(cand["dec"]), period=float(fp["period"]["median"]), t0=float(fp["t0"]["median"]),
             dur=float(cand["duration"]), t14=float(fp["t14_hours"]["median"]) / 24.0)
    from converged_stage import _patient_cutouts

    _patient_cutouts()
    start = time.time()
    print(f"code {code_fingerprint()}; TIC {a.tic}; P {G['period']} T0 {G['t0']} dur {G['dur']}", flush=True)
    cuts, sectors = {}, {}
    for s in a.old + a.new:
        try:
            c = pixels.fetch_cutout(G["ra"], G["dec"], s)
        except Exception as exc:  # noqa: BLE001
            sectors[s] = dict(error=repr(exc)[:300])
            print(f"sector {s}: FAILED {exc!r}", flush=True)
            continue
        if c is None:
            sectors[s] = dict(error="no data")
            continue
        cuts[s] = c
        sectors[s] = dict(camera=c["camera"], ccd=c["ccd"], n_frames=int(len(c["t"])),
                          btjd_first=float(c["t"].min()), btjd_last=float(c["t"].max()))
        print(f"sector {s}: {len(c['t'])} frames, camera {c['camera']} ccd {c['ccd']}", flush=True)
    old = [cuts[s] for s in a.old if s in cuts]
    new = [cuts[s] for s in a.new if s in cuts]
    P, T0 = G["period"], G["t0"]
    ev_old = depths(old, P, T0)
    d_old, e_old, n_old = combined(ev_old)
    ctrl_old = control_depths(old, P, T0)
    s_old = max(e_old, robust_std(ctrl_old)) if len(ctrl_old) else e_old
    ev_new = depths(new, P, T0) if new else np.zeros((0, 4))
    d_new, e_new, n_new = combined(ev_new)
    ctrl_new = control_depths(new, P, T0) if new else np.array([])
    s_new = max(e_new, robust_std(ctrl_new)) if len(ctrl_new) else e_new
    snr_new = d_new / s_new if n_new else float("nan")
    shortfall = (d_old - d_new) / float(np.hypot(s_old, s_new)) if n_new else float("nan")
    if not n_new:
        verdict = "no data"
    elif snr_new >= 3.0 and abs(shortfall) <= 2.0:
        verdict = "seen"
    elif snr_new < 2.0 and shortfall > 3.0:
        verdict = "contradicted"
    else:
        verdict = "inconclusive"
    transits = [dict(sector=int(r[0]), epoch=int(r[1]), predicted_btjd=float(T0 + r[1] * P),
                     depth_ppm=float(r[2] * 1e6), err_ppm=float(r[3] * 1e6)) for r in ev_new]
    res = dict(
        tic=a.tic, created_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"), code=code_fingerprint(),
        prediction_file=a.prediction,
        ephemeris=dict(period=P, t0=T0, source=f"{a.run}/stress/TIC{a.tic}.json fit_prior posterior median"),
        duration_days=G["dur"], aperture_pix=1.8, sky_inner_pix=3.5, sectors=sectors,
        old=dict(sectors=a.old, n_transits=n_old, depth_ppm=d_old * 1e6, formal_err_ppm=e_old * 1e6,
                 control_scatter_ppm=robust_std(ctrl_old) * 1e6 if len(ctrl_old) else None, n_controls=int(len(ctrl_old)),
                 sigma_ppm=s_old * 1e6),
        new=dict(sectors=a.new, n_transits=n_new, transits=transits, depth_ppm=d_new * 1e6, formal_err_ppm=e_new * 1e6,
                 control_scatter_ppm=robust_std(ctrl_new) * 1e6 if len(ctrl_new) else None, n_controls=int(len(ctrl_new)),
                 sigma_ppm=s_new * 1e6, snr=snr_new,
                 controls_at_or_above=int((ctrl_new >= d_new).sum()) if len(ctrl_new) else None),
        shortfall_sigma=shortfall, verdict=verdict,
        rule="seen: new >= 3 sigma and within 2 sigma of old; contradicted: new < 2 sigma and > 3 sigma below old; else inconclusive",
        seconds=round(time.time() - start, 1))
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps({k: res[k] for k in ("old", "new", "shortfall_sigma", "verdict")}, indent=2), flush=True)
    panels = []
    for ttl, group, secs in ((f"Sectors {', '.join(map(str, a.old))} (searched)", old, a.old),
                             (f"Sectors {', '.join(map(str, a.new))} (new, unused)", new, a.new)):
        if group:
            t = np.concatenate([photometry(c)[0] for c in group])
            rel = np.concatenate([flatten(*photometry(c)) for c in group])
            panels.append((ttl, t, rel))
    plot(out_json.with_suffix(".png"), panels, d_old * 1e6,
         f"TIC {a.tic} at the fixed ephemeris (P {P:.5f} d); dashed: depth from the searched sectors; verdict: {verdict}")
    print(f"figure: {out_json.with_suffix('.png')}", flush=True)


if __name__ == "__main__":
    main()
