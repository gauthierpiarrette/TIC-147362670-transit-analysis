"""Injection calibration of the image test for TIC 147362670: can the TESS images tell which star is dimming?
(2 December 2026, evening)

Why: the converged stage's image test (newstars.pixels.localise + assess_sources, frozen code a882f422e29c) prefers the
target: the missing light fits a star at the target's position with dchi2 75.4, against 41.2 for Gaia DR3
2947768237159283072 (G 13.8, 27.1", would need eclipses of 1.3%), a margin of 34.2. That margin is nominal. LEO-Vetter's
pixel test could not exclude four neighbours at 16-29", and ZTF had only two points at the right times. This test
measures how often the same code, run on the real images with a fake dip planted on a given star, gives a margin as
favourable to the target as the real one.

Rules, fixed before the first run:
1. Images: TESScut 15 x 15 cutouts of the sectors the real test used (6, 7, 33, 87), frames with QUALITY = 0, read once
   into memory (newstars.pixels.fetch_cutout, with the patient retry of scripts/converged_stage.py).
2. Reproduction first: the unchanged code on the real images, with the inputs of the real run (Gaia cone 1.6', visible
   neighbours, the stress ephemeris P = 9.2530297 d, T0 = 2217.8749115, duration 0.13879243 d, depth 396.885 ppm).
   It must reproduce the converged record's target dchi2 and the margins of the five neighbours below to within 0.5;
   otherwise the script stops and nothing else is run.
3. Real dips removed: frames within 1.0 T14 (T14 = 3.6185 h) of every real mid-transit are dropped from the cubes
   before any injection, so no real signal enters fake events or the noise images.
4. Fake times: N = 100 fake ephemerides, the same set for every source, model and amplitude (numpy
   default_rng(20261202)): period P x U(0.92, 1.08), epoch T0 + U(0, P'). Each run calls the unchanged
   pixels.localise and pixels.assess_sources with that fake ephemeris and the real duration, neighbours and depth. To
   save time the bootstrap count of localise_sector, which only sets centroid errors and does not enter dchi2, is 30
   instead of 300.
5. Injected dip: during each fake transit (trapezoid, T14 = 3.6185 h, T23 = 3.4611 h) every frame loses L x M(x, y),
   where M is the image of the chosen star (unit total) and L the light it loses. Positions: Gaia position mapped
   through each sector's WCS plus the target's registration shift, exactly as assess_sources places stars.
   - Image models: (A) the code's own model, a pixel-integrated Gaussian with the target's fitted width in that
     sector; (B) the real image of the target in that sector (median out-of-transit frame, sky = median of pixels
     beyond 5 px, negatives set to 0), shifted to the star's position with a cubic spline; (C) as A but 1.3 times
     wider, for the target and the 27.1" star only.
   - Amplitudes: "equal light", L = the target's measured flux loss in the reproduction (flux_loss_ppm) x the target's
     reference flux (ref_amp) in that sector; "equal dip", L multiplied by f_target / f_star, the fractions of model A
     inside a 1.8-pixel aperture on the target (the aperture in which sectors 109-110 showed the dip), which is the
     light a star off the aperture's centre must lose to make the same dip. The target gets "equal light" only.
6. Sources: the target, and the five neighbours with eclipse depths below 60% or the best real fit:
   2947768237159283072 (27.1", G 13.8, 1.3%), 2947768275818563072 (28.6", G 16.3, 13%), 2947768443318315008 (37.4",
   G 15.9, 9%), 2947768340239109632 (16.3", G 17.8, 51%), 2947768340239109888 (28.8", G 17.9, 56%; best real fit).
   Also N runs with nothing injected.
7. For neighbour k, model m, amplitude a: p = (number of runs with margin(target - k) >= the real margin of k + number
   of failed runs + 1) / (N + 1). Failed runs (an exception, or k or the target not fitted in any sector) count as
   reaching the real margin.
   - "excluded as the source": p < 0.01 for every model and amplitude;
   - "disfavoured": p < 0.05 for every model and amplitude, but not excluded;
   - "not excluded": otherwise.
8. Checks reported beside the reading:
   - target injections: the fraction of runs with margin(target - k) >= the real margin of k (how ordinary the real
     result is if the target is the source), and how often the target wins;
   - neighbour injections: how often the code names the injected star as the source (power);
   - runs with nothing injected: how often the target's dchi2 reaches the real 75.4.
   If target injections reach the real margins less than 5% of the time, the reading is reported as "model
   inadequate" for that neighbour, whatever p is.
9. Limits stated in advance: the injections pass through the same images and code but not through every instrumental
   effect; model B is the target's own image and may differ from the image of a star 1-2 pixels away; Gaia positions
   are used for every star. Even "excluded" leaves blends with sources too faint or too close for Gaia.
10. Nothing is changed after seeing the results; further runs are labelled exploratory.

Output: results/validation/tic147362670_image_calibration_2026-12-02.json and .png. Images are held in memory only.
Run from the project root:
    scripts/guarded.sh .venv/bin/python scripts/tic147362670_image_calibration.py [--workers 5]
"""
from __future__ import annotations

import argparse
import functools
import hashlib
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import ndimage  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from newstars import pixels  # noqa: E402

OUT = ROOT / "results/validation/tic147362670_image_calibration_2026-12-02"
TIC = 147362670
SECTORS = [6, 7, 33, 87]
P_REAL, T0_REAL, DUR, DEPTH = 9.2530297322923, 2217.874911516458, 0.13879243, 396.88534515e-6
T14, T23 = 3.618511524769819 / 24.0, 3.4610674010656854 / 24.0
N, SEED = 100, 20261202
TESTED = {"2947768237159283072": "27.1\" G 13.8", "2947768275818563072": "28.6\" G 16.3",
          "2947768443318315008": "37.4\" G 15.9", "2947768340239109632": "16.3\" G 17.8",
          "2947768340239109888": "28.8\" G 17.9"}
KEY = "2947768237159283072"
ORIG_LOCALISE_SECTOR = pixels.localise_sector
_W: dict = {}


def run_code(cuts, period, t0):
    """The unchanged localisation and source comparison on in-memory cutouts."""
    pixels.fetch_cutout = lambda ra, dec, s, size=15, retries=3, invert=False: cuts[s]
    loc = pixels.localise(_W["ra"], _W["dec"], SECTORS, period, t0, DUR, neighbours=_W["seen"])
    if not loc.get("sectors"):
        return None, loc
    return pixels.assess_sources(loc, _W["gaia"], _W["target_g"], DEPTH), loc


def summarise(src):
    nb = {n["source_id"]: n for n in src["neighbours"]}
    out = dict(target_dchi2=src["target"]["dchi2"], target_n_sectors=src["target"]["n_sectors"],
               best_is_target=src["best_is_target"],
               best=(src["best_neighbour"] or {}).get("source_id"))
    for k in TESTED:
        n = nb.get(k, {})
        out[k] = dict(dchi2=n.get("dchi2"), margin=n.get("margin"), n_sectors=n.get("n_sectors"))
    return out


def trapezoid(t, mids):
    """Depth profile (0..1) of a trapezoid transit at the given mid-times."""
    prof = np.zeros_like(t)
    for m in mids:
        x = np.abs(t - m)
        prof = np.maximum(prof, np.clip((0.5 * T14 - x) / (0.5 * (T14 - T23)), 0.0, 1.0))
    return prof


def model_image(sector, model, xy):
    g = _W["geom"][sector]
    ny, nx = g["shape"]
    if model in ("A", "C"):
        sig = g["sigma"] * (1.3 if model == "C" else 1.0)
        return pixels._gauss_pix(nx, ny, xy[0], xy[1], sig)
    emp = g["empirical"]                       # target image, unit sum, centred at ref_xy
    return ndimage.shift(emp, (xy[1] - g["ref_xy"][1], xy[0] - g["ref_xy"][0]), order=3, mode="constant", cval=0.0)


def aperture_fraction(sector, xy):
    g = _W["geom"][sector]
    ny, nx = g["shape"]
    yy, xx = np.mgrid[:ny, :nx]
    ap = np.hypot(xx - g["ref_xy"][0], yy - g["ref_xy"][1]) <= 1.8
    return float(model_image(sector, "A", xy)[ap].sum())


def _init(state):
    _W.update(state)
    _W["gaia"].attrs.update(ra=state["ra"], dec=state["dec"])     # attrs may not survive pickling
    pixels.localise_sector = functools.partial(ORIG_LOCALISE_SECTOR, n_boot=30)


def _task(task):
    kind, source, model, amp, j = task
    period, t0 = _W["fakes"][j]
    try:
        cuts = {}
        for s in SECTORS:
            c = _W["clean"][s]
            flux = c["flux"]
            if kind != "null":
                g = _W["geom"][s]
                xy = g["xy"][source]
                img = model_image(s, model, xy)
                L = _W["loss"] * g["ref_amp"]
                if amp == "equal_dip":
                    L *= aperture_fraction(s, g["xy"]["target"]) / max(aperture_fraction(s, xy), 1e-6)
                mids = t0 + period * np.arange(np.ceil((c["t"].min() - t0) / period) - 1,
                                               np.floor((c["t"].max() - t0) / period) + 2)
                prof = trapezoid(c["t"], mids)
                flux = flux - L * prof[:, None, None] * img[None, :, :]
            cuts[s] = dict(c, flux=flux)
        src, loc = run_code(cuts, period, t0)
        if src is None:
            return dict(task=task, failed="no sector localised")
        return dict(task=task, result=summarise(src), n_events=[r["n_transits"] for r in loc["sectors"]])
    except Exception as exc:  # noqa: BLE001 - recorded as a failure, counted against exclusion
        return dict(task=task, failed=repr(exc)[:200])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=5)
    a = ap.parse_args()
    t_start = time.time()
    import patient_gaia
    from converged_stage import _patient_cutouts
    from newstars.catalogs import gaia_cone

    patient_gaia.install()
    _patient_cutouts()
    rec = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())
    ra, dec = float(rec["ra"]), float(rec["dec"])
    gaia = gaia_cone(ra, dec, 1.6)
    gaia.attrs.update(ra=ra, dec=dec)
    target_g = float(gaia.iloc[0]["phot_g_mean_mag"])
    seen = pixels.visible_neighbours(gaia, target_g)
    fetch = pixels.fetch_cutout
    raw = {s: fetch(ra, dec, s) for s in SECTORS}
    _W.update(ra=ra, dec=dec, gaia=gaia, target_g=target_g, seen=seen)
    # 2. reproduction with the default code (300 bootstraps)
    src, loc = run_code(raw, P_REAL, T0_REAL)
    rep = summarise(src)
    real = {k: rec["sources"]["target"]["dchi2"] if k == "target" else
            next(n["margin"] for n in rec["sources"]["neighbours"] if n["source_id"] == k) for k in ["target", *TESTED]}
    diffs = {"target": rep["target_dchi2"] - real["target"], **{k: rep[k]["margin"] - real[k] for k in TESTED}}
    out = dict(tic=TIC, created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               script=str(Path(__file__).relative_to(ROOT)),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               code_fingerprint=__import__("newstars").code_fingerprint(),
               reproduction=dict(result=rep, converged_record=real, differences=diffs,
                                 flux_loss_ppm=src["target"]["flux_loss_ppm"]))
    print("reproduction:", json.dumps(dict(target=rep["target_dchi2"], diffs=diffs), default=float), flush=True)
    if any(abs(v) > 0.5 for v in diffs.values()):
        out["stopped"] = "reproduction differs from the converged record by more than 0.5"
        OUT.with_suffix(".json").write_text(json.dumps(out, indent=1, default=float))
        print(out["stopped"]); return
    # 3. geometry, cleaned cubes
    geom, clean = {}, {}
    for r in loc["sectors"]:
        s = r["sector"]
        c = raw[s]
        wcs, dx = c["wcs"], np.subtract(r["ref_xy"], r["target_pixel"])
        xy = {"target": tuple(np.add(wcs.all_world2pix([[ra, dec]], 0)[0], dx))}
        for k in TESTED:
            g = gaia[gaia["source_id"].astype(str) == k].iloc[0]
            xy[k] = tuple(np.add(wcs.all_world2pix([[float(g["ra"]), float(g["dec"])]], 0)[0], dx))
        direct = r["direct"]
        ny, nx = direct.shape
        yy, xx = np.mgrid[:ny, :nx]
        rr = np.hypot(xx - r["ref_xy"][0], yy - r["ref_xy"][1])
        emp = np.clip(direct - np.median(direct[rr > 5]), 0.0, None)
        emp = emp / emp.sum()
        geom[s] = dict(shape=(ny, nx), sigma=r["psf_sigma_pix"], ref_xy=r["ref_xy"], ref_amp=r["ref_amp"], xy=xy,
                       empirical=emp)
        ph = (c["t"] - T0_REAL + 0.5 * P_REAL) % P_REAL - 0.5 * P_REAL
        keep = np.abs(ph) > T14
        clean[s] = dict(c, t=c["t"][keep], flux=c["flux"][keep])
    rng = np.random.default_rng(SEED)
    fakes = []
    for _ in range(N):
        pp = P_REAL * rng.uniform(0.92, 1.08)
        fakes.append((pp, T0_REAL + rng.uniform(0.0, pp)))
    state = dict(ra=ra, dec=dec, gaia=gaia, target_g=target_g, seen=seen, geom=geom, clean=clean, fakes=fakes,
                 loss=src["target"]["flux_loss_ppm"] * 1e-6)
    tasks = [("null", None, None, None, j) for j in range(N)]
    tasks += [("inject", "target", m, "equal_light", j) for m in ("A", "B", "C") for j in range(N)]
    for k in TESTED:
        models = ("A", "B", "C") if k == KEY else ("A", "B")
        tasks += [("inject", k, m, amp, j) for m in models for amp in ("equal_light", "equal_dip") for j in range(N)]
    print(f"{len(tasks)} runs on {a.workers} workers", flush=True)
    ctx = mp.get_context("spawn")
    results = []
    with ctx.Pool(a.workers, initializer=_init, initargs=(state,)) as pool:
        for i, r in enumerate(pool.imap_unordered(_task, tasks, chunksize=4), 1):
            results.append(r)
            if i % 100 == 0:
                print(f"  {i}/{len(tasks)} runs, {time.time() - t_start:.0f} s", flush=True)
    # 7-8. readings
    def runs(kind, source, model, amp):
        return [r for r in results if r["task"][0] == kind and r["task"][1] == source and r["task"][2] == model
                and r["task"][3] == amp]

    def margin_of(r, k):
        if "failed" in r:
            return None
        m = r["result"][k]["margin"]
        return None if m is None or r["result"][k]["n_sectors"] in (None, 0) else m

    readings = {}
    for k in TESTED:
        real_m = real[k]
        tgt = {m: [margin_of(r, k) for r in runs("inject", "target", m, "equal_light")] for m in ("A", "B", "C")}
        tgt_frac = {m: float(np.mean([v is not None and v >= real_m for v in vals])) for m, vals in tgt.items()}
        combos = {}
        models = ("A", "B", "C") if k == KEY else ("A", "B")
        for m in models:
            for amp in ("equal_light", "equal_dip"):
                rr = runs("inject", k, m, amp)
                vals = [margin_of(r, k) for r in rr]
                n_fail = sum(v is None for v in vals)
                n_reach = sum(v is not None and v >= real_m for v in vals)
                named = sum(("failed" not in r) and r["result"]["best"] == k and not r["result"]["best_is_target"] for r in rr)
                ok = [v for v in vals if v is not None]
                combos[f"{m}/{amp}"] = dict(n=len(rr), n_failed=n_fail, n_reach=n_reach,
                                            p=(n_reach + n_fail + 1) / (len(rr) + 1), named_as_source=named,
                                            margin_median=float(np.median(ok)) if ok else None,
                                            margin_p99=float(np.percentile(ok, 99)) if ok else None,
                                            margin_max=float(max(ok)) if ok else None)
        ps = [c["p"] for c in combos.values()]
        reading = ("excluded as the source" if max(ps) < 0.01 else "disfavoured" if max(ps) < 0.05 else "not excluded")
        if min(tgt_frac[m] for m in models if m in tgt_frac) < 0.05:
            reading = "model inadequate (" + reading + ")"
        readings[k] = dict(label=TESTED[k], real_margin=real_m, combos=combos,
                           target_injections_reaching_real_margin=tgt_frac, reading=reading)
    nulls = [r for r in results if r["task"][0] == "null"]
    null_t = [r["result"]["target_dchi2"] for r in nulls if "failed" not in r]
    tgt_wins = {m: float(np.mean([("failed" not in r) and r["result"]["best_is_target"]
                                  for r in runs("inject", "target", m, "equal_light")])) for m in ("A", "B", "C")}
    out.update(settings=dict(sectors=SECTORS, n=N, seed=SEED, period=P_REAL, t0=T0_REAL, duration=DUR, depth=DEPTH,
                             t14_h=T14 * 24, t23_h=T23 * 24, injected_loss_ppm=state["loss"] * 1e6, n_boot=30,
                             fakes=fakes),
               geometry={s: dict(sigma=g["sigma"], ref_amp=g["ref_amp"],
                                 xy={k: [float(v) for v in xy] for k, xy in g["xy"].items()},
                                 aperture_fraction={k: aperture_fraction_static(g, xy) for k, xy in g["xy"].items()})
                         for s, g in geom.items()},
               readings=readings, target_injections_target_wins=tgt_wins,
               null_runs=dict(n=len(nulls), n_failed=len(nulls) - len(null_t),
                              target_dchi2_median=float(np.median(null_t)) if null_t else None,
                              target_dchi2_max=float(max(null_t)) if null_t else None,
                              n_reaching_real=int(sum(v >= real["target"] for v in null_t))),
               n_runs=len(results), n_failed=sum("failed" in r for r in results),
               failures=[dict(task=r["task"], error=r["failed"]) for r in results if "failed" in r][:50],
               runs=[dict(task=r["task"], **({"failed": r["failed"]} if "failed" in r else
                                             {"target_dchi2": r["result"]["target_dchi2"],
                                              "best_is_target": r["result"]["best_is_target"],
                                              "margins": {k: r["result"][k]["margin"] for k in TESTED}}))
                     for r in results],
               seconds=round(time.time() - t_start, 1))
    OUT.with_suffix(".json").write_text(json.dumps(out, indent=1, default=float))
    # figure: margins for the key neighbour
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), sharey=True)
    for ax, m in zip(axes, ("A", "B", "C")):
        t_vals = [v for v in (margin_of(r, KEY) for r in runs("inject", "target", m, "equal_light")) if v is not None]
        ax.hist(t_vals, bins=30, alpha=0.6, color="#1f5fa8", label="dip planted on the target")
        for amp, col in (("equal_light", "#c0392b"), ("equal_dip", "#e67e22")):
            n_vals = [v for v in (margin_of(r, KEY) for r in runs("inject", KEY, m, amp)) if v is not None]
            ax.hist(n_vals, bins=30, alpha=0.5, color=col, label=f"dip planted on the 27\" star ({amp.replace('_', ' ')})")
        ax.axvline(real[KEY], color="k", lw=1.5, label=f"real images: {real[KEY]:.1f}")
        ax.set_title(f"Image model {m}", fontsize=9, loc="left")
        ax.set_xlabel("dchi2(target) - dchi2(27\" star)", fontsize=8)
    axes[0].set_ylabel("runs", fontsize=8); axes[0].legend(fontsize=6.5, frameon=False)
    fig.suptitle(f"TIC {TIC}: which star is dimming? {N} fake dips per case in the real TESS images. "
                 f"Reading for the 27\" star: {readings[KEY]['reading']}", fontsize=10, x=0.05, ha="left")
    fig.tight_layout(); fig.savefig(OUT.with_suffix(".png"), dpi=150)
    for k, v in readings.items():
        print(k, v["label"], "real margin", round(v["real_margin"], 1), "->", v["reading"],
              {c: (round(x["p"], 3), x["n_reach"], x["n_failed"], x["named_as_source"]) for c, x in v["combos"].items()},
              "target reach", {m: round(f, 2) for m, f in v["target_injections_reaching_real_margin"].items()})
    print("target wins:", tgt_wins, "| null target dchi2 max", out["null_runs"]["target_dchi2_max"],
          "| failed runs", out["n_failed"], "| wrote", OUT.with_suffix(".json").relative_to(ROOT))


def aperture_fraction_static(g, xy):
    ny, nx = g["shape"]
    yy, xx = np.mgrid[:ny, :nx]
    ap = np.hypot(xx - g["ref_xy"][0], yy - g["ref_xy"][1]) <= 1.8
    return float(pixels._gauss_pix(nx, ny, xy[0], xy[1], g["sigma"])[ap].sum())


if __name__ == "__main__":
    main()
