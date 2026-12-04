"""Exploratory joint timing for TIC 147362670; see the saved analysis_plan.md.

Reuses the tested likelihood/integration functions without editing the older
star's script. Extract, fit and finalize are separate, restartable stages.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import time
import zipfile

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
OUT = ROOT / "results/validation/tic147362670_timing_2026-12-03"
SECTORS = [6, 7, 33, 87, 109, 110]
RA, DEC = 104.687114813472, -15.9885627762437
ORIGINAL = ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json"
OLD = json.loads(ORIGINAL.read_text())["fit_prior"]
P0, T00, D0 = OLD["period"]["median"], OLD["t0"]["median"], OLD["t14_hours"]["median"] / 24
CORE_PATH = ROOT / "scripts/tic116156680_timing_refit.py"
SPEC = importlib.util.spec_from_file_location("_tic147_timing_core", CORE_PATH)
C = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(C)
C.P0, C.T00, C.D0 = P0, T00, D0
C.LOWER, C.UPPER = np.array([-90., -30., 1., .01]), np.array([90., 30., 7., .4999])


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def extract(out, cache):
    import requests
    from astropy.io import fits
    from astropy.wcs import WCS
    from newstars.pixels import TESSCUT
    from newstars.lightcurve import USER_AGENT

    cache.mkdir(parents=True, exist_ok=True)
    dest = out / "photometry"
    dest.mkdir(exist_ok=True)
    records = []
    for sector in SECTORS:
        path = cache / f"sector{sector}.fits"
        existing = Path("/private/tmp/tic147-two-bin-audit-sobzxpz2") / path.name
        if not path.exists() and existing.exists():
            path = existing
        params = dict(ra=RA, dec=DEC, x=15, y=15, units="px", sector=sector)
        if not path.exists():
            print(f"Downloading sector {sector}", flush=True)
            response = requests.get(TESSCUT, params=params, headers={"User-Agent": USER_AGENT}, timeout=(20, 600))
            response.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
                names = [name for name in archive.namelist() if name.endswith(".fits")]
                if len(names) != 1:
                    raise RuntimeError(f"Expected one FITS file: {names}")
                path.write_bytes(archive.read(names[0]))
            del response
        with fits.open(path, memmap=False) as hdus:
            d, hdr = hdus[1].data, hdus[1].header
            t, image, quality = np.array(d["TIME"]), np.array(d["FLUX"], float), np.array(d["QUALITY"])
            good = (quality == 0) & np.isfinite(t) & np.isfinite(image).all((1, 2)) & (image.sum((1, 2)) != 0)
            assert hdr["TIMESYS"] == "TDB" and hdr["BJDREFI"] == 2457000 and hdr["TIMEPIXR"] == .5
            exp = float(hdr["TIMEDEL"])
            xy = WCS(hdus[2].header).all_world2pix([[RA, DEC]], 0)[0]
            yy, xx = np.mgrid[:image.shape[1], :image.shape[2]]
            radius = np.hypot(xx-xy[0], yy-xy[1])
            sky = np.median(image[:, radius > 3.5], axis=1)
            columns = [t[good], np.full(good.sum(), exp)]
            for aperture in (1.5, 1.8, 2.2):
                columns.append((image[:, radius <= aperture] - sky[:, None]).sum(1)[good])
            output = dest / f"sector{sector}.csv"
            np.savetxt(output, np.column_stack(columns), delimiter=",", fmt="%.12g",
                       header="btjd,exposure_days,flux_r1p5,flux_r1p8,flux_r2p2", comments="")
            records.append(dict(sector=sector, url=TESSCUT, query=params, source_sha256=sha(path),
                                photometry_sha256=sha(output), total_frames=len(t), retained_frames=int(good.sum()),
                                exposure_seconds=exp*86400, target_xy=xy.tolist(),
                                camera=hdus[0].header.get("CAMERA"), ccd=hdus[0].header.get("CCD")))
        print(f"Extracted sector {sector}: {good.sum()} frames, exposure {exp*86400:.1f} s", flush=True)
    save(out / "extraction.json", dict(tic=147362670, created_utc=datetime.now(timezone.utc).isoformat(),
                                     script_sha256=sha(__file__), sectors=records))


class TimingData(C.TimingData):
    def __init__(self, out=OUT, aperture="flux_r1p8", window=3.5, both_sides=False, omit_sector=None):
        events, inputs, rejected = [], [], []
        for sector in SECTORS:
            if sector == omit_sector:
                continue
            path = out / "photometry" / f"sector{sector}.csv"
            inputs.append(dict(path=str(path.relative_to(ROOT)), sha256=sha(path)))
            raw = np.genfromtxt(path, delimiter=",", names=True)
            t, y, exp = raw["btjd"], raw[aperture], raw["exposure_days"]
            for epoch in range(int(np.floor((t.min()-T00)/P0)), int(np.ceil((t.max()-T00)/P0))+1):
                x = (t-(T00+epoch*P0))/D0
                core, selected = abs(x) < .35, abs(x) < window
                base = (abs(x) > 1) & selected
                left, right = int((base & (x < 0)).sum()), int((base & (x > 0)).sum())
                info = dict(sector=sector, epoch=epoch, core=int(core.sum()), baseline_left=left, baseline_right=right)
                if core.sum() < 2 or base.sum() < 6 or selected.sum() < 12 or (both_sides and min(left, right) < 3):
                    rejected.append(info)
                    continue
                tt, yy, ee, xx = t[selected], y[selected], exp[selected], x[selected]
                oot = abs(xx) > 1
                yy = yy/np.median(yy[oot])
                design = np.column_stack([np.ones(oot.sum()), xx[oot]])
                residual = yy[oot]-design@np.linalg.lstsq(design, yy[oot], rcond=None)[0]
                rms = np.sqrt(np.sum(residual**2)/max(len(residual)-2, 1))
                adjacent = np.diff(tt) < 1.5*np.median(ee)
                delta = np.diff(yy)[adjacent]
                hf = 1.4826*np.median(abs(delta-np.median(delta)))/np.sqrt(2)
                events.append(dict(**info, t=tt, y=yy, exposure=ee, error=float(max(rms, hf, 1e-8))))
        self.events, self.inputs, self.rejected = events, inputs, rejected
        # A fixed integer pivot makes variants directly comparable.
        self.pivot = 157
        self.reference = T00+self.pivot*P0
        self.aperture, self.window = aperture, window
        self.t = np.concatenate([e["t"] for e in events])
        self.y = np.concatenate([e["y"] for e in events])
        self.exposure = np.concatenate([e["exposure"] for e in events])
        self.event_id = np.concatenate([np.full(len(e["t"]), i, int) for i, e in enumerate(events)])
        self.epochs = np.array([e["epoch"] for e in events])
        self.dt0 = self.t-(T00+self.epochs[self.event_id]*P0)
        self.error = np.array([e["error"] for e in events])
        self.n = np.bincount(self.event_id)
        rawx = self.dt0/D0
        self.x = rawx-(np.bincount(self.event_id, weights=rawx)/self.n)[self.event_id]
        self.xx = np.bincount(self.event_id, weights=self.x**2)
        self.set_y(self.y)


def optimize(data, start=None, multistart=False):
    seeds = [np.array([0., 0., D0*24, .15]) if start is None else np.asarray(start)]
    if multistart:
        seeds += [np.array([0., 0., duration, ingress]) for duration in (2.8, 3.6, 4.5) for ingress in (.08, .3, .48)]
    bounds = list(zip(C.LOWER+1e-6, C.UPPER-1e-6))
    fits = [minimize(lambda theta: -data.log_prob(theta), seed, method="L-BFGS-B", bounds=bounds,
                     options=dict(maxiter=700, ftol=1e-12, gtol=1e-6)) for seed in seeds]
    fit = min(fits, key=lambda x: x.fun)
    if not fit.success:
        trial = minimize(lambda theta: -data.log_prob(theta), fit.x, method="Powell", bounds=bounds,
                         options=dict(maxiter=800, ftol=1e-10, xtol=1e-7))
        if trial.success and trial.fun <= fit.fun+1e-4:
            fit = trial
    if not fit.success or not np.isfinite(fit.fun):
        raise RuntimeError(f"Timing optimum failed: {fit.message}")
    return fit


def block_resample(t, residual, minutes, rng):
    cadence = np.median(np.diff(t))
    length = max(1, int(round(minutes/(cadence*1440))))
    segments = np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > 1.5*cadence)+1)
    answer = np.empty_like(residual)
    for segment in segments:
        n = len(segment)
        block = min(length, n)
        starts = rng.integers(n, size=int(np.ceil(n/block)))
        indices = ((starts[:, None]+np.arange(block)) % n).ravel()[:n]
        answer[segment] = residual[segment][indices]
    return answer


def bootstrap(data, best, draws, minutes):
    original = data.y.copy()
    model, _ = data.model(best)
    residual = original-model
    rng = np.random.default_rng(20261203+minutes)
    rows, failures = [], []
    try:
        for i in range(draws):
            errors = []
            for j, event in enumerate(data.events):
                r = residual[data.event_id == j]
                errors.append(block_resample(event["t"], r-r.mean(), minutes, rng))
            data.set_y(model+np.concatenate(errors))
            try:
                rows.append(optimize(data, best).x)
            except RuntimeError as exc:
                failures.append(dict(draw=i, reason=str(exc)))
            if (i+1) % 25 == 0:
                print(f"Bootstrap {minutes} min {i+1}/{draws}, {len(failures)} failures", flush=True)
    finally:
        data.set_y(original)
    if len(rows) < .9*draws:
        raise RuntimeError("More than 10% bootstrap failures")
    return np.asarray(rows), dict(requested=draws, retained=len(rows), failures=failures, block_minutes=minutes)


def physical_template(data):
    import batman
    from newstars.transitfit import a_over_rs
    s = OLD["best"]
    params = batman.TransitParams()
    params.t0, params.per, params.rp = data.reference, P0, s["k"]
    params.a = a_over_rs(P0, s["rho"])
    params.inc = np.degrees(np.arccos(s["b"]/params.a))
    params.ecc, params.w, params.u, params.limb_dark = 0., 90., [s["u1"], s["u2"]], "quadratic"
    groups, models = [], []
    for exp in np.unique(data.exposure):
        idx = np.flatnonzero(data.exposure == exp)
        groups.append(idx)
        models.append(batman.TransitModel(params, data.t[idx], exp_time=exp, supersample_factor=max(5, int(round(exp*1440)))))
    def nll(theta):
        params.t0, params.per = data.reference+theta[0]/1440, P0+theta[1]/86400
        shape = np.zeros_like(data.t)
        for idx, model in zip(groups, models):
            shape[idx] = 1-model.light_curve(params)
        return -data.log_shape_likelihood(shape/shape.max())
    fit = minimize(nll, [0., 0.], bounds=list(zip(C.LOWER[:2], C.UPPER[:2])), method="L-BFGS-B",
                   options=dict(eps=1e-4, ftol=1e-12, maxiter=500))
    if not fit.success:
        raise RuntimeError(f"Physical-template timing failed: {fit.message}")
    return fit


def fit_stage(out, steps, draws):
    started = time.time()
    data = TimingData(out)
    best = optimize(data, multistart=True).x
    print(f"Events={len(data.events)}, points={len(data.t)}, best={best}", flush=True)
    runs, chains = [], []
    for seed in (71, 137):
        path = out/f"chain_{seed}_{steps}.npz"
        if path.exists():
            samples = np.load(path)["samples"]
            diagnostic = json.loads(path.with_suffix(".json").read_text())
        else:
            samples, diagnostic = C.mcmc(data, best, steps, seed)
            np.savez_compressed(path, samples=samples)
            save(path.with_suffix(".json"), diagnostic)
        runs.append(diagnostic)
        chains.append(samples)
        print("MCMC", json.dumps(diagnostic), flush=True)
    samples = np.concatenate(chains)
    seed_difference = (np.median(chains[0], axis=0)-np.median(chains[1], axis=0))/samples.std(axis=0)
    diagnostics = dict(runs=runs, seed_median_difference_over_sd=seed_difference.tolist(),
                       converged=bool(all(min(r["postburn_lengths_over_tau"]) >= 50 for r in runs)
                                      and max(abs(seed_difference)) < .2))
    save(out/"sampler_diagnostics.json", diagnostics)
    if not diagnostics["converged"]:
        raise RuntimeError("Sampler diagnostics fail the planned checks; extend --steps")
    bootstraps, boot_diagnostics = {}, {}
    for minutes in (30, 90):
        path = out/f"bootstrap_{minutes}_{draws}.npz"
        if path.exists():
            boot = np.load(path)["samples"]
            diag = json.loads(path.with_suffix(".json").read_text())
        else:
            boot, diag = bootstrap(data, best, draws, minutes)
            np.savez_compressed(path, samples=boot)
            save(path.with_suffix(".json"), diag)
        bootstraps[f"block{minutes}"] = boot
        boot_diagnostics[str(minutes)] = diag
    alternatives = {}
    variants = [dict(aperture="flux_r1p5"), dict(aperture="flux_r2p2"), dict(window=2.5), dict(both_sides=True)]
    variants += [dict(omit_sector=s) for s in SECTORS]
    for settings in variants:
        other = TimingData(out, **settings)
        f = optimize(other, multistart=True)
        alternatives[str(settings)] = dict(settings=settings, theta=f.x.tolist(), n_events=len(other.events),
                                           ephemeris=C.ephemeris_samples(other, f.x[None, :])[0].tolist())
    physical = physical_template(data)
    pt = best.copy()
    pt[:2] = physical.x
    alternatives["original_physical_shape"] = dict(theta=pt.tolist(), n_events=len(data.events),
                                                   ephemeris=C.ephemeris_samples(data, pt[None, :])[0].tolist())
    eph = C.ephemeris_samples(data, samples)
    np.savez_compressed(out/"joint_samples.npz", timing_parameters=samples, ephemeris_btjd_period_duration=eph,
                        **bootstraps)
    model, amplitudes = data.model(best)
    summary = dict(tic=147362670, created_utc=datetime.now(timezone.utc).isoformat(),
                   selection="Exploratory timing refinement after inspecting earlier data/results; no blind-test claim.",
                   script_sha256=sha(__file__), shared_core_sha256=sha(CORE_PATH), plan_sha256=sha(out/"analysis_plan.md"),
                   original_fit_sha256=sha(ORIGINAL), inputs=data.inputs, original_ephemeris=[T00, P0, D0],
                   model="Exposure-integrated trapezoid; signed independent event depths and linear baselines marginalized",
                   parameter_names=["pivot_offset_minutes", "period_offset_seconds", "duration_hours", "ingress_fraction"],
                   bounds=[C.LOWER.tolist(), C.UPPER.tolist()], pivot_epoch=data.pivot, pivot_original_btjd=data.reference,
                   best_theta=best.tolist(), posterior_parameters=C.quantiles(samples),
                   posterior_ephemeris=C.quantiles(eph), covariance_epoch_period=np.cov(eph[:, :2], rowvar=False).tolist(),
                   correlation_epoch_period=float(np.corrcoef(eph[:, :2], rowvar=False)[0, 1]),
                   sampler=diagnostics, bootstrap=boot_diagnostics, sensitivities=alternatives,
                   events=[dict(sector=e["sector"], epoch=e["epoch"], n_points=len(e["t"]),
                                core=e["core"], baseline_left=e["baseline_left"], baseline_right=e["baseline_right"],
                                exposure_seconds=float(np.median(e["exposure"])*86400),
                                point_error_ppm=e["error"]*1e6, fitted_depth_ppm=float(amp*1e6))
                           for e, amp in zip(data.events, amplitudes)], rejected_for_coverage=data.rejected,
                   n_events=len(data.events), n_points=len(data.t), seconds=time.time()-started)
    save(out/"timing_refit.json", summary)
    print("Final ephemeris:", json.dumps(summary["posterior_ephemeris"]), flush=True)


def utc_from_bjd(bjd):
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    import astropy.units as u
    from astropy.utils import iers
    iers.conf.auto_download = False
    coord = SkyCoord(RA*u.deg, DEC*u.deg)
    center = EarthLocation.from_geocentric(0, 0, 0, unit=u.m)
    target = Time(bjd, format="jd", scale="tdb", location=center)
    t = target
    for _ in range(4):
        t = target-t.light_travel_time(coord, kind="barycentric", ephemeris="builtin")
    return t.utc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["extract", "fit"])
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--cache", type=Path, default=Path("/private/tmp/tic147-timing-86_1mlif/cutouts"))
    parser.add_argument("--steps", type=int, default=12000)
    parser.add_argument("--bootstrap", type=int, default=200)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.stage == "extract":
        extract(args.out, args.cache)
    else:
        fit_stage(args.out, args.steps, args.bootstrap)


if __name__ == "__main__":
    main()
