"""Joint timing refit of all seven custom-aperture TESS sectors, offline.

Fits an exposure-integrated trapezoid with common period/epoch/shape and
analytically marginalized per-event linear baselines and signed depths.
This is a timing model, not a new radius estimate or planet validation.
Full joint samples, noise checks and future planning windows are retained.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import time

import emcee
import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "public_release/tess-transit-signals/supplement/new_sectors/data"
DEFAULT_OUT = ROOT / "results/validation/tic116156680_timing_2026-11-30"
SECTORS = [2, 29, 69, 96, 105, 106, 107]
P0, T00, D0 = 11.4674163, 3199.03883, 0.09625043
LOWER = np.array([-60., -40., .6, .01])
UPPER = np.array([60., 40., 5., .4999])
AMP_SIGMA = .02  # broad, signed depth prior; weak events are not censored


def quantiles(x):
    qs = np.percentile(x, [2.5, 16, 50, 84, 97.5], axis=0)
    return {k: np.asarray(v).tolist() for k, v in zip(["p2p5", "p16", "median", "p84", "p97p5"], qs)}


def trapezoid_primitive(t, duration, ingress):
    z = np.asarray(t) + .5 * duration
    return np.select([z <= 0, z < ingress, z < duration - ingress, z < duration],
                     [0., z ** 2 / (2 * ingress), z - .5 * ingress,
                      duration - ingress - (duration - z) ** 2 / (2 * ingress)],
                     default=duration - ingress)


def integrated_trapezoid(t, duration, fraction, exposure):
    ingress = duration * fraction
    return (trapezoid_primitive(t + exposure / 2, duration, ingress)
            - trapezoid_primitive(t - exposure / 2, duration, ingress)) / exposure


class TimingData:
    def __init__(self, aperture="flux_r1p8", window=3.5):
        events, inputs = [], []
        for sector in SECTORS:
            path = DATA / f"TIC116156680_s{sector:03d}_aperture.csv"
            inputs.append(dict(path=str(path.relative_to(ROOT)), sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
            d = np.genfromtxt(path, delimiter=",", names=True)
            t, y = d["btjd"], d[aperture]
            exposure = float(np.median(np.diff(t)))
            for epoch in range(int(np.ceil((t.min() - T00) / P0)), int(np.floor((t.max() - T00) / P0)) + 1):
                tc = T00 + epoch * P0
                x = (t - tc) / D0
                core = np.abs(x) < .35
                base = (np.abs(x) > 1.) & (np.abs(x) < window)
                if core.sum() < 2 or (base & (x < 0)).sum() < 3 or (base & (x > 0)).sum() < 3:
                    continue
                selected = np.abs(x) < window
                tt, yy = t[selected], y[selected]
                xx = (tt - tc) / D0
                oot = np.abs(xx) > 1.
                norm = np.median(yy[oot]); yy = yy / norm
                a = np.column_stack([np.ones(oot.sum()), xx[oot]])
                coef = np.linalg.lstsq(a, yy[oot], rcond=None)[0]
                rr = yy[oot] - a @ coef
                rms = np.sqrt(np.sum(rr ** 2) / max(len(rr) - 2, 1))
                # The larger of point scatter and robust point-to-point noise.
                # Large gaps are not treated as adjacent frames.
                adjacent = np.diff(tt) < 1.5 * exposure
                delta = np.diff(yy)[adjacent]
                highfreq = 1.4826 * np.median(np.abs(delta - np.median(delta))) / np.sqrt(2)
                error = float(max(rms, highfreq, 1e-8))
                events.append(dict(sector=sector, epoch=epoch, t=tt, y=yy, exposure=exposure,
                                   error=error, n_in=int(core.sum()), n_baseline=int(base.sum())))
        self.events, self.inputs = events, inputs
        info = np.array([len(e["t"]) / e["error"] ** 2 for e in events])
        self.pivot = int(np.rint(np.average([e["epoch"] for e in events], weights=info)))
        self.reference = T00 + self.pivot * P0
        self.aperture, self.window = aperture, window
        self.t = np.concatenate([e["t"] for e in events])
        self.y = np.concatenate([e["y"] for e in events])
        self.exposure = np.concatenate([np.full(len(e["t"]), e["exposure"]) for e in events])
        self.event_id = np.concatenate([np.full(len(e["t"]), i, dtype=int) for i, e in enumerate(events)])
        self.epochs = np.array([e["epoch"] for e in events])
        self.dt0 = self.t - (T00 + self.epochs[self.event_id] * P0)
        self.error = np.array([e["error"] for e in events])
        self.n = np.bincount(self.event_id)
        rawx = np.concatenate([(e["t"] - (T00 + e["epoch"] * P0)) / D0 for e in events])
        self.x = rawx - (np.bincount(self.event_id, weights=rawx) / self.n)[self.event_id]
        self.xx = np.bincount(self.event_id, weights=self.x ** 2)
        self.set_y(self.y)

    def detrend(self, vector):
        mean = np.bincount(self.event_id, weights=vector) / self.n
        slope = np.bincount(self.event_id, weights=vector * self.x) / self.xx
        return vector - mean[self.event_id] - self.x * slope[self.event_id]

    def set_y(self, y):
        self.y = np.asarray(y)
        self.yp = self.detrend(self.y)
        self.chi_base = np.bincount(self.event_id, weights=self.yp ** 2) / self.error ** 2

    def shape(self, theta):
        # Work in small offsets, avoiding numerical differentiation of a
        # minute-scale shift after adding it to a 4000-day absolute time.
        delta = theta[0] / 1440 + (self.epochs - self.pivot) * theta[1] / 86400
        dt = self.dt0 - delta[self.event_id]
        return integrated_trapezoid(dt, theta[2] / 24, theta[3], self.exposure)

    def log_shape_likelihood(self, shape):
        hp = self.detrend(shape)
        den = np.bincount(self.event_id, weights=hp ** 2) / self.error ** 2
        cross = np.bincount(self.event_id, weights=hp * self.yp) / self.error ** 2
        # Exact Gaussian integration over each signed event depth; flat
        # baseline priors contribute only a parameter-independent constant.
        precision = den + AMP_SIGMA ** -2
        return -.5 * np.sum(self.chi_base - cross ** 2 / precision + np.log1p(AMP_SIGMA ** 2 * den))

    def log_prob(self, theta):
        if np.any(theta <= LOWER) or np.any(theta >= UPPER):
            return -np.inf
        return float(self.log_shape_likelihood(self.shape(theta)))

    def model(self, theta):
        h = self.shape(theta); hp = self.detrend(h)
        den = np.bincount(self.event_id, weights=hp ** 2) / self.error ** 2
        cross = np.bincount(self.event_id, weights=hp * self.yp) / self.error ** 2
        amp = -cross / (den + AMP_SIGMA ** -2)
        corrected = self.y + amp[self.event_id] * h
        mean = np.bincount(self.event_id, weights=corrected) / self.n
        slope = np.bincount(self.event_id, weights=corrected * self.x) / self.xx
        fitted = mean[self.event_id] + slope[self.event_id] * self.x - amp[self.event_id] * h
        return fitted, amp


def optimize(data, start=None, multistart=False):
    seeds = [np.asarray(start if start is not None else [0., 0., 2.2, .2])]
    if multistart:
        seeds += [np.array([0., 0., d, f]) for d in [1.5, 2.2, 3.] for f in [.08, .3, .48]]
    options = dict(maxiter=500, ftol=1e-11, gtol=1e-6)
    fits = [minimize(lambda p: -data.log_prob(p), x, method="L-BFGS-B",
                     bounds=list(zip(LOWER + 1e-6, UPPER - 1e-6)), options=options) for x in seeds]
    best = min(fits, key=lambda x: x.fun)
    if not np.isfinite(best.fun):
        raise RuntimeError("No finite timing optimum")
    return best


def mcmc(data, start, steps, seed):
    rng = np.random.default_rng(seed)
    scale = np.array([.5, .2, .04, .015])
    initial = start + rng.normal(size=(24, 4)) * scale
    for axis in range(4):
        initial[:, axis] = np.clip(initial[:, axis], LOWER[axis] + .0001, UPPER[axis] - .0001)
    sampler = emcee.EnsembleSampler(24, 4, data.log_prob)
    sampler.random_state = np.random.RandomState(seed).get_state()
    sampler.run_mcmc(initial, steps, progress=False)
    chain = sampler.get_chain(discard=steps // 2)
    tau = emcee.autocorr.integrated_time(chain, tol=0, quiet=True)
    samples = chain[::10].reshape(-1, 4)
    return samples, dict(seed=seed, steps=steps, burnin=steps // 2,
                         mean_acceptance=float(np.mean(sampler.acceptance_fraction)),
                         autocorrelation_steps=tau.tolist(), postburn_lengths_over_tau=(len(chain) / tau).tolist(),
                         parameter_summary=quantiles(samples))


def block_resample(t, residual, minutes, rng):
    """Moving blocks in actual continuous event segments, never across a gap."""
    cadence = np.median(np.diff(t)); length = max(1, int(round(minutes / (cadence * 1440))))
    segments = np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > 1.5 * cadence) + 1)
    chunks = []
    for segment in segments:
        for j in range(len(segment)):
            chunk = residual[segment[j:min(j + length, len(segment))]]
            if len(chunk):
                chunks.append(chunk)
    sampled = []
    while sum(map(len, sampled)) < len(t):
        sampled.append(chunks[rng.integers(len(chunks))])
    return np.concatenate(sampled)[:len(t)]


def bootstrap(data, start, draws, minutes, seed):
    original = data.y.copy()
    model, _ = data.model(start); residual = original - model
    rng = np.random.default_rng(seed)
    rows, failed = [], 0
    for i in range(draws):
        errors = []
        for j, e in enumerate(data.events):
            r = residual[data.event_id == j]
            errors.append(block_resample(e["t"], r - r.mean(), minutes, rng))
        data.set_y(model + np.concatenate(errors))
        fit = optimize(data, start)
        if fit.success and np.isfinite(fit.fun):
            rows.append(fit.x)
        else:
            failed += 1
        if (i + 1) % 50 == 0:
            print(f"Bootstrap {minutes}m: {i+1}/{draws}, failures {failed}", flush=True)
    data.set_y(original)
    if len(rows) < .9 * draws:
        raise RuntimeError("Too many bootstrap optimization failures")
    return np.asarray(rows), dict(block_minutes=minutes, requested=draws, retained=len(rows), failures=failed)


def ephemeris_samples(data, samples):
    period = P0 + samples[:, 1] / 86400
    tref = data.reference + samples[:, 0] / 1440
    t0 = tref - data.pivot * period
    return np.column_stack([t0, period, samples[:, 2] / 24])


def physical_template_fit(data):
    """Timing sensitivity to the published physical shape, not a radius refit."""
    import batman
    from newstars.transitfit import a_over_rs
    saved = json.loads((ROOT / "results/converged/survey/seed7/TIC116156680.json").read_text())["fit_prior"]["best"]
    params = batman.TransitParams()
    params.t0, params.per, params.rp = data.reference, P0, saved["k"]
    params.a = a_over_rs(P0, saved["rho"])
    params.inc = np.degrees(np.arccos(saved["b"] / params.a))
    params.ecc, params.w, params.u, params.limb_dark = 0., 90., [saved["u1"], saved["u2"]], "quadratic"
    groups, models = [], []
    for exposure in np.unique(data.exposure):
        idx = np.flatnonzero(data.exposure == exposure)
        groups.append(idx)
        models.append(batman.TransitModel(params, data.t[idx], exp_time=exposure,
                                         supersample_factor=max(3, int(round(exposure * 1440)))))
    def nll(theta):
        params.t0 = data.reference + theta[0] / 1440
        params.per = P0 + theta[1] / 86400
        shape = np.zeros_like(data.t)
        for idx, model in zip(groups, models):
            shape[idx] = 1 - model.light_curve(params)
        if shape.max() > 0:
            shape /= shape.max()
        return -data.log_shape_likelihood(shape)
    fit = minimize(nll, [0., 0.], bounds=list(zip(LOWER[:2], UPPER[:2])), method="L-BFGS-B",
                   options={"eps": np.array([.0001, .0001]), "ftol": 1e-11})
    return dict(success=bool(fit.success), offset_minutes=float(fit.x[0]), period_offset_seconds=float(fit.x[1]),
                negative_log_likelihood=float(fit.fun), shape=saved)


def utc_from_bjd(bjd):
    """Invert barycentric correction at Earth's center using builtin ephemeris."""
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    import astropy.units as u
    from astropy.utils import iers
    iers.conf.auto_download = False
    coordinate = SkyCoord(ra=7.611867 * u.deg, dec=-37.3374517 * u.deg)
    center = EarthLocation.from_geocentric(0., 0., 0., unit=u.m)
    target = Time(bjd, format="jd", scale="tdb", location=center)
    t = target
    for _ in range(4):
        t = target - t.light_travel_time(coordinate, kind="barycentric", ephemeris="builtin")
    return t.utc.isot


def predictions(data, samples, bootstraps, alternatives, out):
    from astropy.time import Time
    posterior = ephemeris_samples(data, samples)
    ensembles = {"posterior": posterior, **{name: ephemeris_samples(data, values) for name, values in bootstraps.items()}}
    rows = []
    first = Time("2026-12-01", scale="utc").tdb.jd - 2457000
    last = Time("2027-06-01", scale="utc").tdb.jd - 2457000
    for epoch in range(int(np.ceil((first - T00) / P0)), int(np.floor((last - T00) / P0)) + 1):
        base = posterior[:, 0] + epoch * posterior[:, 1]
        median = np.median(base)
        lo, hi = np.percentile(base, [2.5, 97.5])
        full_lo, full_hi = np.percentile(base - posterior[:, 2] / 2, 2.5), np.percentile(base + posterior[:, 2] / 2, 97.5)
        full_lo, full_hi = float(full_lo), float(full_hi)
        for ensemble in ensembles.values():
            v = ensemble[:, 0] + epoch * ensemble[:, 1]
            p = np.percentile(v, [2.5, 97.5]); lo, hi = min(lo, p[0]), max(hi, p[1])
            full_lo = min(full_lo, np.percentile(v - ensemble[:, 2] / 2, 2.5))
            full_hi = max(full_hi, np.percentile(v + ensemble[:, 2] / 2, 97.5))
        # Expand by the largest deterministic shift among tested extraction /
        # shape variants. This envelope has no exact frequentist coverage.
        shifts = [abs(a[0] + epoch * a[1] - median) for a in alternatives]
        pad = max(shifts, default=0.)
        lo -= pad; hi += pad; full_lo -= pad; full_hi += pad
        rows.append(dict(epoch=epoch, midpoint_bjd_tdb=median + 2457000,
                         midpoint_planning_lo_bjd_tdb=float(lo + 2457000),
                         midpoint_planning_hi_bjd_tdb=float(hi + 2457000),
                         midpoint_geocentric_utc=utc_from_bjd(median + 2457000),
                         full_window_start_geocentric_utc=utc_from_bjd(full_lo + 2457000),
                         full_window_end_geocentric_utc=utc_from_bjd(full_hi + 2457000),
                         early_minutes=float((median - lo) * 1440), late_minutes=float((hi - median) * 1440),
                         sensitivity_padding_minutes=float(pad * 1440)))
    with (out / "future_transits.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--steps", type=int, default=12000)
    ap.add_argument("--bootstrap", type=int, default=200)
    args = ap.parse_args(); args.out.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(args.out / "mpl-cache"))
    started = time.time(); data = TimingData()
    print("Events/points/pivot:", len(data.events), len(data.t), data.pivot, flush=True)
    fit = optimize(data, multistart=True); best = fit.x
    print("Best timing theta:", best, "log posterior", -fit.fun, flush=True)
    runs, chains = [], []
    for seed in [71, 137]:
        samples, diagnostics = mcmc(data, best, args.steps, seed)
        chains.append(samples); runs.append(diagnostics)
        print("MCMC diagnostics:", json.dumps(diagnostics), flush=True)
    samples = np.concatenate(chains)
    boosts, boost_diagnostics = {}, {}
    for minutes in [30, 60]:
        b, diagnostic = bootstrap(data, best, args.bootstrap, minutes, 800 + minutes)
        boosts[f"block_{minutes}min"], boost_diagnostics[str(minutes)] = b, diagnostic
    alternatives, alternative_ephemerides = {}, []
    for aperture, window in [("flux_r1p5", 3.5), ("flux_r2p2", 3.5), ("flux_r1p8", 2.5)]:
        other = TimingData(aperture, window); other_fit = optimize(other, multistart=True)
        key = f"{aperture}_window{window}"
        alternatives[key] = dict(theta=other_fit.x.tolist(), pivot_epoch=other.pivot, success=bool(other_fit.success))
        alternative_ephemerides.append(ephemeris_samples(other, other_fit.x[None, :])[0])
    physical = physical_template_fit(data)
    pt = best.copy(); pt[:2] = [physical["offset_minutes"], physical["period_offset_seconds"]]
    alternative_ephemerides.append(ephemeris_samples(data, pt[None, :])[0])
    eph = ephemeris_samples(data, samples)
    np.savez_compressed(args.out / "joint_samples.npz", timing_parameters=samples, ephemeris_btjd_period_duration=eph,
                        seed71=chains[0], seed137=chains[1], block30=boosts["block_30min"], block60=boosts["block_60min"])
    windows = predictions(data, samples, boosts, alternative_ephemerides, args.out)
    fitted, amps = data.model(best)
    seed_shift = (np.median(chains[0], axis=0) - np.median(chains[1], axis=0)) / samples.std(axis=0)
    out = dict(tic=116156680, status="exploratory timing model; unpublished", created_utc=datetime.now(timezone.utc).isoformat(),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), inputs=data.inputs,
               model="Common exposure-integrated trapezoid; per-event line and signed depth analytically marginalized; Gaussian depth prior sigma=0.02",
               parameter_names=["pivot_offset_minutes", "period_offset_seconds", "duration_hours", "ingress_fraction"],
               pivot_epoch=data.pivot, pivot_predicted_btjd=data.reference, prior_bounds=[LOWER.tolist(), UPPER.tolist()],
               n_points=len(data.t), n_events=len(data.events), best_theta=best.tolist(),
               physical_shape_timing_sensitivity=physical, extraction_sensitivity=alternatives,
               posterior_ephemeris=quantiles(eph), covariance_epoch_period=np.cov(eph[:, :2], rowvar=False).tolist(),
               correlation_epoch_period=float(np.corrcoef(eph[:, :2], rowvar=False)[0, 1]),
               sampler_runs=runs, seed_median_difference_over_posterior_sd=seed_shift.tolist(), bootstrap=boost_diagnostics,
               per_event=[dict(sector=e["sector"], epoch=e["epoch"], n_points=len(e["t"]), exposure_seconds=e["exposure"] * 86400,
                               point_error_ppm=e["error"] * 1e6, fitted_depth_ppm=amp * 1e6)
                          for e, amp in zip(data.events, amps)],
               future_windows=windows, seconds=time.time() - started,
               limitations=["Timing model does not measure a physical radius, establish source identity, or validate a planet.",
                            "Constant-period predictions do not include unknown transit timing variations or wrong-period aliases.",
                            "The trapezoid is approximate; physical-template and aperture/window shifts are sensitivity checks.",
                            "Window envelope includes nominal 95% posterior/block-bootstrap ranges and deterministic sensitivity padding; exact coverage is not calibrated.",
                            "UTC values include a geocentric barycentric correction with the builtin ephemeris; observing-site visibility is not evaluated.",
                            "Full windows omit extra pre/post-transit baseline that observers must add."])
    (args.out / "timing_refit.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    make_figure(data, best, samples, boosts, args.out)
    print("Ephemeris:", json.dumps(out["posterior_ephemeris"]), flush=True)
    print("Seed agreement:", seed_shift, flush=True)
    print("First future windows:", windows[:3], flush=True)


def make_figure(data, best, samples, boosts, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    take = samples[::max(1, len(samples) // 3000)]
    ax[0].scatter(take[:, 1], take[:, 0], s=2, alpha=.15, color="#234f70")
    for name, values in boosts.items():
        ax[0].scatter(values[:, 1], values[:, 0], s=8, alpha=.35, label=name)
    ax[0].set(xlabel="Period offset from 11.4674163 d (seconds)", ylabel="Pivot transit offset (minutes)", title="Joint timing uncertainty")
    ax[0].legend(fontsize=8)
    fitted, amps = data.model(best)
    phase = data.t - (data.reference + best[0] / 1440 + (data.epochs[data.event_id] - data.pivot) * (P0 + best[1] / 86400))
    h = data.shape(best)
    baseline = fitted + amps[data.event_id] * h
    ax[1].scatter(phase * 24, (data.y - baseline) * 1e6, s=2, color=".7", alpha=.4)
    grid = np.linspace(-4, 4, 600)
    mean_depth = float(np.median(amps))
    ax[1].plot(grid, -mean_depth * integrated_trapezoid(grid / 24, best[2] / 24, best[3], 200 / 86400) * 1e6, color="#a33b3b")
    ax[1].set(xlim=(-4, 4), ylim=(-12000, 12000), xlabel="Hours from refitted transit", ylabel="Local-baseline residual (ppm)", title="Seven sectors; event depths can differ")
    fig.suptitle("TIC 116156680: exploratory timing refit, not a planet validation", fontsize=12)
    fig.tight_layout(); fig.savefig(out / "timing_refit.png", dpi=160); plt.close(fig)


if __name__ == "__main__":
    main()
