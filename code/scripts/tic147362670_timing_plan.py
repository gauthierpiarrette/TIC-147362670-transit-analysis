"""Forecast TIC 147362670 using joint timing samples and explicit sensitivities.

Writes into the timing evidence folder only. Does not overwrite the outreach
package until its results have been reviewed. All visibility is offline geometry.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun
from astropy.time import Time
from astropy.utils import iers

import tic147362670_timing_refit as T
from tic147362670_observing_windows import SITES


def grid(lo, hi):
    n = max(2, int(np.ceil((hi-lo).sec/120))+1)
    return lo+(hi-lo)*np.linspace(0, 1, n)


def intervals(ensemble, epoch):
    mid = ensemble[:, 0]+epoch*ensemble[:, 1]
    return np.array([*np.percentile(mid, [2.5, 97.5]),
                     np.percentile(mid-ensemble[:, 2]/2, 2.5),
                     np.percentile(mid+ensemble[:, 2]/2, 97.5)])


def predictions(out=T.OUT):
    iers.conf.auto_download = False
    iers.conf.auto_max_age = None
    summary = json.loads((out/"timing_refit.json").read_text())
    samples = np.load(out/"joint_samples.npz")
    data = T.TimingData(out)
    posterior = samples["ephemeris_btjd_period_duration"]
    ensembles = {"posterior": posterior, **{key: T.C.ephemeris_samples(data, samples[key]) for key in ("block30", "block90")}}
    alternatives = np.array([v["ephemeris"] for v in summary["sensitivities"].values()])
    coord = SkyCoord(T.RA*u.deg, T.DEC*u.deg)
    start, stop = Time("2026-12-03").tdb.jd-2457000, Time("2027-06-01").tdb.jd-2457000
    rows = []
    for epoch in range(int(np.ceil((start-T.T00)/T.P0)), int(np.floor((stop-T.T00)/T.P0))+1):
        mids = posterior[:, 0]+epoch*posterior[:, 1]
        mid, duration = np.median(mids), np.median(posterior[:, 2])
        bounds = np.array([intervals(e, epoch) for e in ensembles.values()])
        lo, hi, full_lo, full_hi = bounds[:, 0].min(), bounds[:, 1].max(), bounds[:, 2].min(), bounds[:, 3].max()
        alternate_mid = alternatives[:, 0]+epoch*alternatives[:, 1]
        padding = max(abs(alternate_mid-mid))
        lo -= padding
        hi += padding
        full_lo -= padding
        full_hi += padding
        full_lo = min(full_lo, (alternate_mid-alternatives[:, 2]/2).min())
        full_hi = max(full_hi, (alternate_mid+alternatives[:, 2]/2).max())
        utc = T.utc_from_bjd(np.array([mid, lo, hi, full_lo, full_hi, full_lo-1/48, full_hi+1/48,
                                      mid-duration/2, mid+duration/2])+2457000)
        row = dict(epoch=epoch, status="exploratory_not_ready_for_scheduling",
                   midpoint_btjd=float(mid), midpoint_bjd_tdb=float(mid+2457000),
                   mid_utc=utc[0].isot, posterior_early_min=float((mid-bounds[0, 0])*1440),
                   posterior_late_min=float((bounds[0, 1]-mid)*1440),
                   planning_early_min=float((mid-lo)*1440), planning_late_min=float((hi-mid)*1440),
                   sensitivity_padding_min=float(padding*1440), full_event_start_utc=utc[3].isot,
                   full_event_end_utc=utc[4].isot, with_baseline_start_utc=utc[5].isot,
                   with_baseline_end_utc=utc[6].isot, nominal_duration_h=float(duration*24))
        nominal, wide = grid(utc[7], utc[8]), grid(utc[5], utc[6])
        for name, (lat, lon, alt) in SITES.items():
            loc = EarthLocation(lat=lat*u.deg, lon=lon*u.deg, height=alt*u.m)
            def ok(t):
                frame = AltAz(obstime=t, location=loc, pressure=0*u.hPa)
                return (coord.transform_to(frame).alt.deg > 30) & (get_sun(t).transform_to(frame).alt.deg < -12)
            nominal_ok, wide_ok = ok(nominal), ok(wide)
            row[name] = ("full_with_planning_margins" if np.all(wide_ok) else "full_nominal" if np.all(nominal_ok)
                         else "partial_nominal" if np.mean(nominal_ok) >= .5 else "")
        rows.append(row)
    with (out/"future_transits.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    T.save(out/"future_transits.json", dict(rows=rows, baseline_minutes_per_side=30,
        description="Exploratory union of nominal 95% posterior and residual-block ranges plus largest tested midpoint shift. Not a vetted scheduling envelope: an aperture alternative differs and some bootstrap durations reach the imposed upper bound. Constant-period assumption.",
        time_conversion="BJD_TDB to geocentric UTC, iterative Astropy builtin barycentric light travel time",
        visibility="Target >30 deg; Sun <-12 deg; 2-minute grid including endpoints; no weather, Moon, booking or instrument constraints.",
        inputs={"joint_samples.npz": T.sha(out/"joint_samples.npz"), "timing_refit.json": T.sha(out/"timing_refit.json")},
        script_sha256=T.sha(__file__)))
    for row in rows:
        sites = [(name, row[name]) for name in SITES if row[name].startswith("full")]
        if sites:
            print(row["mid_utc"], round(row["planning_early_min"], 1), round(row["planning_late_min"], 1), sites)
    return rows


def gaia_key_overlap(out=T.OUT):
    """Check timing of saved key Gaia epochs; no new flux or flags are selected."""
    saved = T.ROOT/"results/validation/tic147362670_gaia_quality_timing_2026-12-02.json"
    keys = json.loads(saved.read_text())["key_epochs"]
    samples = np.load(out/"joint_samples.npz")
    data = T.TimingData(out)
    ensembles = {"posterior": samples["ephemeris_btjd_period_duration"],
                 **{k: T.C.ephemeris_samples(data, samples[k]) for k in ("block30", "block90")}}
    result = {}
    for name, eph in ensembles.items():
        rows = []
        for key in keys:
            dt = (key["btjd"]-eph[:, 0]+eph[:, 1]/2) % eph[:, 1]-eph[:, 1]/2
            rows.append(dict(btjd=key["btjd"], fraction_within_refitted_duration=float(np.mean(abs(dt) < eph[:, 2]/2)),
                             offset_hours=T.C.quantiles(dt*24)))
        result[name] = rows
    T.save(out/"gaia_key_timing_check.json", dict(source_sha256=T.sha(saved), results=result,
        limitation="Timing consistency check of three previously selected epochs, not a fresh neighbor-exclusion test or calibrated eclipse probability."))


def figure(out=T.OUT):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    summary = json.loads((out/"timing_refit.json").read_text())
    values = np.load(out/"joint_samples.npz")
    data = T.TimingData(out)
    best = np.asarray(summary["best_theta"])
    model, amplitude = data.model(best)
    baseline = model+amplitude[data.event_id]*data.shape(best)
    shift = best[0]/1440+(data.epochs-data.pivot)*best[1]/86400
    hours = (data.dt0-shift[data.event_id])*24
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    ax = axes[0, 0]
    posterior = values["timing_parameters"]
    thin = posterior[::10]
    ax.scatter(thin[:, 1], thin[:, 0], s=2, alpha=.12, label="Posterior")
    for key in ("block30", "block90"):
        v = values[key]
        ax.scatter(v[:, 1], v[:, 0], s=7, alpha=.4, label=key)
    ax.set(xlabel="Period offset (s)", ylabel="Pivot-time offset (min)", title="Joint timing uncertainty")
    ax.legend(fontsize=8)
    ax = axes[0, 1]
    ax.scatter(hours, (data.y-baseline)*1e6, s=2, alpha=.2, color=".5")
    bins = np.linspace(-5, 5, 41)
    for lo, hi in zip(bins[:-1], bins[1:]):
        sel = (hours >= lo) & (hours < hi)
        if sel.sum() < 3:
            continue
        w = 1/data.error[data.event_id[sel]]**2
        residual = data.y[sel]-baseline[sel]
        ax.errorbar((lo+hi)/2, np.average(residual, weights=w)*1e6, yerr=1e6/np.sqrt(w.sum()), fmt="o", color="#1c5476", ms=3)
    ax.set(xlim=(-5, 5), ylim=(-1800, 1800), xlabel="Hours from fitted transit", ylabel="Baseline residual (ppm)", title="Six sectors, 16 events; 15-minute bins")
    ax = axes[1, 0]
    labels = [str(v["settings"]) if "settings" in v else "Original physical shape" for v in summary["sensitivities"].values()]
    epoch = 236
    ep = values["ephemeris_btjd_period_duration"]
    central = np.median(ep[:, 0]+epoch*ep[:, 1])
    offsets = [(v["ephemeris"][0]+epoch*v["ephemeris"][1]-central)*1440 for v in summary["sensitivities"].values()]
    ax.barh(np.arange(len(labels)), offsets, color="#447e9c")
    ax.axvline(0, color=".3", lw=1)
    ax.set_yticks(np.arange(len(labels)), labels, fontsize=7)
    ax.set(xlabel="Shift of 27 December prediction (min)", title="Deterministic sensitivity fits")
    ax = axes[1, 1]
    rows = json.loads((out/"future_transits.json").read_text())["rows"]
    epoch = np.array([r["epoch"] for r in rows])
    ax.plot(epoch, [r["posterior_early_min"] for r in rows], label="Posterior early, nominal 95%")
    ax.plot(epoch, [r["posterior_late_min"] for r in rows], label="Posterior late, nominal 95%")
    ax.plot(epoch, [r["planning_early_min"] for r in rows], label="Planning early", ls="--")
    ax.plot(epoch, [r["planning_late_min"] for r in rows], label="Planning late", ls="--")
    ax.set(xlabel="Transit epoch (December 2026–May 2027)", ylabel="Midpoint margin (min)", title="Covariance retained in predictions")
    ax.legend(fontsize=7)
    fig.suptitle("TIC 147362670: exploratory timing update, not planet validation", fontsize=13)
    fig.tight_layout()
    fig.savefig(out/"timing_refit.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    predictions()
    gaia_key_overlap()
    figure()
