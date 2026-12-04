"""Post-fit diagnostics of the aperture-dependent timing result; no data cuts.

These checks were chosen after the main fit, so they are exploratory. They do not
replace it or promote a preferred aperture. They identify limitations for sharing.
"""
import json

import numpy as np

import tic147362670_timing_refit as T


def contributions(data, theta):
    shape = data.detrend(data.shape(theta))
    den = np.bincount(data.event_id, weights=shape**2)/data.error**2
    cross = np.bincount(data.event_id, weights=shape*data.yp)/data.error**2
    return -.5*(data.chi_base-cross**2/(den+T.C.AMP_SIGMA**-2)+np.log1p(T.C.AMP_SIGMA**2*den))


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = T.OUT
    summary = json.loads((out/"timing_refit.json").read_text())
    best = np.asarray(summary["best_theta"])
    alt = np.asarray(summary["sensitivities"]["{'aperture': 'flux_r1p5'}"]["theta"])
    samples = np.load(out/"joint_samples.npz")
    modes = {}
    for aperture in ("flux_r1p5", "flux_r1p8", "flux_r2p2"):
        data = T.TimingData(aperture=aperture)
        fits = [T.optimize(data, seed) for seed in (best, alt)]
        modes[aperture] = [dict(theta=f.x.tolist(), log_probability=float(-f.fun)) for f in fits]
    data = T.TimingData(aperture="flux_r1p5")
    near = np.asarray(modes["flux_r1p5"][0]["theta"])
    delta = contributions(data, alt)-contributions(data, near)
    residuals = {}
    for key in ("block30", "block90"):
        v = samples[key]
        residuals[key] = dict(n=len(v), duration_at_upper_bound=int((v[:, 2] > 6.99).sum()),
                              ingress_at_upper_bound=int((v[:, 3] > .4998).sum()),
                              parameter_quantiles=T.C.quantiles(v))
    period = samples["ephemeris_btjd_period_duration"][:, 1]
    oldmid = T.T00+236*T.P0
    posterior_mid = samples["ephemeris_btjd_period_duration"][:, 0]+236*period
    diagnostic = dict(label="Post-fit exploratory diagnostics; no data removed or primary result replaced.",
                      modes=modes, bootstrap_boundaries=residuals,
                      event_log_probability_differences=[dict(sector=e["sector"], epoch=e["epoch"], difference=float(v))
                                                         for e, v in zip(data.events, delta)],
                      december27_shift_from_original_minutes=float((np.median(posterior_mid)-oldmid)*1440),
                      ready_for_precise_scheduling=False,
                      reason="Small-aperture alternative is about one hour earlier; duration bootstrap is boundary-limited. Formal primary posterior alone understates processing/noise sensitivity.",
                      scope="No new detection test, host assignment, radius fit or planet probability. Older Gaia tests retain their original ephemeris.",
                      script_sha256=T.sha(__file__))
    T.save(out/"timing_review.json", diagnostic)

    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    for sector, epoch, ax in ((109, 229, axes[0]), (110, 231, axes[1])):
        source = np.genfromtxt(out/f"photometry/sector{sector}.csv", delimiter=",", names=True)
        dt = (source["btjd"]-T.T00-epoch*T.P0)*24
        for i, ap in enumerate(("flux_r1p5", "flux_r1p8", "flux_r2p2")):
            d = T.TimingData(aperture=ap)
            idx = np.flatnonzero(d.epochs == epoch)[0]
            mask = d.event_id == idx
            model, amps = d.model(best)
            base = model+amps[d.event_id]*d.shape(best)
            offset = i*2200
            time = (d.t[mask]-T.T00-epoch*T.P0)*24
            ax.plot(time, (d.y[mask]-base[mask])*1e6+offset, ".", ms=3, alpha=.7, label=f"{ap[-3:].replace('p', '.')} px (offset {offset} ppm)")
        ax.axvline((best[0]/1440+(epoch-d.pivot)*best[1]/86400)*24, color=".3", ls="--", label="Primary fitted center")
        ax.axvline((alt[0]/1440+(epoch-d.pivot)*alt[1]/86400)*24, color="#a33b3b", ls=":", label="Small-aperture alternative")
        ax.set(title=f"Sector {sector}, epoch {epoch}", ylabel="Local-baseline residual + offset (ppm)", xlim=(-4, 4))
    axes[0].legend(fontsize=8, loc="lower right")
    axes[1].set_xlabel("Hours from original predicted center")
    fig.suptitle("TIC 147362670: aperture-sensitive structure near one event\nDiagnostic only; no exposures or events removed")
    fig.tight_layout()
    fig.savefig(out/"aperture_timing_diagnostic.png", dpi=160)
    plt.close(fig)
    print(json.dumps({"modes": modes, "bootstrap_boundaries": residuals, "decision": diagnostic["reason"]}, indent=2))


if __name__ == "__main__":
    main()
