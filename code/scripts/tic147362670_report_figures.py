"""Reproduce figure inputs and draw legible report figures; no survey/control rerun.

Usage: python scripts/tic147362670_report_figures.py INPUT_DIR [--prepare]
INPUT_DIR contains four public qlp{sector}.npz files. Gaia timing panels use
the archived 12 near-transit measurements, explicitly identified as a subset.
Saved original numerical outputs are read only. New provenance is recorded separately.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import tic147362670_requested_checks as A
import tic147362670_gaia_robustness as R
import new_sectors_test as N
from newstars.lightcurve import prepare
from newstars.search import stellar_density

OUT = ROOT / "results/validation/tic147362670_report_revision_2026-12-03"
PACKAGE = ROOT / "reports/tic147362670"
TIMING = ROOT / "results/validation/tic147362670_timing_2026-12-03"


def read(name):
    return json.loads((ROOT / "results/validation" / name).read_text())


def raw_images():
    raws = []
    for sector in A.QLP_SECTORS + A.NEW_SECTORS:
        c = pd.read_csv(TIMING / "photometry" / f"sector{sector}.csv")
        t = c.btjd.to_numpy()
        n = len(t)
        raws.append(dict(sector=sector, t=t, f=c.flux_r1p8.to_numpy(), fraw=c.flux_r1p8.to_numpy(),
                         fs=c.flux_r1p5.to_numpy(), fl=c.flux_r2p2.to_numpy(), x=np.zeros(n), y=np.zeros(n),
                         q=np.zeros(n, int), cad=np.round((t-t[0])/np.median(np.diff(t))).astype(int)))
    return raws


def prepare_inputs(inputs, saved):
    eph = A.ephemeris()
    A.set_constants(eph)
    qlp = []
    for sector in A.QLP_SECTORS:
        with np.load(inputs / f"qlp{sector}.npz", allow_pickle=False) as z:
            qlp.append({k: z[k] for k in ("sector", "t", "f", "fraw", "fs", "fl", "x", "y", "q", "cad")})
    tc = raw_images()
    arrays, checks = {}, {}
    for key, raws in (("i", qlp), ("ii", qlp + tc[-2:]), ("iii", tc)):
        lc, _ = A.clean(prepare(raws), eph["P"], eph["T0"])
        pg, curve = A.periodogram_summary(key, lc, stellar_density(eph), eph["P"])
        old = saved["periodograms"][key]
        assert pg["n_points"] == old["n_points"], (key, pg["n_points"], old["n_points"])
        for field in ("snr", "period", "depth_ppm", "duration_h"):
            np.testing.assert_allclose(pg["signal"][field], old["signal"][field], rtol=2e-5, atol=1e-5)
        arrays[f"period_{key}"], arrays[f"snr_{key}"] = curve
        checks[key] = dict(n_points=pg["n_points"], reproduced_signal=pg["signal"])
        if key == "iii":
            keep = ~A.C.transit_points(lc.t)
            sec = A.C.secondary_scan(lc.t[keep], lc.f[keep], lc.e[keep], full=True)
            for field in ("snr", "phase", "depth_ppm", "err_ppm"):
                np.testing.assert_allclose(sec["best"][field], saved["secondary"]["best"][field], rtol=2e-5, atol=1e-5)
            arrays["secondary_grid"], arrays["secondary_snr"] = sec["grid"], sec["snr"]
            checks["secondary"] = sec["best"]
    np.savez_compressed(OUT / "plot_arrays.npz", **arrays)
    checks["inputs_sha256"] = {str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else p.name:
                               hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in list(inputs.glob("qlp*.npz")) + list((TIMING / "photometry").glob("*.csv"))}
    checks["scope"] = "Three real periodograms and secondary scan reproduced. The 400 saved controls are unchanged."
    (OUT / "figure_reproduction.json").write_text(json.dumps(checks, indent=2))


def periodograms(saved):
    with np.load(OUT / "plot_arrays.npz") as z:
        data = dict(z)
    fig, axes = plt.subplots(3, 2, figsize=(7.1, 8.25))
    ax = axes.ravel()
    for j, (key, title) in enumerate((("i", "(a) QLP: four searched sectors"),
                                     ("ii", "(b) QLP + TESScut 109-110"),
                                     ("iii", "(c) Uniform TESScut: six sectors"))):
        a = ax[j]
        a.plot(data[f"period_{key}"], data[f"snr_{key}"], lw=.45, color="#245c8d", rasterized=True)
        s = saved["periodograms"][key]["signal"]
        a.set_xscale("log")
        a.set_xticks([.5, 1, 2, 5, 10, 30], labels=["0.5", "1", "2", "5", "10", "30"])
        a.set_ylim(0, np.nanmax(data[f"snr_{key}"])*1.32)
        a.annotate(f"9.25 d: S/N {s['snr']:.1f}", xy=(s["period"], s["snr"]),
                   xytext=(.04, .91), textcoords="axes fraction", fontsize=8, color="#a52c28",
                   arrowprops=dict(arrowstyle="->", lw=.7, color="#a52c28"))
        a.set(xlabel="Period (days)", ylabel="BLS S/N")
        a.set_title(title, loc="left", pad=7)
    controls = saved["controls"]
    cs = np.array([c["statistic"] for c in controls if c["statistic"] is not None])
    ss = np.array([c["secondary"]["snr"] for c in controls if c["secondary"] is not None])
    ax[2].axhline(np.percentile(cs,99), color=".4", ls="--", lw=.7)
    ax[3].hist(cs, bins=20, color=".65")
    ax[3].axvline(saved["periodograms"]["iii"]["signal"]["snr"], color="#a52c28", lw=1.2)
    ax[3].set(title="(d) Primary controls: 0/400 reach signal", xlabel="Strongest qualifying peak, BLS S/N", ylabel="Count")
    grid, snr = data["secondary_grid"], data["secondary_snr"]
    for fac in A.C.DUR_FACTORS:
        m = grid[:,0] == fac
        ax[4].plot(grid[m,1], snr[m], lw=.7, label=f"{fac*saved['ephemeris']['t14_hours']:.1f} h")
    ax[4].axhline(np.percentile(ss,99), color=".4", ls="--", lw=.7)
    ax[4].axvline(.5, color=".5", ls=":", lw=.7)
    ax[4].set(title="(e) Secondary scan: six durations", xlabel="Orbital phase (primary at 0)", ylabel="Box S/N")
    ax[4].legend(ncol=3, fontsize=7, loc="upper center", bbox_to_anchor=(.5,-.28), frameon=False)
    ax[5].hist(ss, bins=25, color=".65")
    ax[5].axvline(saved["secondary"]["best"]["snr"], color="#a52c28", lw=1.2)
    ax[5].set(title="(f) Secondary controls: 16/400 reach dip", xlabel="Strongest qualifying box, S/N", ylabel="Count")
    for a in ax:
        a.tick_params(labelsize=8)
        a.title.set_fontsize(8.5)
        a.xaxis.label.set_size(8)
        a.yaxis.label.set_size(8)
    for a in (ax[3],ax[5]):
        a.yaxis.set_major_locator(MaxNLocator(integer=True))
    fig.subplots_adjust(left=.095,right=.99,top=.965,bottom=.105,hspace=.48,wspace=.31)
    fig.savefig(PACKAGE / "fig2_periodograms_scrambles_secondary.png", dpi=240)
    plt.close(fig)


def recovery():
    saved = read("TIC147362670_new_sectors_2026-12-02.json")
    fp = json.loads((ROOT / "results/bright_km100/stress/TIC147362670.json").read_text())["fit_prior"]
    N.G = dict(period=saved["ephemeris"]["period"], t0=saved["ephemeris"]["t0"], t14=fp["t14_hours"]["median"]/24)
    raws = raw_images()
    panels = []
    for title, part in (("Sectors 6, 7, 33, 87",raws[:-2]),("Unused sectors 109, 110",raws[-2:])):
        t = np.concatenate([r["t"] for r in part])
        f = np.concatenate([N.flatten(r["t"],r["f"]) for r in part])
        panels.append((title,t,f))
    fig,axes=plt.subplots(1,2,figsize=(7.1,2.05),sharey=True)
    dur=N.G['t14']*24
    span=3*dur
    for ax,(title,t,rel) in zip(axes,panels):
        hours=((t-N.G['t0']+.5*N.G['period'])%N.G['period']-.5*N.G['period'])*24
        m=np.isfinite(rel)&(abs(hours)<span)
        ax.scatter(hours[m],rel[m]*1e6,s=1,color='.75',rasterized=True)
        edges=np.arange(-span,span+1e-4,max(dur/6,.2));idx=np.digitize(hours[m],edges)
        bx,by,be=[],[],[]
        for k in range(1,len(edges)):
            v=rel[m][idx==k]*1e6
            if len(v)>=4:
                bx.append(.5*(edges[k-1]+edges[k]));by.append(v.mean());be.append(v.std(ddof=1)/np.sqrt(len(v)))
        ax.errorbar(bx,by,yerr=be,fmt='o',ms=2.5,color='#245c8d',elinewidth=.6)
        ax.axvspan(-.5*dur,.5*dur,color='#f2d7d5',alpha=.5,lw=0)
        ax.axhline(0,color='.4',lw=.6)
        ax.axhline(-saved['old']['depth_ppm'],color='#a52c28',ls='--',lw=.7)
        lim=max(1500,4*saved['old']['depth_ppm'])
        ax.set_ylim(-lim,.8*lim)
        ax.set(title=title,xlabel='Hours from predicted mid-transit')
        ax.tick_params(labelsize=7)
    axes[0].set_ylabel('Relative flux (ppm)')
    fig.tight_layout(pad=.5,w_pad=.8)
    fig.savefig(PACKAGE/'fig1_new_sectors.png',dpi=240)
    plt.close(fig)


def gaia(inputs):
    fp = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())["fit_prior"]
    period, t0 = fp["period"]["median"], fp["t0"]["median"]
    archived = read("tic147362670_gaia_robustness_2026-12-02.json")
    rows = archived['neighbour']['epochs_near_transit']
    t=np.array([p['btjd'] for p in rows])
    fn=np.array([p['flux'] for p in rows])
    en=np.array([p['err'] for p in rows])
    scale=archived['neighbour']['error_scale']
    previous = read("tic147362670_gaia_quality_timing_2026-12-02.json")
    assert len(t)==12 and previous["n_epochs"]==150
    np.testing.assert_allclose(scale,previous["error_scale"],rtol=1e-9)
    for point in previous["key_epochs"]:
        k = np.argmin(abs(t-point["btjd"]))
        np.testing.assert_allclose([t[k],fn[k],en[k]],[point["btjd"],point["flux"],point["err"]],atol=1e-10)
    dt = ((t-t0+.5*period)%period-.5*period)*24
    key = abs(dt)<R.T14*12
    current=read('tic147362670_consistency_gaia_timing_saved_epochs_2026-12-03.json')
    cases=list(current['ephemerides'].values())
    main=cases[1]
    dt_main=((t-main['T0_btjd']+.5*main['P'])%main['P']-.5*main['P'])*24
    alt=json.loads((TIMING/'aperture_optimizer_check.json').read_text())['original']['ephemeris']
    dt_alt=((t-alt[0]+.5*alt[1])%alt[1]-.5*alt[1])*24
    highlight=np.array([any(abs(tt-p['btjd'])<1e-6 for p in previous['key_epochs']) for tt in t])
    fig,ax = plt.subplots(1,2,figsize=(7.1,2.4),sharey=True)
    for a,dx,half,title in zip(ax,(dt_main,dt_alt),(main['T14_h']/2,alt[2]*12),
                              ('(a) Main six-sector solution','(b) Short 1.5-pixel solution')):
        a.errorbar(dx[~highlight],fn[~highlight],en[~highlight],fmt='o',ms=3,lw=.6,color='.45')
        a.errorbar(dx[highlight],fn[highlight],en[highlight],fmt='o',ms=4,lw=.7,color='#245c8d')
        a.axvspan(-half,half,color='#f2d7d5')
        a.axvspan(-.7*half,.7*half,color='#e6b5b2')
        a.axhline(1-R.D_G,color="#a52c28",ls="--",lw=.8)
        a.axhline(1,color=".4",lw=.4)
        a.set_ylim(.983,1.012)
        a.set_xlim(-4.5,4.5)
        a.tick_params(labelsize=8)
        a.set(title=title,xlabel='Hours from predicted mid-transit')
    ax[0].set_ylabel('Relative G-band flux')
    fig.tight_layout(pad=1.0,w_pad=1.3)
    fig.savefig(PACKAGE / "fig3_gaia_neighbour.png",dpi=240)
    plt.close(fig)
    current_out=ROOT/'results/validation/tic147362670_report_consistency_update_2026-12-03'
    current_out.mkdir(exist_ok=True)
    np.savez_compressed(current_out / "gaia_plot_arrays.npz",btjd=t,relative_flux=fn,scaled_error=en,
                        original_offset_hours=dt,main_offset_hours=dt_main,short_offset_hours=dt_alt)
    (current_out / "gaia_figure_reproduction.json").write_text(json.dumps(dict(
        n_plotted_epochs=len(t),n_epochs_in_original_analysis=150,error_scale=scale,n_inside_original=int(key.sum()),
        original_three_epochs_reproduced=True,
        selection='All 12 previously archived epochs within one original T14 of transit center. Same points in both panels.',
        source='tic147362670_gaia_robustness_2026-12-02.json neighbour.epochs_near_transit',
        main_core_count=int(np.sum(abs(dt_main)<.35*main['T14_h'])),
        short_core_count=int(np.sum(abs(dt_alt)<.35*alt[2]*24)),
        comparison_source='tic147362670_consistency_gaia_timing_saved_epochs_2026-12-03.json',
        limitation='Public epoch re-download failed. This figure shows the same archived subset under fixed main and short-duration models, not all 150 epochs. Original normalization and error scale retained.'),indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path)
    p.add_argument("--prepare",action="store_true")
    a=p.parse_args()
    OUT.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size":9,"axes.titlesize":9,"axes.labelsize":8})
    saved=read("tic147362670_requested_checks_2026-12-02.json")
    if a.prepare:
        prepare_inputs(a.inputs,saved)
    periodograms(saved)
    recovery()
    gaia(a.inputs)
    print("Wrote three figures; original numerical outputs unchanged.")


if __name__ == "__main__":
    main()
