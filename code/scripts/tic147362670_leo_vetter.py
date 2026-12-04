"""LEO-Vetter flux-level vetting of TIC 147362670 (Kunimoto et al. 2025, AJ 170, 280; package leo-vetter 1.2.0).

Why: the vet-candidate skill lists LEO-Vetter among the standard checks; it was also used
for TIC 116156680 as the kind of automated vetting the TESS pipelines apply. TIC 147362670 is the strongest new
candidate (bright K/M search; seen in unused sectors 109-110; SURVIVES the converged stage with seeds 7, 1, 2).

Rules, fixed before the first run (2 December 2026, about 17:55 CET; same as scripts/tic116156680_leo_vetter.py):
1. Run A (primary): the QLP light curves of the searched sectors 6, 7, 33, 87, prepared with the pipeline's prepare()
   with the transits masked over 2.4 search durations (inputs from scripts/tic147362670_leo_inputs.py).
2. Run B (all data): run A plus sectors 109 and 110 from TESScut images (1.8-pixel aperture), prepared the same way.
3. Ephemeris given to LEO-Vetter: the converged-stage seed-7 medians (P, T0, T14); LEO-Vetter refits its own models.
4. Star: TIC radius and mass with their errors; Teff 5219 K with +/- 150 K assumed (only for the equilibrium temperature
   and insolation); log g and density from M and R; quadratic limb darkening from LEO-Vetter's Claret (2017) tables.
5. Thresholds: LEO-Vetter's defaults (thresholds._default_thresholds), unchanged. A run "passes" if it fails no
   false-alarm (FA) test and no false-positive (FP) test; otherwise every failed test is listed with its metrics. The
   pixel-level test is not part of this script (flux-level only).
6. Run A is reported as "LEO-Vetter on the data the pipelines had"; run B beside it. Nothing is changed after seeing
   the results; any further run is labelled exploratory.

Outputs: results/validation/tic147362670_leo_vetter_2026-12-02.json and LEO-Vetter's summary plots (_A.png, _B.png).

    <leo-env>/bin/python scripts/tic147362670_leo_vetter.py <inputs folder>
"""
from __future__ import annotations

import contextlib
import hashlib
import importlib.metadata
import io
import json
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from leo_vetter import plots  # noqa: E402
from leo_vetter import thresholds as th  # noqa: E402
from leo_vetter.main import TCELightCurve  # noqa: E402
from leo_vetter.stellar import quadratic_ldc  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/validation/tic147362670_leo_vetter_2026-12-02"
TIC = 147362670
E_TEFF_ASSUMED = 150.0
FA_TESTS = [th.weak, th.invalid_transits, th.bad_shape, th.non_unique, th.chases, th.dmm, th.single_event,
            th.bad_fit, th.sinusoidal, th.unphysical_duration, th.asymmetric, th.chi, th.data_gapped]
FP_TESTS = [th.odd_even, th.vshaped, th.large, th.secondary]


def to_py(v):
    if isinstance(v, (np.floating, float)):
        return None if not np.isfinite(v) else float(v)
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    return v


def plot_prepared_summary(tlc, star, path):
    """Label the repeated prepared input honestly when no raw flux was supplied."""
    plots.plot_summary(tlc, star, save_fig=False)
    figure = plt.gcf()
    replacements = {"Raw": "Detrended input", "Detrended": "Same input (repeated)"}
    counts = dict.fromkeys(replacements, 0)
    for axis in figure.axes:
        for label in axis.texts:
            original = label.get_text()
            if original in replacements:
                label.set_text(replacements[original])
                counts[original] += 1
    try:
        if any(count != 1 for count in counts.values()):
            raise RuntimeError(f"Unexpected LEO-Vetter plot labels: {counts}")
        figure.savefig(path, bbox_inches="tight", dpi=150)
    finally:
        plt.close(figure)


def vet(label, t, f, e, sec, st, P, T0, dur_h):
    o = np.argsort(t)
    t, f, e, sec = t[o], f[o], e[o], sec[o]
    tlc = TCELightCurve(TIC, t, f, f, e, P, T0, dur_h / 24.0)
    log = io.StringIO()
    with contextlib.redirect_stdout(log):
        tlc.compute_flux_metrics(st, verbose=True)
    tests = []
    for case, fns in (("FA", FA_TESTS), ("FP", FP_TESTS)):
        for fn in fns:
            flag, msg = fn(tlc.metrics, th._default_thresholds)
            tests.append(dict(case=case, test=fn.__name__, failed=bool(flag), message=msg))
    fa = bool(th.check_thresholds(tlc.metrics, "FA"))
    fp = bool(th.check_thresholds(tlc.metrics, "FP"))
    assert fa == any(x["failed"] for x in tests if x["case"] == "FA")
    assert fp == any(x["failed"] for x in tests if x["case"] == "FP")
    png = OUT.parent / f"{OUT.name}_{label}.png"
    with contextlib.redirect_stdout(io.StringIO()):
        plot_prepared_summary(tlc, st, png)
    per_transit = [dict(epoch=int(ep), SES=to_py(s), chases=to_py(c), rubble=to_py(r), redchi2=to_py(x))
                   for ep, s, c, r, x in zip(tlc.tran_epochs, tlc.SES, tlc.chases, tlc.rubble, tlc.redchi2)]
    return dict(sectors=sorted(set(int(s) for s in sec)), n_points=int(len(t)), failed_FA=fa, failed_FP=fp,
                passes=not (fa or fp), failed_tests=[x["message"] for x in tests if x["failed"]], tests=tests,
                metrics={k: to_py(v) for k, v in tlc.metrics.items()}, per_transit=per_transit,
                plot=str(png.relative_to(ROOT)), log=log.getvalue())


def main():
    inp = Path(sys.argv[1])
    meta = json.loads((inp / "meta.json").read_text())
    P, T0, dur_h = meta["period"], meta["t0"], meta["duration_hours"]
    s = meta["star"]
    rad, e_rad, mass, e_mass, teff = s["rad"], s["e_rad"], s["mass"], s["e_mass"], s["Teff"]
    logg = 4.438 + np.log10(mass) - 2 * np.log10(rad)
    u1, u2 = quadratic_ldc(teff, logg)
    st = dict(rad=rad, e_rad=e_rad, mass=mass, e_mass=e_mass, Teff=teff, e_Teff=E_TEFF_ASSUMED, logg=float(logg),
              rho=mass / rad ** 3, u1=float(u1), u2=float(u2))
    a = pd.read_csv(inp / "runA.csv")
    b = pd.read_csv(inp / "runB_new.csv")
    t0 = time.time()
    runs = dict(A=vet("A", a.t.to_numpy(), a.f.to_numpy(), a.e.to_numpy(), a.sector.to_numpy(), st, P, T0, dur_h),
                B=vet("B", np.r_[a.t, b.t], np.r_[a.f, b.f], np.r_[a.e, b.e], np.r_[a.sector, b.sector], st, P, T0, dur_h))
    out = dict(tic=TIC, created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               script=str(Path(__file__).relative_to(ROOT)),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               leo_vetter_version=importlib.metadata.version("leo-vetter"), thresholds=th._default_thresholds,
               ephemeris=dict(period=P, t0_btjd=T0, duration_hours=dur_h, source=meta["ephemeris_source"]),
               inputs=meta, star=st, runs=runs, seconds=round(time.time() - t0, 1))
    OUT.with_suffix(".json").write_text(json.dumps(out, indent=1, default=to_py))
    for k, r in runs.items():
        m = r["metrics"]
        print(f"run {k}: sectors {r['sectors']}, {r['n_points']} points, transits {m.get('N_transit')}, "
              f"MES {m.get('MES')}, new_MES {m.get('new_MES')} ({m.get('new_N_transit')} good transits), passes={r['passes']}")
        for msg in r["failed_tests"]:
            print("   FAILED:", msg)
    print("wrote", OUT.with_suffix(".json").relative_to(ROOT))


if __name__ == "__main__":
    main()
