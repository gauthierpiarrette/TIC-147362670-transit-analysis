"""Check 3 of results/validation/tic147362670_consistency_checks_plan_2026-12-03.md (3 December 2026): is the competing
1.5-pixel timing solution of TIC 147362670 carried by one event? Exploratory, not blind (see the plan).

The timing model of scripts/tic147362670_timing_refit.py (another assistant's script) is imported unchanged, with the
saved aperture photometry of results/validation/tic147362670_timing_2026-12-03/photometry/. Nothing is downloaded.
Here only the set of events changes: all 16, without sector 109 epoch 229, and (1.5 px) each event left out in turn.
Removing an event is a sensitivity test; the all-event result stays the primary one.

    .venv/bin/python scripts/tic147362670_consistency_timing_mode.py
Output: results/validation/tic147362670_consistency_timing_mode_2026-12-03.json
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "scripts/tic147362670_timing_refit.py"
spec = importlib.util.spec_from_file_location("_tic147_timing", SRC)
T = importlib.util.module_from_spec(spec)
sys.modules["_tic147_timing"] = T
spec.loader.exec_module(T)
OUT = ROOT / "results/validation/tic147362670_consistency_timing_mode_2026-12-03.json"
REVIEW = json.loads((T.OUT / "timing_review.json").read_text())
MAIN15, ALT15 = (np.array(m["theta"]) for m in REVIEW["modes"]["flux_r1p5"])
APERTURES = ("flux_r1p5", "flux_r1p8", "flux_r2p2")


class Subset(T.TimingData):
    """The script's TimingData with some events left out; the arrays are rebuilt exactly as in its __init__."""

    def __init__(self, aperture, drop=()):
        super().__init__(aperture=aperture)
        events = [e for e in self.events if e["epoch"] not in drop]
        self.events = events
        self.t = np.concatenate([e["t"] for e in events])
        self.y = np.concatenate([e["y"] for e in events])
        self.exposure = np.concatenate([e["exposure"] for e in events])
        self.event_id = np.concatenate([np.full(len(e["t"]), i, int) for i, e in enumerate(events)])
        self.epochs = np.array([e["epoch"] for e in events])
        self.dt0 = self.t - (T.T00 + self.epochs[self.event_id] * T.P0)
        self.error = np.array([e["error"] for e in events])
        self.n = np.bincount(self.event_id)
        rawx = self.dt0 / T.D0
        self.x = rawx - (np.bincount(self.event_id, weights=rawx) / self.n)[self.event_id]
        self.xx = np.bincount(self.event_id, weights=self.x**2)
        self.set_y(self.y)


def local(data, start):
    bounds = list(zip(T.C.LOWER + 1e-6, T.C.UPPER - 1e-6))
    start = np.clip(np.asarray(start, float), T.C.LOWER + 1e-5, T.C.UPPER - 1e-5)
    fit = minimize(lambda th: -data.log_prob(th), start, method="L-BFGS-B", bounds=bounds,
                   options=dict(maxiter=700, ftol=1e-12, gtol=1e-6))
    return dict(theta=[float(x) for x in fit.x], log_probability=float(-fit.fun), success=bool(fit.success))


def solve(data):
    """The script's own multistart, plus starts at the two saved 1.5-pixel modes."""
    multi = T.optimize(data, multistart=True)
    cands = [dict(theta=[float(x) for x in multi.x], log_probability=float(-multi.fun), success=True, start="multistart"),
             dict(**local(data, MAIN15), start="transit-like 1.5-px mode"), dict(**local(data, ALT15), start="competing 1.5-px mode")]
    best = max(cands, key=lambda c: c["log_probability"])
    return dict(best=best, from_transit_like_start=cands[1], from_competing_start=cands[2], n_events=len(data.events))


def brief(th):
    return f"pivot {th[0]:+6.1f} min, period {th[1]:+6.2f} s, duration {th[2]:.2f} h, ingress {th[3]:.2f}"


def main():
    t0 = time.time()
    out = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), label="exploratory sensitivity test, not blind",
               plan="results/validation/tic147362670_consistency_checks_plan_2026-12-03.md",
               script=str(Path(__file__).relative_to(ROOT)), script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               timing_script_sha256=hashlib.sha256(SRC.read_bytes()).hexdigest(),
               parameter_names=["pivot_offset_minutes", "period_offset_seconds", "duration_hours", "ingress_fraction"],
               saved_modes_1p5=dict(transit_like=MAIN15.tolist(), competing=ALT15.tolist()), all_events={}, without_epoch_229={},
               leave_one_out_1p5=[])
    for ap in APERTURES:
        for key, drop in (("all_events", ()), ("without_epoch_229", (229,))):
            r = solve(Subset(ap, drop))
            out[key][ap] = r
            b, c = r["best"], r["from_competing_start"]
            print(f"{ap} {key} ({r['n_events']} events): best {brief(b['theta'])}, logp {b['log_probability']:.1f} [{b['start']}]; "
                  f"from the competing start: {brief(c['theta'])}, logp {c['log_probability']:.1f}", flush=True)
    full = Subset("flux_r1p5")
    for e in full.events:
        r = solve(Subset("flux_r1p5", (e["epoch"],)))
        row = dict(dropped_sector=int(e["sector"]), dropped_epoch=int(e["epoch"]), **r)
        out["leave_one_out_1p5"].append(row)
        print(f"1.5 px without epoch {e['epoch']:>4} (sector {e['sector']}): best {brief(r['best']['theta'])}, "
              f"logp {r['best']['log_probability']:.1f}", flush=True)
    ref = np.array(out["all_events"]["flux_r1p8"]["best"]["theta"])
    w = np.array(out["without_epoch_229"]["flux_r1p5"]["best"]["theta"])
    back = bool(w[2] > 3.0 and abs(w[0] - ref[0]) < 15.0)
    others = [r for r in out["leave_one_out_1p5"] if r["dropped_epoch"] not in (229, -81)]
    others_change = [r["dropped_epoch"] for r in others if r["best"]["theta"][2] > 3.0 and abs(r["best"]["theta"][0] - ref[0]) < 15.0]
    in_other_ap = [ap for ap in ("flux_r1p8", "flux_r2p2") if out["all_events"][ap]["best"]["theta"][2] < 3.0]
    if in_other_ap or not back:
        reading = "real alternative (by the plan's rule)"
    elif others_change:
        reading = "returns to the transit-like solution without epoch 229, but also without: " + ", ".join(map(str, others_change))
    else:
        reading = "carried by one event (epoch 229)"
    out["reading"] = reading
    out["seconds"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print("reading:", reading); print("wrote", OUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
