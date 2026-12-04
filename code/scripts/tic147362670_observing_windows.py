"""Predicted transits of TIC 147362670 from December 2026 to May 2027 and their visibility from six LCO sites.

Offline geometry only (no booking, no external state). Ephemeris: converged stage, seed 7 (sectors 6, 7, 33 and 87), the
same as the sector-111 prediction (results/validation/TIC147362670_s111_prediction_2026-12-02.md). Timing uncertainty:
the posterior's lower and upper half-widths propagated linearly, P and T0 independent. Criteria at each site: Sun below
-12 degrees and the star above 30 degrees altitude.
- "full+margins": the transit (T14) widened by 2 sigma of timing on each side plus 30 minutes of baseline before and
  after is entirely observable;
- "full": the nominal transit (T14 at the predicted time) is entirely observable;
- "partial": at least half of the nominal transit is observable.
These are planning envelopes, not calibrated limits.

Corrected on 2 December 2026 (night), after a review: the first version printed barycentric (BJD_TDB) times as if they
were UTC. Times are now converted to UTC at the geocentre: BJD_TDB minus the barycentric light-travel time toward the
star, then TDB to UTC (the difference between sites is under 0.1 s). The first version also reported only
"full+margins", which none of the transits reached, and so understated the nominal coverage.

Output: reports/tic147362670/transit_windows.csv.
Run from the project root: .venv/bin/python scripts/tic147362670_observing_windows.py
"""
from __future__ import annotations

import csv
import json
import warnings
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun
from astropy.time import Time
from astropy.utils import iers
from astropy.utils.exceptions import AstropyWarning

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/tic147362670/transit_windows.csv"
SITES = {  # latitude, east longitude, altitude (m), LCO site table
    "Cerro Tololo, Chile": (-30.1674, -70.8048, 2198),
    "Sutherland, South Africa": (-32.38, 20.81, 1760),
    "Siding Spring, Australia": (-31.2733, 149.071, 1116),
    "Teide, Spain": (28.3, -16.5097222, 2330),
    "McDonald, Texas": (30.6797, -104.0151, 2070),
    "Haleakala, Hawaii": (20.7075, -156.2564, 3055),
}


def main():
    iers.conf.auto_download = False
    warnings.simplefilter("ignore", AstropyWarning)
    rec = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())
    fp = rec["fit_prior"]
    P, T0, T14 = fp["period"]["median"], fp["t0"]["median"], fp["t14_hours"]["median"] / 24.0
    sPlo, sPhi, sT0 = fp["period"]["minus"], fp["period"]["plus"], 0.5 * (fp["t0"]["minus"] + fp["t0"]["plus"])
    star = SkyCoord(float(rec["ra"]) * u.deg, float(rec["dec"]) * u.deg)
    start, end = Time("2026-12-03").jd - 2457000, Time("2027-05-31").jd - 2457000
    geo = EarthLocation.from_geocentric(0 * u.m, 0 * u.m, 0 * u.m)

    def bjd_to_utc(btjd):
        """BJD_TDB - 2457000 -> astropy Time in UTC at the geocentre (light-travel time iterated twice)."""
        tb = Time(np.atleast_1d(btjd) + 2457000, format="jd", scale="tdb", location=geo)
        t_obs = tb
        for _ in range(2):
            t_obs = tb - t_obs.light_travel_time(star, kind="barycentric")
        return t_obs.utc

    rows = []
    for n in range(int(np.ceil((start - T0) / P)), int(np.floor((end - T0) / P)) + 1):
        mid = T0 + n * P
        lo, hi = np.hypot(sT0, n * sPlo), np.hypot(sT0, n * sPhi)
        w0, w1 = mid - 0.5 * T14 - 2 * lo - 1 / 48, mid + 0.5 * T14 + 2 * hi + 1 / 48
        times = bjd_to_utc(np.linspace(w0, w1, 60))
        tr = bjd_to_utc(np.linspace(mid - 0.5 * T14, mid + 0.5 * T14, 30))
        m_utc = bjd_to_utc(mid)[0]
        row = dict(epoch=n, mid_btjd=round(mid, 4), mid_utc=m_utc.iso[:19],
                   sigma_early_h=round(lo * 24, 2), sigma_late_h=round(hi * 24, 2),
                   window_utc=f"{bjd_to_utc(w0)[0].iso[:16]} to {bjd_to_utc(w1)[0].iso[11:16]}")
        for name, (lat, lon, alt) in SITES.items():
            loc = EarthLocation(lat=lat * u.deg, lon=lon * u.deg, height=alt * u.m)

            def ok(tt):
                frame = AltAz(obstime=tt, location=loc)
                return (star.transform_to(frame).alt > 30 * u.deg) & (get_sun(tt).transform_to(frame).alt < -12 * u.deg)

            okw, okt = ok(times), ok(tr)
            row[name] = ("full+margins" if bool(np.all(okw)) else "full" if bool(np.all(okt))
                         else "partial" if bool(np.mean(okt) >= 0.5) else "")
        rows.append(row)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        sites = ", ".join(f"{k.split(',')[0]} ({v})" for k, v in r.items() if k in SITES and v)
        print(f"{r['epoch']} {r['mid_utc']} UTC (-{r['sigma_early_h']}/+{r['sigma_late_h']} h): {sites or '-'}")
    print("wrote", OUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
