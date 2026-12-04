# TIC 147362670 timing review — 3 December 2026

**Decision: the timing fit is complete, but it does not justify adopting its
narrow formal errors as observing margins.** Keep future windows provisional.

## Main fit

The saved extraction uses sectors 6, 7, 33, 87, 109 and 110, with the original
30-minute, 10-minute and 200-second integrations. The local timing fit uses 3,988
frames in 16 events, including one partial event with baseline on only one side.
It uses an integrated trapezoid, linear local baselines and signed per-event
depths. It has no stellar-density prior and does not estimate a physical radius.

The primary 1.8-pixel result is conditional on this photometry and noise model:

- Period median 9.2530258 d, 16th–84th percentiles 9.2529996–9.2530492 d.
- Original-reference epoch median 2217.86868 BTJD, 16th–84th percentiles
  2217.86481–2217.87279 BTJD. BTJD = BJD_TDB − 2457000.
- Duration median 4.21 h, 16th–84th percentiles 3.89–4.51 h.
- Epoch/period correlation −0.660. Joint samples are saved, not replaced with
  independent marginal error bars.
- Two independent 24-walker, 12,000-step runs agree. After half-chain burn-in,
  all parameters have more than 114 estimated autocorrelation times, and seed
  medians differ by at most 0.051 pooled standard deviations.

For 27 December, the primary median is **01:51:49 UTC**, about 29 minutes before
the original prediction. Its nominal 95% posterior midpoint interval alone is
about −13.5/+11.3 minutes. **That interval omits important sensitivity below.**

## Why the timing is still provisional

The 2.2-pixel aperture, shorter local window, two-sided-baseline selection,
original physical shape and leave-one-sector-out primary-aperture fits shift the
late-December prediction by at most about eight minutes. But the 1.5-pixel
extraction has a competing narrow solution roughly 59 minutes earlier than the
primary one. A transit-like local solution remains in that aperture, but has a
lower likelihood under this approximate timing model.

Post-fit diagnostics show that a sharp feature near epoch 229 in sector 109
drives much of this preference. The feature is substantially deeper in the
smallest aperture. This is a measurement/model sensitivity, not an established
astrophysical timing variation or a demonstrated detector artifact. No event or
frame was removed to force agreement.

The 30- and 90-minute residual-block tests each completed all 200 refits. Seven
and one refits, respectively, reached the seven-hour upper duration bound, and
some reached the triangular-shape limit. The posterior alone therefore does not
describe all the observed uncertainty. The exploratory envelope in
`future_transits.csv` includes these bootstrap ranges and the aperture shift,
but is explicitly **not ready for scheduling** and is not a calibrated bound.
In particular, its duration tail is limited by the model's imposed bounds.

The main-fit posterior and both bootstrap ensembles keep the three previously
selected Gaia neighbor epochs inside their fitted transit windows. This is
only a timing consistency check for those ensembles. It does not test the
competing small-aperture solution or replace the earlier Gaia source analysis.
The outreach report retains the original ephemerides for all earlier vetting.

## Files and reproduction

- `analysis_plan.md`: rules recorded before this timing fit, after earlier data
  had already been inspected. This was not a blind experiment.
- `extraction.json`, `photometry/`: input provenance and retained raw photometry.
- `timing_refit.json`, `joint_samples.npz`, individual chain/bootstrap files:
  complete primary results and sensitivity fits.
- `timing_review.json`, `aperture_timing_diagnostic.png`: post-fit diagnosis and
  decision against claiming precise observing windows.
- `future_transits.csv` / `.json`: provisional forecasts, site geometry and
  30-minute baselines. No weather, Moon, booking or instrument assessment.
- `previous_planning/`: unchanged copies of the previous observing notes/table.
- `verification.json`: numerical checks, package review and protected hashes.

From the project root, using the existing environment:

```sh
scripts/guarded.sh .venv/bin/python -B scripts/tic147362670_timing_refit.py extract --cache /private/tmp/tic147-timing-cutouts
scripts/guarded.sh .venv/bin/python -B scripts/tic147362670_timing_refit.py fit
.venv/bin/python -B scripts/tic147362670_timing_diagnostics.py
.venv/bin/python -B scripts/tic147362670_timing_plan.py
.venv/bin/python -B -m pytest -q tests/test_timing_refit.py tests/test_tic147_timing.py
```

Existing chain files are reused only for the same saved extraction/model in this
run. If inputs or model change, use a fresh output directory and record a new
plan. The prior candidate's timing code is imported in an isolated module and
was not edited. Sector 111 and its frozen prediction were not accessed/changed.
