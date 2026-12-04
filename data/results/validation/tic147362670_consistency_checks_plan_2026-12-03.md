# TIC 147362670: three further checks of the report (plan written 3 December 2026, 15:57 CET)

These checks concern the timing sensitivity and
the TESS-SPOC light curves. This plan is written before the three scripts are run, but it is NOT blind: the saved
timing diagnostics, the first-look screen of the TESS-SPOC light curves and the earlier Gaia result had been read.
All three are labelled exploratory. No report file is changed by these checks.

## Check 1. Gaia DR4 photometry of the G 13.8 neighbour under each timing solution
Script: `scripts/tic147362670_consistency_gaia_timing.py`. Star: Gaia DR3 2947768237159283072 (27.8" from the target).
Epoch photometry from ESA DataLink (memory only). The unchanged `photometry_test` of
`scripts/gaia_dr4_epoch_checks.py` (in transit |dt| < 0.35 T14, out of transit |dt| > T14, errors scaled to the
out-of-transit scatter) is applied with needed depth 1.34% (G band, all of the neighbour's light in the aperture) for
these ephemerides:
- A: the report's page-1 ephemeris (converged seed 7);
- B: the six-sector timing fit, 1.8-pixel aperture (posterior median);
- C: its 2.2-pixel solution; D: the transit-like mode of the 1.5-pixel aperture;
- E: the competing 1.5-pixel solution with its own 1.2-h duration;
- F: the timing of E with the 4.2-h duration of B (worst case for timing alone).
Reading per ephemeris, the same rule as before: "excluded" if depth + 3 sigma < 1.34%; "consistent" if
|depth - 1.34%| < 2 sigma and depth > 3 sigma; otherwise "inconclusive". Also listed: the offset from mid-transit of
every epoch within one duration.
Outcome wording fixed now: "holds under every transit-like solution" if A-D all read "excluded"; "depends on the
timing solution" otherwise. E and F are reported whatever they give.

## Check 2. The dip in the TESS-SPOC full-frame light curves (sectors 6, 7, 33)
Script: `scripts/tic147362670_consistency_tess_spoc.py`. Files: the three HLSP light curves listed in the 2 December
first look (read into memory). PDCSAP and SAP flux, QUALITY = 0. Ephemeris A. Per event: mean flux in the core
(|dt| < 0.35 T14) against a straight line fitted to 0.75-3 T14 on both sides; events need 3 core points and 3 baseline
points on each side. Combined depth = mean over events weighted by core points. Noise: robust scatter of the same
combined measurement at 40 shifted phases at least 5 durations from any transit (not the formal error). The QLP light
curves of the same three sectors are measured the same way.
Reading: "seen" if the PDCSAP depth is at least 3 sigma above zero and within 2 sigma (errors in quadrature) of the QLP
depth; "absent" if it is below 2 sigma and more than 3 sigma under the QLP depth; otherwise "inconclusive". These light
curves share their photons with QLP: agreement shows the dip does not depend on QLP's processing, nothing more.

## Check 3. Is the competing 1.5-pixel timing solution carried by one event?
Script: `scripts/tic147362670_consistency_timing_mode.py`. It imports the timing model of
`scripts/tic147362670_timing_refit.py` unchanged and reads the saved photometry of
`results/validation/tic147362670_timing_2026-12-03/photometry/` (no download). For each aperture (1.5, 1.8, 2.2 px):
the best solution from the script's multistart plus starts at the two saved 1.5-pixel modes, (i) with all 16 events,
(ii) without sector 109 epoch 229, (iii) for 1.5 px, leaving out each event in turn.
Reading: the competing solution is "carried by one event" if, without epoch 229, the 1.5-pixel optimum has a duration
above 3 h and a pivot offset within 15 minutes of the 1.8-pixel solution, and no leave-one-out other than epoch 229
(or the partial event -81) changes that. It is a "real alternative" if it stays the optimum without epoch 229 or appears
at 1.8 or 2.2 px. Removing an event is a sensitivity test only: the all-event result stays the primary one.
