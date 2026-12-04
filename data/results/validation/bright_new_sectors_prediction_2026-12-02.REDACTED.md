> REDACTED COPY. The original file also holds the prediction for a second target that has not been released.
> Its identifier, ephemeris, depth and predicted times are replaced by "[withheld]" below; nothing about
> TIC 147362670 is changed. sha256 of the unredacted original:
> withheld; see PROVENANCE.md

# Prediction: TIC 147362670 and a second target [withheld] in TESS sectors not used by the search

Written 2 December 2026, about 12:16 CET, BEFORE any image or light curve of the sectors below was opened. The
sectors were found with tess-point 0.9.5 (`scripts/upcoming_coverage.py`) and a TESScut sector listing (sector names
only, no data). The predicted times below come from the ephemerides and TESS's public orbit table alone.

Both signals come from the bright K/M search (`results/bright_km100`, QLP sectors <= 105), where each passed the
first stress test (SURVIVES, 3500 steps, seed 7) and a first look (`results/bright_km100/vet/`). These sectors played
no part in finding, selecting or vetting them.

## Ephemerides (fixed)

Posterior medians of the prior-constrained fit in each star's stress record (`results/bright_km100/stress/TIC*.json`,
`fit_prior`). Times are BTJD.

| | TIC 147362670 | second target [withheld] |
|---|---|---|
| Period (d) | 9.25306495 +/- 0.00012546 | [withheld] |
| T0 | 2217.876709 +/- 0.005881 | [withheld] |
| Search duration (d), used as the measurement window | 0.13879243 | [withheld] |
| Old sectors (searched) | 6, 7, 33, 87 | [withheld] |
| New sectors (unused) | 109, 110 (TESScut lists both) | [withheld] |
| QLP depth at this ephemeris (first look) | 399 +/- 38 ppm | [withheld] |

## Predicted transits in the new sectors

TIC 147362670 (timing 1-sigma about 42 minutes, 0.21 durations, from the linear propagation of the errors above):
epoch 228 at 4327.5755 (sector 109), 229 at 4336.8286 (109), 230 at 4346.0816 (110), 231 at 4355.3347 (110),
232 at 4364.5878 (110). Some may fall in gaps or lack the out-of-transit data the measurement needs.

Second target: predicted transits [withheld].

## Measurement and rule (the same as for TIC 116156680 on 30 November, `scripts/new_sectors_check.py`)

- Image photometry from TESScut, read into memory only: `newstars.pixels.aperture_depths` (1.8-pixel aperture, sky
  beyond 3.5 pixels, a line plus a step fitted to each transit), window = the search duration above.
- Expected depth: the same measurement in the old sectors at the same ephemeris.
- Noise: sigma = the larger of the formal error and the robust scatter of the same combined measurement at shifted
  times (at least 5 durations from any predicted transit), in the same sectors.
- Readings:
  - **seen**: new depth >= 3 sigma above zero and within 2 sigma of the old depth;
  - **contradicted**: new depth < 2 sigma above zero and more than 3 sigma below the old depth;
  - **inconclusive**: otherwise.
- Expected power, stated in advance: for TIC 147362670 (about 400 ppm, Tmag 9.45, up to 5 transits) the test should
  be able to give "seen" or "contradicted". For the second target ([withheld]) the image noise is likely
  too large: "inconclusive" is the most likely outcome and would say little either way.
- A timing scan or other variants afterwards are exploratory and reported as such.

Script: `scripts/new_sectors_test.py` (a parameterized copy of `scripts/new_sectors_check.py`, same functions and
rule). Outputs: `results/validation/TIC147362670_new_sectors_2026-12-02.json` and the second target's [withheld], with figures.
