# TIC 147362670: audit of the initial mixed-data LEO failure

3 December 2026. Local, post hoc diagnostic audit.

The two anomalous bins have a concrete image-quality and input-binning explanation.
They should not be interpreted as two missing predicted transits or as an unexplained
failure of the 9.25-day signal. This audit does not establish that the signal is a planet.

## What was checked

- Downloaded fresh SPOC TESScut 15-by-15 cutouts for sectors 109 and 110 and retained
  their metadata, source hashes and a compact image excerpt around the anomaly.
- Reproduced the saved sequential-cadence inputs and the saved time-cadence inputs for
  both sectors to absolute tolerance 1e-10. No scientific preparation code was changed.
- Confirmed that the archived B2 run deletes exactly two rows from B and changes no
  remaining rows. Their normalized fluxes are 0.801209 and 0.667136, about 4.3 days from
  the nearest predicted transit. A ten-MAD screen of all sectors in the archived A, B,
  B2 and C inputs finds only these two outliers in B.
- Inspected the original images. At BTJD 4360.272411 and 4360.274726, the target image
  shifts roughly two pixels relative to the fixed aperture. The third exposure at
  4360.277041 is also distorted. The 1.8-pixel aperture records 42%, 33% and 67% of its
  normal flux. Enlarging the aperture to 5 pixels recovers roughly 91-94% in all three.
  This supports a displacement/smearing explanation for the enormous aperture losses.
- All three anomalous exposures have QUALITY=0. Nearby frames have flags 32 or 40.
  MAST defines 32 as reaction-wheel desaturation and 8 as Earth Point, but their proximity
  does not establish the specific cause of this excursion. Two expected 200-second
  exposures immediately before the anomaly are absent from this downloaded cutout,
  rather than present as two flagged rows.

## Binning and rerun

The original input script assigns `np.arange(n)` **after** quality filtering. Missing
frames therefore compress the cadence sequence. Its nominal 10-minute bins mix the
three anomalous exposures with ordinary exposures, leaving two adjacent deep bins.
The existing isolated-dip clip does not remove a pair of adjacent low bins.

Numbering cadences from actual times groups the three exposures in one bin, which the
existing `prepare()` clipping removes. The corrected input retains the original
aperture, sky estimate, transit mask, detrending, clipping thresholds and LEO defaults.
No additional `glitch_rule()` or manually selected time exclusion is applied.
Time-based grouping changes bin membership throughout the two new sectors, not only
at the anomaly.

| Mixed QLP + TESScut run | Predicted events represented | MES | CHI | Flux-level result |
|---|---:|---:|---:|---|
| Original input, independently reproduced | 14 | 1.637561 | 4.397027 | Fail |
| Cadence numbering corrected in both new sectors | 14 | 11.640608 | 12.519342 | Pass |

Both runs use LEO-Vetter 1.2.0 and unchanged thresholds, including MES >= 6.2 and
CHI >= 7.8. The original run's metrics reproduce the archived result. Full metrics,
software fingerprints and the actual event lists are in `leo_recheck.json`.

## Interpretation and limits

This gives a defensible reason for handling the anomalous exposures that does not
depend on wanting the candidate to pass: their images move relative to the aperture,
and the original cadence indexing was incorrect. The earlier conclusion that the
failure was merely unexplained processing sensitivity was incomplete.

The audit was conducted after the failure was known. It does not turn the subsequent
analyses into blind tests. The approximate image-registration fits have no calibrated
astrometric uncertainties. The two deepest frames' off-target-only fits hit their
amplitude bound and are not used to quantify a field-wide shift. These are quality
diagnostics of an out-of-transit anomaly, not source localization of the candidate.
The host assignment, unresolved-companion alternatives and weak secondary feature
remain open. No new planet probability or comparison with another candidate follows.

The original report, analysis scripts and archived results remain unchanged.
In a revised report, the processing note can explain this cause and add
the corrected mixed-data result while retaining the original failure and B2 history.

## Files and verification

- `audit.json`: exposure/bin tracing, image diagnostics, input and protected-file hashes.
- `leo_recheck.json`: independently reproduced original run and corrected-input rerun.
- `sector110_frame_audit.png`: six original calibrated images with the fixed aperture.
- `sector110_local_images.npz`: local calibrated frames, quality flags and reference image.
- CSV files: original archived inputs plus the two mixed inputs actually audited.
- Script: `scripts/tic147362670_bin_audit.py`, with `prepare` and `leo` stages.
- Original input preparation, all-sector outlier checks, unchanged-file hashes and
  Python syntax checked. The existing synthetic suite passed (10 tests).
- LEO emitted empty-window division warnings in both runs. All final metrics were finite.
- No fresh periodogram, scramble experiment, Gaia analysis or full planet validation run.

Public source: [MAST TESScut](https://mast.stsci.edu/tesscut/), RA 104.687114813472,
Dec -15.9885627762437, sectors 109 and 110, 15 pixels on each side.
Flag definitions: [MAST TESS data-product documentation](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview).
