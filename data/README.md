# Data guide

All scientific measurements are for TIC 147362670 unless a neighbor or an inherited helper is explicitly named. The full survey is not distributed. Use the root REPRODUCE.md for the safe offline workflow and DATA_LICENSE.txt for data terms.

## archive/

- qlp6.npz, qlp7.npz, qlp33.npz, qlp87.npz: original cached parsed QLP arrays, matched byte for byte to the historical hashes. Load with numpy.load(..., allow_pickle=False). Keys: sector (integer), t (BTJD), f (QLP detrended default-aperture flux), fs/fl (small/large aperture), fraw (pre-spline flux), q (QUALITY bitmask), cad (CADENCENO), x/y (SAP_X/SAP_Y). Flux values retain their input-column convention and are normalized by the preparation code. KSPSAP_FLUX and DET_FLUX are handled by code/src/newstars/lightcurve.py. The original FITS containers are not included.
- spoc6.fits, spoc7.fits, spoc33.fits: original TESS-SPOC light-curve files, with headers and column units intact. HDU 1 supplies TIME, QUALITY, SAP_FLUX and PDCSAP_FLUX. The comparison uses finite QUALITY=0 data, normalized by each sector's median.
- archive_manifest.json: source identifiers, retrieval information and historical matching hashes. The release-wide MANIFEST.sha256 separately authenticates these bytes.

## results/

JSON files are analysis summaries, with keys named for their quantities. Photometric depths labeled ppm are fractional flux multiplied by 1,000,000. Positive depth denotes dimming. Recorded software verdict strings are not official candidate or planet designations. PROVENANCE.md explains withheld probability fields and hash references.

The main retained photometry is validation/tic147362670_timing_2026-12-03/photometry/sector*.csv. Each row gives btjd, exposure_days and sky-subtracted aperture sums flux_r1p5, flux_r1p8 and flux_r2p2 at radii of 1.5, 1.8 and 2.2 TESS pixels. These are unnormalized extracted sums, not the final detrended light curves. Missing or excluded frames are absent, not filled with zero. Calibration and sector-selection details are in extraction.json and the analysis scripts.

The bin-audit run*.csv files are the prepared normalized flux inputs to LEO-Vetter: t in BTJD, f relative flux, e estimated per-point error and sector. The original and corrected mixed inputs are both retained. Their failed/passed outcomes are both reported. The four archived LEO summary plots use the same prepared flux in both overview rows, labeled "Detrended input" and "Same input (repeated)". Raw flux was not supplied for those plots. The labels were corrected for release without altering the saved metrics or decisions.

Timing NPZ files hold posterior/optimization draws for the explicitly described approximate timing model. Parameter names, pivot epoch and transformations are in timing_refit.json and the scripts. Use the supplied routines rather than interpreting columns as independent ephemeris errors. The original cloud physical-transit posterior chains are not present.

Gaia source IDs should be read as strings or exact integers, never float32/float64. The 12 near-transit neighbor epochs are retained in the robustness JSON and plotting NPZ. Full epoch photometry and RVS arrays were not saved. Gaia's underlying time convention is TCB; the approximately 20-second TCB–TDB difference was ignored in those historical tests and remains a stated limitation.

## Time conventions and forecasts

TESS BTJD is BJD_TDB minus 2457000, not UTC. The report's future-transit table explicitly converts to geocentric UTC. It remains provisional because the timing solutions differ and model-boundary behavior limits its uncertainty interpretation. A historical sector-111 prediction mislabeled BJD_TDB clock times as UTC; its adjacent correction is part of the record.

## Archived versus newly generated results

Files below results/ preserve historical numerical results. Release checks are recorded separately at the root in validation_results.json and VALIDATION.md. Generated reproduction outputs go into the user-selected build directory and are not part of this archive.
