# Reproducing TIC 147362670

This version separates distribution integrity, numerical reproduction and scientific validation. Only the first two are checked here. The signal remains unvalidated.

## Supported offline workflow

Use Python 3.13 in a fresh environment. From the release root:

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r code/requirements.txt
python tools/verify_release.py
python tools/reproduce_offline.py --output build/reproduced
```

The output folder must be empty. The runner copies code, results and report sources into that folder. It disables network connections in child processes and disables Astropy IERS downloads. It never writes to the distributed scientific inputs. Logs and validation.json are saved under the output folder. Do not run archived scripts directly against the release's data/results folder: several overwrite their historical output paths.

To include the five LEO-Vetter flux-level cases, install leo-vetter==1.2.0 and lmfit==1.3.4 in the same isolated environment, then use a new output folder:

```sh
python -m pip install leo-vetter==1.2.0 lmfit==1.3.4
python tools/reproduce_offline.py --leo --output build/reproduced-with-leo
```

The heavier pixel-level workflow also uses dependencies in code/requirements-leo.txt and new archive downloads. It is not part of this offline command.

## What the command recomputes

- Numerical tests for exposure integration, timing recovery, bootstrap boundaries, period-epoch covariance and barycentric/UTC conversion. One inherited test requires another target's data and is explicitly skipped.
- Six fixed-ephemeris Gaia comparisons from the 12 archived near-transit epochs, retaining their saved normalization and scaled errors. This is not a full Gaia-data rerun.
- The 22 aperture and leave-one-event-out timing optimizations, compared against the saved numeric results.
- The provisional future-transit table using the saved timing samples, compared numerically with the archived table. The timing ambiguity and scheduling limits remain.
- TESS-SPOC SAP and PDCSAP depths and shifted-time controls for sectors 6, 7 and 33, plus QLP measured the same way, from the included original inputs.
- Three real periodograms and the uniform-photometry secondary scan, including the complete plotted arrays. The 400 saved scrambled results are counted again but not regenerated.
- The three report figures. Image rendering can vary with platform/font versions; underlying numerical arrays are compared separately.
- With --leo, all five published flux-level cases from the stored prepared input curves. Core metrics and the pass/fail flags are checked. Nonlinear fit details can differ across platforms.

VALIDATION.md gives the actual release checks and their outcome. A passing run establishes agreement with the saved computation, not that the scientific model or source assignment is correct.

## Inputs, provenance and limits

| Material | Included | Reproduction limit |
|---|---|---|
| QLP sectors 6, 7, 33, 87 | Four original cached NPZ arrays, exact historical hashes | Parsed arrays, not the original QLP FITS containers |
| TESS-SPOC sectors 6, 7, 33 | Three FITS files, exact historical hashes | Same photons as QLP, not an independent observation |
| TESScut six-sector photometry | All three aperture series and prepared input curves | Full image cutouts are not included; fresh extraction needs MAST |
| Sector-110 bin audit | 214 local image frames and input/output curves | Only the interval needed for that audit |
| Gaia | Catalog query results, summaries, 12 near-transit neighbor epochs | Full 150-epoch neighbor photometry and 58-epoch RVS series were never saved |
| Original four-sector fit | Three seed summaries, priors, code fingerprint | Original cloud chains and exact cloud environment unavailable |
| Exploratory six-sector timing fit | Photometry, chains, bootstrap draws, fit summaries | Main fit chains are archived, not resampled by the default command |
| Scrambled controls | All 400 saved primary/secondary outcomes | No new 400-realization run in release validation |
| Wider survey | Aggregate counts and this target's entry | Other stars and full survey are outside the release |

Original observations came from MAST/TESS and ESA/Gaia. Archive URIs, product versions, hashes and the fresh QLP field comparisons are in [data/archive/archive_manifest.json](data/archive/archive_manifest.json). ANALYSIS_MAP.md connects the report to scripts and result files. PROVENANCE.md describes public-copy edits, withheld fields and historical hash limits.

## Software and full reruns

code/requirements.txt pins the main packages used for this release. It is not a complete transitive dependency lock. The historical LEO environment listing is retained in data/results/validation/scratch_provenance_2026-12-02/. The original cloud environment is unknown. The search package fingerprint is a882f422e29c, matching the saved fit records.

Archived scripts expect a project layout with scripts/, src/, results/ and reports/tic147362670/ under one root. The offline runner builds that layout safely. For a network rerun, use a separate working copy in the same layout. MAST, IRSA and catalog queries use public services. Gaia DR4 retrieval uses the script's documented ESA login convention; no account details are distributed. Several Gaia scripts also refer to the author's earlier target and need adaptation to run only this one. Do not infer that every archived script is a self-contained one-command workflow.

The first recovery script was edited after its original run, and its original bytes were not retained. The uniform photometry supports reconstruction of the displayed recovery plot, but the full original image-based recovery measurement is not claimed as freshly reproduced. Likewise, a new full Gaia retrieval is required before claiming that all Gaia constraints have been independently reproduced.

## Rebuild the PDF

With Chrome or Chromium available:

```sh
python code/scripts/tic147362670_report_pdf.py build/pdf --report-dir report
```

The renderer writes report/report.html and the versioned PDF. Use --chrome /path/to/chrome or CHROME_BIN if autodetection fails. It expects four pages. Inspect all four rendered pages after changing text or figures. Rebuilding changes the manifest: do it in a copy, not the immutable published distribution.
