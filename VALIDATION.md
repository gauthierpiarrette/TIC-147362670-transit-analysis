# Release validation

TIC 147362670, version 1.0, prepared 4 December 2026. **This is numerical and release validation, not confirmation of a planet.**

The supported offline workflow completed in an isolated copy with network connections disabled. Original result files were not overwritten. Detailed values are in validation_results.json.

| Check | Outcome |
|---|---|
| QLP input recovery | Four parsed-array files match the historical SHA-256 values exactly; all 15 retained fields per sector also match fresh MAST v01 downloads on 4 December 2026 |
| TESS-SPOC input recovery | Three original FITS files match the historical SHA-256 values exactly |
| Numerical tests | 8 passed, 1 explicitly skipped because it requires the earlier target's excluded data |
| Gaia saved-subset comparison | All 476 numerical/boolean values compared matched; this covers 12 archived epochs only |
| Timing-mode sensitivity | 458 numerical/boolean values matched across the aperture and leave-one-event-out fits |
| Future-transit table | 172 numerical/boolean values matched; windows remain provisional |
| TESS-SPOC PDCSAP | 440.599 ± 56.504 ppm reproduced |
| TESS-SPOC SAP | 442.788 ± 70.042 ppm reproduced |
| QLP at the same sectors/method | 415.581 ± 59.127 ppm reproduced |
| Real periodograms and secondary scan | All 1,429,296 saved plotted array values matched within numerical tolerance |
| LEO-Vetter, all five flux-level cases | Published MES, CHI, event counts and decision flags reproduced, including the failed mixed-input case |
| Archived LEO plots | Four plots relabeled; saved core metrics and every available decision flag rechecked during regeneration |
| Saved control counts | Recounted all 400 outcomes, including the event-rule dependence; controls were not regenerated |
| Public PDF | Four pages rendered and visually inspected for clipping, legibility, pagination and caption placement |
| Pre-deposit report revision | Periodogram peak regions recounted from saved arrays; injection-calibration limits and reuse of Gaia epochs made explicit; nine other recovery outcomes recounted from local results; alternative UTC timing recomputed |
| Distribution | Final manifest verifies every distributed file; Python and JSON files parse; archive extracted for verification |

Ordinary saved numerical values use relative tolerance 2e-6 and absolute tolerance 1e-7. The periodogram arrays use relative tolerance 2e-5 and absolute tolerance 1e-5. LEO's core nonlinear-fit metrics use relative tolerance 2e-4; all individual available test flags and aggregate flags must agree exactly. Actual core metric differences were much smaller than the allowed tolerance.

Environment: Python 3.13.14, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, Matplotlib 3.11.2, pandas 3.1.1, batman 2.5.3, emcee 3.1.6, pytest 9.2.0 and LEO-Vetter 1.2.0. LEO was installed separately for this check, with lmfit 1.3.4, asteval 1.0.8, dill 0.4.0 and brokenaxes 0.6.2 (for the summary plots). This validates the current packaged workflow, not the exact unrecorded original cloud environment.

Not rerun for this release: the complete survey, the 400 scrambled searches, the full original image extraction, original cloud posterior sampling, pixel-level injection calibration, or complete Gaia epoch/RVS analyses. Full Gaia epoch data and original cloud chains are not included. Saved summary values for those parts were checked against the report, not independently remeasured from the complete observations.

The 4 December report revision changes interpretation, captions and documentation, not the underlying saved scientific results or search code. The aggregate outcomes of the nine other recovery tests are documented in data/survey_context.json; their individual target records are not included. validation_results.json distinguishes the revised PDF hash from the earlier polish checkpoint.

The public report explicitly retains the source-assignment ambiguity, competing timing solution, failed/corrected input history and conditional control statistics. Reproducing those results does not remove these limitations or establish discovery priority, official candidate status or planetary nature.
