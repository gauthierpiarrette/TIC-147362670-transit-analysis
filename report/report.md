# A 9.25-day transit-like signal in TESS photometry of TIC 147362670: vetting summary, data and code

Gauthier Piarrette | gauthier.piarrette@colorado.edu | Version 1.0, prepared 4 December 2026

Preliminary report, not peer reviewed. [Code, data and version history](https://github.com/gauthierpiarrette/TIC-147362670-transit-analysis).

## Summary

The author's TESS image photometry recovers this bright K dwarf's transit-like dip in two sectors unused by the search. The target was selected for this report after that recovery. Its source remains unresolved: a nearby star shows the same-period QLP dip, the Gaia constraints depend on timing, and the target has an acceleration solution. The signal is unvalidated; the approximately 2-Earth-radius estimate assumes an undiluted transit on the target.

| Property | Original four-sector fit / catalog value |
|---|---|
| TIC / Gaia DR3 | 147362670 / 2947768344538038912 |
| Position (DR3, epoch 2016.0) | ICRS: RA 104.6873°, Dec -15.9890° |
| Tmag / G / distance | 9.45 / 9.98 / about 84 pc |
| TIC stellar parameters | Teff 5219 K, radius 0.93 ± 0.06 Rsun, mass 0.89 ± 0.12 Msun |
| Period | 9.25307 (+0.00012 / -0.00007) days |
| Reference mid-transit | 2217.8771 (+0.0060 / -0.0058) BTJD (BJD_TDB - 2457000) |
| Duration T14 | 3.62 (+0.22 / -0.21) hours |
| QLP fit | (Rp/Rstar)² = 384 (+37 / -36) ppm, Rp about 2.0 Earth radii, b about 0.3 |

The fit uses the target's density prior (see page 4); (Rp/Rstar)² differs from the deepest flux loss. Data span 2018-2026: 30-minute exposures in sectors 6-7, 10 minutes in 33, 200 seconds in 87 and 109-110. LEO-Vetter uses 15 events; the timing fit includes one additional partial event.

## Photometric checks

- **Recovery.** Five predicted events in sectors 109-110 give 529 ± 92 ppm in the author's extraction (Figure 1), passing the recorded rule at 5.8σ (page 4). The error uses 57 overlapping shifted-time controls, none as deep, rather than the formal 60 ppm. Local times place the prediction about one minute before the run; the original script version and external timestamp are unavailable.
- **Combined search.** Across 0.5-30 days, 9.25 days is strongest in QLP plus TESScut 109-110 (S/N 13.7). Outside the code's 2.5% period-ratio grouping, the next peak is 8.8. The uniform extraction gives 14.9, strongest among peaks passing the event rules after grouping. Figure 2a-c identifies untested grouped peaks.
- **Scrambled controls.** None of 400 curves has a qualifying peak as strong (Figure 2d): at least three events, largest single-event S/N ≤0.8 times combined S/N. The rules were reportedly recorded before the run, after earlier inspection, without independent timestamps. Omitting the single-event cut lets 189 multi-event control peaks exceed the signal. This conditional test does not calibrate survey-wide false alarms.
- **SPOC comparison.** Sectors 6, 7 and 33 give 441 ± 57 ppm in TESS-SPOC PDCSAP (seven qualifying events) and 416 ± 59 ppm in QLP (six). Errors use 40 shifted-time controls, none as deep. These reductions share the same observations.
- **Shape and secondary search.** QLP and uniform TESScut pass LEO-Vetter's flux tests; odd/even differences span 0.3-2.2σ. Scanning 1.8-10.9-hour durations finds 123 ± 26 ppm at phase 0.38 (Figure 2e-f). Sixteen of 400 controls reach it (4%), missing the pre-set 1% criterion. Reduction-dependent features remain open (page 4).

## Source checks and remaining uncertainty

**TESS images.** Source assignment is inconclusive. The difference-image fit nominally favors the target over the G = 13.8 star 27.8 arcsec west (Gaia DR3 2947768237159283072, epoch 2016.0), but recovers the target in only 5-39% of target-injection trials across three image models. Neighbor injections reproduce the observed preference in up to 15/100 trials, and 4/100 null trials reach the target's fit statistic. LEO-Vetter's best-sector offset passes its 15-arcsec rule; this does not exclude the neighbor. Nine of 42 sufficiently bright neighbors were checked with Gaia; 33 were set aside using an uncalibrated position region and remain unexcluded.

**The neighbor's own light curve.** The saved search record gives a 12,648 ppm dip at the same ephemeris in the QLP aperture for TIC 147362669, associated with the neighbor by position and brightness, with a pipeline depth/error statistic of 8.6. A dip in that aperture can arise from an eclipse of the neighbor or contamination by the target. It does not identify the source. Its depth is close to the brightness-only eclipse estimate. Gaia DR3 parallax 0.48 mas and BP-RP 0.64 suggest a luminous background star, subject to extinction and catalog assumptions. Transit shape alone does not distinguish it from the target.

**Gaia photometry.** Gaia flags the neighbor as variable without a classification in the saved check. The original analysis used 150 epochs. Three lie in the central 70% of the transit under the original ephemeris. Their weighted dimming is 0.07 ± 0.11%, against an assumed 1.34% G-band eclipse. Errors were scaled by about two to the out-of-transit scatter. The brightness-only estimates, about 1.3% in G or 1.6% in estimated TESS magnitudes, assume full aperture throughput and omit the actual extraction response. They are model-dependent minimum depths.

For the original ephemeris, exploratory Gaussian timing draws used five assumed period-epoch correlations from -0.95 to +0.95, with 20,000 draws each. The two precise Gaia epochs fall within T14 in 93-99.8% of draws. Later quality selections retain 129 or 124 epochs and both precise points. The stricter selection drops the weak point because one CCD reading was flagged as an outlier. The original pre-set flag selection retained 17 epochs and none of these points, so it was inconclusive.

**Timing dependence.** A comparison using 12 saved near-transit Gaia epochs places the same three points in the core for the original, main six-sector, 2.2-pixel and longer-duration 1.5-pixel solutions. These are the same three measurements reused across four nearly identical ephemerides, not four independent checks. They disfavor the assumed recurring eclipse under the tested Gaussian-error models. The competing 1.2-hour solution has no saved core measurement and is inconclusive (Figure 3). The comparisons use point ephemerides and the original normalization/error scale. They do not propagate timing uncertainty or repeat the complete 150-epoch analysis.

**Unexplained measurements.** An archived all-epoch plot shows low neighbor points outside the tested windows, including one about six hours before a predicted center and below the assumed eclipse level. Those plotted values cannot be remeasured from the package because the full epoch data were not saved. ZTF has only two in-window points and is inconclusive. Another selected neighbor, G = 16.3, has one Gaia point 6.4 ± 3.2% low, versus an estimated 13% eclipse. Its three-point mean is consistent with no eclipse. These observations prevent a model-independent exclusion of neighboring sources.

**Target astrometry.** Gaia DR4 lists the target as non-single with an astrometric acceleration solution (significance 7.97). The nature, mass, period and dilution of a possible companion are unknown. No validation probability is claimed. High-resolution imaging would constrain unresolved sources.

## Processing notes

**Selection and recovery rule.** Six signals passed the project's fitting checks in a search of 16,557 bright K and M dwarfs. This target was selected for detailed reporting after it passed the unused-sector test. The recorded rule required a depth ≥3σ above zero and within 2σ of the old-sector depth; the result is 5.8σ and differs by 0.2σ. On 2-3 December the same rule was applied to nine other signals: three were labeled seen (one a known detection used as a control), two contradicted and four inconclusive. These aggregate counts are saved in data/survey_context.json. They do not calibrate the survey false-alarm rate.

**Extraction.** Uniform photometry uses a 1.8-pixel aperture, median sky beyond 3.5 pixels and quality-zero frames. Processing includes 10-minute bins, a one-day running-median detrend, edge trimming and clipping. BLS uses 30-minute bins without transit masking during detrending. LEO's uniform input masks transits. Gaia times use TCB, about 20 seconds from TDB here. That difference was ignored in the saved comparisons.

**Controls and other features.** Orbit/sector reordering follows an adaptation of Kunimoto et al. (2025); up to 30 peak representatives are event-checked after period-ratio grouping. Only 42/400 controls have a qualifying primary; 271 raw top peaks exceed the signal. A post-gap sector-87 dip in the image extraction, absent from QLP, may contribute, but the search was not rerun with that feature removed. The uniform scan shows a phase-0.5 brightening of 72 ± 25 ppm; LEO's QLP secondary peaks at phase 0.954, 126 ± 36 ppm, and remains uninvestigated. Passing the vetter does not exclude binaries.

**LEO-Vetter 1.2.0.** Default thresholds are MES (multiple-event statistic) ≥6.2 and CHI (event-consistency statistic) ≥7.8. The initial mixture failed because three displaced sector-110 exposures far from transit entered two extreme bins. Correcting cadence numbering puts them in one bin removed by the existing clip; all 14 transit epochs remain. This diagnosis, manual-removal check and uniform extraction followed inspection. Full bin-level details accompany the report.

| Dataset | Events | MES | CHI | Flux-level result |
|---|---|---|---|---|
| Original QLP, four sectors | 9 | 12.06 | 15.94 | Pass |
| Initial QLP + TESScut 109-110 | 14 | 1.64 | 4.40 | Fail |
| Same mixture, two bins removed (exploratory) | 14 | 11.28 | 12.24 | Pass |
| QLP + TESScut 109-110, cadence numbering corrected | 14 | 11.64 | 12.52 | Pass |
| Uniform TESScut, six sectors | 15 | 9.82 | 10.06 | Pass |

Odd/even estimates are 0.3σ in earlier image photometry, 0.5σ in QLP template fits and 1.9/2.2σ in LEO's QLP box/trapezoid fits (1.5/2.0σ in uniform TESScut); their sign changes between reductions. SPOC uses local linear baselines and three points in the core and on each baseline side. SAP gives 443 ± 70 ppm across the same seven events.

**Gaia velocities.** A circular, transit-phase-fixed fit to 58 usable RVS epochs gives K = -0.017 ± 0.089 km/s. The formal bound |K| + 3σ is 0.283 km/s, about 2.7 Jupiter masses for Mstar = 0.89 Msun and sin i = 1. The largest bound on the tested discrete eccentricity grid through e = 0.6 is 3.5 Jupiter masses. These formal bounds concern a companion on the adopted orbit of the star dominating Gaia's spectrum; they do not constrain an eclipsing neighbor, a blended pair or the source of the acceleration.

**Fit assumptions.** The page-1 radius and impact parameter assume the target host through a density prior. Removing that prior gives (Rp/Rstar)² = 409 (+102 / -51) ppm, b = 0.54 (+0.34 / -0.36) and density 0.68 (+0.48 / -0.54) solar, leaving geometry and host density weakly constrained.

## Timing and next observations

The exploratory six-sector fit retains 16 events, one a one-sided sector-6 partial event without a secure dip. It gives P = 9.2530258 (+0.0000234 / -0.0000262) days and T0 = 2217.86868 (+0.00411 / -0.00387) BTJD. The 1.5-pixel optimum is earlier in late 2026 and 1.20 hours long. Omitting sector-109 epoch 229 changes it to 4.51 hours, within 1.1 minutes of the 1.8-pixel pivot timing; no other single omission does this. The event stays in the main analysis, and its influence does not establish a glitch.

For provisional planning, use the six-sector timing comparison rather than the discovery-fit table: the main solution predicts 27 December 2026 at 01:52 UTC geocentric (BJD_TDB 2461401.5828), and the short-duration alternative predicts 00:53 UTC, 59 minutes earlier. The main duration is 4.21 (+0.30 / -0.32) hours. A central circular transit using the target's catalog parameters is about 3.8 hours (catalog-error range 3.5-4.1), so the mild duration tension is not decisive. Bootstrap durations reach the imposed seven-hour bound, making formal errors inadequate scheduling margins. The supplement's exploratory midpoint envelope extends 91 minutes early to 70 minutes late for 27 December; it is not the full observing window and needs an observer's assessment. Resolved transit photometry, covering both timing solutions and the approximately 28-arcsec neighbor, would address the source. High-resolution imaging would constrain close companions. The saved sector-111 test predates access to those data and uses the original ephemeris; a short, early event could fall outside its fixed window.

## Availability, credits and status

The accompanying version 1.0 supplement contains code, saved photometry, results and reproduction instructions. Full Gaia epoch data, the original posterior chains and the entire survey are unavailable in this record. The saved 2 December archive check found no TOI or CTOI entry or follow-up imaging on ExoFOP. The saved MAST lookup found no 2-minute observations or validation products. Whether QLP searched or rejected this signal is unknown. Sectors 109-110 are supported here only by the author's image extraction.

Cite as Piarrette, G. (2026), A 9.25-day transit-like signal in TESS photometry of TIC 147362670: vetting summary, data and code, version 1.0. [Repository and accompanying material](https://github.com/gauthierpiarrette/TIC-147362670-transit-analysis). Sources include TESS/MAST, QLP, TESS-SPOC, the TESS Input Catalog, ESA/Gaia/DPAC, ZTF/IRSA, ExoFOP and LEO-Vetter (Kunimoto et al. 2025, AJ, 170, 280). Full references and provider acknowledgments are in REFERENCES.md.

Claude (Anthropic) and Codex (OpenAI) were used to write and revise analysis code and report text, and to assist with analysis and review. Gauthier Piarrette is responsible for the content. Original report and figures: CC BY 4.0. Third-party data retain their terms.
