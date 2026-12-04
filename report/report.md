# TIC 147362670: a 9.25-day transit-like signal and vetting summary

Gauthier Piarrette | gauthier.piarrette@colorado.edu | Version 1.0, prepared 4 December 2026

Preliminary report. Not peer reviewed. Supporting data, code and validation notes accompany this version.

## Summary

TIC 147362670 is a bright K dwarf with a transit-like signal recovered in two sectors unused by the search. If hosted by the target under the adopted stellar and transit-model assumptions, the companion is about 2 Earth radii. The source remains unresolved. The nearby star's own QLP aperture shows the same-period dip, Gaia constraints depend on timing and eclipse assumptions, and the target has an astrometric acceleration solution. The signal remains unvalidated.

| Property | Adopted value |
|---|---|
| TIC / Gaia DR3 | 147362670 / 2947768344538038912 |
| Position (DR3, epoch 2016.0) | ICRS: RA 104.6873°, Dec -15.9890° |
| Tmag / G / distance | 9.45 / 9.98 / about 84 pc |
| TIC stellar parameters | Teff 5219 K, radius 0.93 ± 0.06 Rsun, mass 0.89 ± 0.12 Msun |
| Period | 9.25307 (+0.00012 / -0.00007) days |
| Reference mid-transit | 2217.8771 (+0.0060 / -0.0058) BTJD (BJD_TDB - 2457000) |
| Duration T14 | 3.62 (+0.22 / -0.21) hours |
| QLP fit | (Rp/Rstar)² = 384 (+37 / -36) ppm, Rp about 2.0 Earth radii, b about 0.3 |

These are the original four-sector QLP values with a stellar-density prior. The squared radius ratio is not the deepest model flux loss. Data span December 2018 to November 2026, with exposures of 30 minutes in sectors 6 and 7, 10 minutes in 33, and 200 seconds in 87, 109 and 110. LEO's uniform input has 15 events. The timing fit retains 16, including one partial event.

## Photometric checks

- **Recovery in unused data.** Five predicted events in sectors 109-110 give 529 ± 92 ppm in TESScut photometry (Figure 1). The uncertainty is the robust scatter of 57 shifted-time controls, none as deep (formal error 60 ppm). The prediction was recorded about one minute before the run by local file times. The exact script version that ran was not retained, and this sequence has no external timestamp.
- **Combined search.** Over 0.5-30 days, 9.25 days is the strongest BLS peak in QLP plus TESScut 109-110, S/N 13.7 versus 8.8 for the next unrelated peak. Uniform six-sector TESScut gives S/N 14.9, the strongest qualifying peak. A stronger raw peak fails the event rules.
- **Scrambled controls.** None of 400 curves has a qualifying peak as strong. The rules require at least three events and largest single-event S/N no more than 0.8 times combined S/N. The analysis notes describe them as fixed before the run, after earlier inspection. This ordering is self-recorded. Without the single-event cut, 189 multi-event scrambled top peaks are stronger. This is a conditional test, not a blind or survey-wide false-alarm calibration.
- **SPOC comparison.** Sectors 6, 7 and 33 give 441 ± 57 ppm in TESS-SPOC PDCSAP (seven qualifying events) and 416 ± 59 ppm in QLP (six). Errors use 40 shifted-time controls, none as deep. These reductions share the same observations.
- **Shape and secondary search.** Original QLP and uniform TESScut pass LEO-Vetter's flux-level tests. Odd/even differences span 0.3-2.2σ. The strongest qualifying secondary in a six-duration scan, 1.8-10.9 hours, is 123 ± 26 ppm at phase 0.38. Sixteen of 400 controls reach it (4%), so it does not meet the pre-set 1% criterion. Other reduction-dependent features remain open (page 4).

## Source checks and remaining uncertainty

**TESS images.** Difference-image fits prefer the target and LEO-Vetter's offset criterion passes, but calibrated injections do not exclude the G = 13.8 star 27.8 arcsec west (Gaia DR3 2947768237159283072, separation at epoch 2016.0). Of 42 neighbors bright enough in principle, nine were checked with Gaia epoch photometry. The other 33 were set aside using an uncalibrated position region and are not securely excluded.

**The neighbor's own light curve.** The saved search record gives a 12,648 ppm dip at the same ephemeris in the QLP aperture for TIC 147362669, about 27 arcsec away, with a pipeline depth/error statistic of 8.6. A dip in that aperture can arise from an eclipse of the neighbor or contamination by the target. It does not identify the source. Its depth is close to the brightness-only eclipse estimate for the neighbor. Resolved measurements through a transit are needed.

**Gaia photometry.** Gaia flags the neighbor as variable without a classification in the saved check. The original analysis used 150 epochs. Three lie in the central 70% of the transit under the original ephemeris. Their weighted dimming is 0.07 ± 0.11%, against an assumed 1.34% G-band eclipse. Errors were scaled by about two to the out-of-transit scatter. The brightness-only estimates, about 1.3% in G or 1.6% in estimated TESS magnitudes, assume full aperture throughput and omit the actual extraction response. They are model-dependent minimum depths.

Exploratory timing draws used five assumed period-epoch correlations from -0.95 to +0.95, with 20,000 draws each. The two precise Gaia epochs fall within T14 in 93-99.8% of draws. Later quality selections retain 129 or 124 epochs and both precise points. The stricter selection drops the weak point because one CCD reading was flagged as an outlier. The original pre-set flag selection retained 17 epochs and none of these points, so it was inconclusive.

**Timing dependence.** A comparison using 12 saved near-transit Gaia epochs places the same three points in the core for the original, main six-sector, 2.2-pixel and longer-duration 1.5-pixel solutions. They disfavor the assumed recurring neighbor eclipse under the tested Gaussian-error models. The competing 1.2-hour solution has no saved core measurement and is inconclusive (Figure 3). The comparisons use point ephemerides and the original normalization/error scale. They do not propagate timing uncertainty or repeat the complete 150-epoch analysis.

**Unexplained measurements.** An archived all-epoch plot shows low neighbor points outside the tested windows, including one about six hours before a predicted center and below the assumed eclipse level. Those plotted values cannot be remeasured from the package because the full epoch data were not saved. ZTF has only two in-window points and is inconclusive. Another selected neighbor, G = 16.3, has one Gaia point 6.4 ± 3.2% low, versus an estimated 13% eclipse. Its three-point mean is consistent with no eclipse. These observations prevent a model-independent exclusion of neighboring sources.

**Target astrometry.** Gaia DR4 lists the target as non-single with an astrometric acceleration solution (significance 7.97). The nature, mass, period and dilution of a possible companion are unknown. No validation probability is claimed. High-resolution imaging would constrain unresolved sources.

## Processing notes

**Selection and extraction.** This signal was selected for detailed study from six stress-test survivors in a search of 16,557 bright K and M dwarfs. The selection and several tests followed inspection. Uniform photometry uses a 1.8-pixel aperture, median sky beyond 3.5 pixels and quality-zero frames. Processing includes 10-minute bins, a one-day running-median detrend, edge trimming and clipping. BLS uses 30-minute bins without transit masking during detrending. LEO's uniform input masks transits. Gaia times use TCB, about 20 seconds from TDB here. That difference was ignored in the saved comparisons.

**Controls and other features.** Scrambling reorders orbits and sectors, adapted from Kunimoto et al. (2025). The 30 strongest distinct peaks are checked for qualifying events. Only 42 of 400 curves have a qualifying primary peak. Without either event requirement, 271 raw top peaks exceed the signal. A deep feature just after a gap in sector 87 of the image extraction, absent from QLP, is a possible contributor, but that link was not tested by rerunning the search without it. The uniform secondary scan also has a phase-0.5 brightening of 72 ± 25 ppm. LEO's QLP secondary statistic peaks at phase 0.954, 126 ± 36 ppm, and has not been investigated further. Passing the vetter does not exclude binaries.

**LEO-Vetter 1.2.0.** Defaults include MES ≥ 6.2 and CHI ≥ 7.8. The initial mixed input failed with two extreme sector-110 bins far from transit. Three displaced/smeared QUALITY=0 exposures crossed a bin boundary because consecutive numbering compressed gaps. Correct time-based cadence numbering puts them in one bin removed by the existing isolated-dip clip. The corrected input passes with the same 14 transit epochs and thresholds. Bin membership changes throughout the new sectors. This diagnosis, manual removal and uniform extraction followed inspection.

| Dataset | Events | MES | CHI | Flux-level result |
|---|---|---|---|---|
| Original QLP, four sectors | 9 | 12.06 | 15.94 | Pass |
| Initial QLP + TESScut 109-110 | 14 | 1.64 | 4.40 | Fail |
| Same mixture, two bins removed (exploratory) | 14 | 11.28 | 12.24 | Pass |
| QLP + TESScut 109-110, cadence numbering corrected | 14 | 11.64 | 12.52 | Pass |
| Uniform TESScut, six sectors | 15 | 9.82 | 10.06 | Pass |

Odd/even differences are 0.3σ in earlier image photometry and 0.5σ in QLP template fits. LEO's box/trapezoid estimates are 1.9/2.2σ in QLP and 1.5/2.0σ in uniform TESScut. Their sign differs between reductions. The SPOC comparison uses local linear baselines and requires at least three core points and three baseline points on each side. SAP gives 443 ± 70 ppm over the same seven SPOC events. All seven have positive measured depths, without implying significant individual detections.

**Gaia velocities.** A circular, transit-phase-fixed fit to 58 usable RVS epochs gives K = -0.017 ± 0.089 km/s. The formal bound |K| + 3σ is 0.283 km/s, about 2.7 Jupiter masses for Mstar = 0.89 Msun and sin i = 1. The largest bound on the tested discrete eccentricity grid through e = 0.6 is 3.5 Jupiter masses. These conditional results disfavor a stellar companion on the adopted orbit. They do not measure a companion mass or cover all orbital models.

## Timing and next observations

An exploratory six-sector fit retains 16 events, including a one-sided partial event in sector 6 that is not a secure individual detection. Its main solution is P = 9.2530258 (+0.0000234 / -0.0000262) days and T0 = 2217.86868 (+0.00411 / -0.00387) BTJD. The 1.8- and 2.2-pixel fits give durations of 4.18 and 4.22 hours. The 1.5-pixel optimum is earlier and 1.20 hours long. Omitting sector 109 epoch 229 as a sensitivity check changes it to 4.51 hours and brings the pivot timing within 1.1 minutes of the all-event 1.8-pixel fit. None of the other 15 single omissions does this. The event remains in the main analysis. Its sensitivity does not prove a glitch or invalidate the competing solution.

The main solution predicts 27 December 2026 at 01:52 UTC geocentric, about 29 minutes earlier than the original estimate. Bootstrap durations reach the imposed seven-hour bound, so formal timing errors are inadequate scheduling margins. Provisional windows in the supplement require discussion with an observer. Resolved transit photometry, covering both timing solutions and the approximately 28-arcsec neighbor, would address the source. High-resolution imaging would constrain close companions.

## Availability, credits and status

The accompanying version 1.0 supplement contains code, saved photometry, results and reproduction instructions. Full Gaia epoch data, the original posterior chains and the entire survey are unavailable in this record. The saved 2 December archive check found no TOI or CTOI entry or follow-up imaging on ExoFOP. Missing SPOC validation products do not establish which searches examined this signal.

Sources include TESS/MAST QLP and TESS-SPOC light curves, calibrated TESScut images, ESA/Gaia/DPAC DR3 and DR4, and LEO-Vetter, Kunimoto et al. (2025), AJ, 170, 280. Full references and data credits are in REFERENCES.md and README.md. Claude (Anthropic) assisted with coding and analysis. Codex (OpenAI) assisted with review, timing analysis, figures and release preparation. Gauthier Piarrette is responsible for the content. Original report and figures: CC BY 4.0. Third-party data retain their terms. This report has not been peer reviewed.
