# A 9.25-day transit-like signal in TESS photometry of TIC 147362670

Gauthier Piarrette

Version 1.0, prepared 4 December 2026

Preliminary report and supporting material. Version 1.0 is prepared for public deposit.

## What this record is

This record documents a periodic transit-like signal in archival TESS photometry of the K dwarf TIC 147362670. It holds a four-page vetting summary, the result files behind the numbers in that summary, the analysis code, and a statement of the questions that remain open. Its purpose is to let others check the evidence, cite it, and judge whether follow-up observations are worthwhile.

The signal is an unvalidated candidate. The work has not been peer reviewed or independently validated by an astronomy expert, and the star had no TOI or CTOI entry when the catalogs were checked on 2 December 2026. This record gives no probability that the signal is a planet.

This is a separate record, not a new version of an earlier one. The author's earlier record (doi:10.5281/zenodo.24666130) concerns two other stars, TIC 116156680 and TIC 197831112.

## Verify and reproduce

Use Python 3.13 in a separate environment. From this folder:

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r code/requirements.txt
python tools/verify_release.py
python tools/reproduce_offline.py --output build/reproduced
```

The first check verifies file integrity, structured files and selected cross-file claims. The second creates a separate working copy and recomputes the Gaia subset comparison, timing sensitivity, transit-window table, QLP/TESS-SPOC depths, real periodograms, secondary scan and figures from the saved inputs. It also runs the included numerical tests. It does not rerun the 400 scrambled curves, the full survey, the original posterior chains or the complete Gaia retrieval. `VALIDATION.md` records exactly which checks were run for this release. These checks do not establish planetary status.

Add `--leo` to reproduce the five flux-level vetting cases after installing the additional dependencies listed in `REPRODUCE.md`.

The same folder can be used as a Git repository or extracted from the supporting-material ZIP. `report/` contains the public PDF and its Markdown source. Keep the report and supporting material at the same version.

## The signal

TIC 147362670 (Gaia DR3 2947768344538038912, at RA 104.6873 deg and Dec -15.9890 deg, ICRS, epoch 2016.0) has Tmag 9.45. The TESS Input Catalog gives Teff = 5219 K, a radius of 0.93 ± 0.06 Rsun and a mass of 0.89 ± 0.12 Msun, and the Gaia DR3 parallax places the star at about 84 pc.

A box least-squares search of the Quick-Look Pipeline (QLP) light curves of sectors 6, 7, 33 and 87 found a dip that repeats every 9.25 days. A transit model with a stellar-density prior, fitted to those four sectors, gives P = 9.25307 (+0.00012/-0.00007) days, a reference mid-transit time of 2217.8771 (+0.0060/-0.0058) BTJD, a duration T14 = 3.62 (+0.22/-0.21) hours and (Rp/Rstar)^2 = 384 (+37/-36) ppm. If the dip occurs on the target and the target's light is undiluted, this corresponds to a companion of about 2.0 Earth radii.

The dip was then measured in sectors 109 and 110, which the search had not used, at an ephemeris written down shortly before. That ephemeris came from an earlier and shorter fit (P = 9.25306495 days, T0 = 2217.876709 BTJD) and differs from the one above by about 4 minutes at those epochs. Aperture photometry of TESScut images gives 529 ± 92 ppm from five events there, against 505 ± 61 ppm for the same measurement in the four searched sectors. Fixed-ephemeris depths in the TESS-SPOC full-frame light curves of sectors 6, 7 and 33 (441 ± 57 ppm) agree with QLP (416 ± 59 ppm), but those two reductions share the same photons.

The data span December 2018 to November 2026, with exposure times of 30 minutes in sectors 6 and 7, 10 minutes in sector 33 and 200 seconds in sectors 87, 109 and 110. BTJD is BJD_TDB - 2457000 throughout this record. It is not UTC.

## What is in the record

| Path | Contents |
|---|---|
| `report/` | The revised four-page vetting summary prepared 4 December 2026 (`Piarrette_TIC147362670_report_v1.0.pdf`), its text source, its three figures and the table of provisional transit windows |
| `data/` | Four original QLP array inputs and three original TESS-SPOC FITS files in `data/archive/`; result files of the checks, the dated prediction files with their correction note, saved light curves and aperture photometry, the timing-fit samples, and the counts of the search in `data/survey_context.json` |
| `code/` | The analysis scripts, the search package they import and two test files |
| `tools/` | Release verification and isolated offline reproduction |
| `OPEN_QUESTIONS.md` | The unresolved questions, each with what is known, what is not known and what would settle it |
| `REPRODUCE.md` | Which script produced which number, how to rerun the analyses, and which steps need network access or an archive account |
| `PROVENANCE.md` | Where each file comes from, which packaged copies differ from the working files, and why |
| `MANIFEST.sha256` | SHA-256 values of the files in this record (`REPRODUCE.md` gives its scope) |
| `LICENSE`, `DATA_LICENSE.txt` | License of the code, and license and third-party terms of the report and data |

Start with the summary at the top of `OPEN_QUESTIONS.md`, then read the report. To check a number, use the table in `REPRODUCE.md` that maps each item of the report to its result file and script.

## Status and limits

**Status.** The signal is a candidate. It is not statistically validated and not confirmed, and it has no official designation. This record claims no discovery priority. The catalog lookup of 2 December 2026 is a dated check and does not show that no unpublished or unindexed analysis exists.

**Host star.** The source of the dip is not established. Gaia epoch photometry disfavors the G = 13.8 star 27.8 arcsec from the target under the long-duration timing solutions, which all rest on the same three epochs, and under stated assumptions about the errors and the eclipse. It is inconclusive under a competing short-duration solution. Gaia DR4 flags the target itself as a non-single star with an astrometric acceleration solution. No high-resolution imaging, follow-up spectroscopy or resolved ground-based transit photometry is available to the author, and ExoFOP listed none on 2 December 2026. The radius quoted above is conditional on all of this.

**Timing.** Two timing solutions differ by about an hour for the transits of December 2026, and the competing one rests on a single event. The observing windows in `report/transit_windows.csv` are marked as not ready for scheduling.

**Selection.** The signal is one of six that passed the project's stress test in a search of 16,557 bright K and M dwarfs, and it was chosen for detailed vetting after further checks (`data/survey_context.json`). The selection criteria and several of the tests were defined after data had been inspected. The control counts in the report are conditional on those rules. They are not survey-wide false-alarm rates.

**Tests recorded in advance.** Two tests were written to dated files before the data they concern were opened. For sectors 109 and 110 the margin is small. The prediction file has the file time 12:16:19 CET on 2 December 2026, and the 36-second run that produced the result ended at 12:17:50 CET, so the prediction was written about one minute before the run. The test script was edited 18 minutes after the run. The project's log says that the edit only added an argument, but the earlier version was not kept, so this cannot be checked. All of this is self-recorded: the evidence is file times and SHA-256 values kept in the project's own log. Nothing was time-stamped by a third party or committed to version control beforehand.

**Withheld fields.** The fit, stress-test and candidate records are packaged as copies from which the outputs of a TRICERATOPS run were removed and replaced by a marker. Those outputs were false-positive probabilities, scenario shares, a label, and a field equal to one minus the false-positive probability. They were withheld for two reasons. The run considered no neighboring star, while the neighbor at 27.8 arcsec is the main open question, and one minus a false-positive probability is not the probability that a signal is a planet. The report does not use these outputs. `PROVENANCE.md` lists the files concerned.

**Software labels.** Result files still carry automated labels and readings, such as "PC", "SURVIVES", "seen" or "excluded", and some machine-written sentences. They are the outputs of rules in the code, not designations. Where such a sentence and `OPEN_QUESTIONS.md` disagree, `OPEN_QUESTIONS.md` takes precedence.

**Reproduction.** The full Gaia epoch photometry and epoch radial velocities were not saved. The archived 12-epoch timing comparison is reproducible, but the complete Gaia analyses need a new archive retrieval. The converged transit fit ran on a rented machine, and the full survey search is not included. `REPRODUCE.md` lists what can be repeated offline.

**Conventions.** Gaia source identifiers are strings and must keep all their digits. Gaia epoch times are barycentric coordinate times (TCB), about 20 seconds from BJD_TDB, and that difference is ignored. Several result files give separations measured from the catalog J2000 position of the target, for example 27.1 arcsec for the neighbor. With both stars at epoch 2016.0 the separation is 27.8 arcsec.

## How to cite

Piarrette, Gauthier (2026). A 9.25-day transit-like signal in TESS photometry of TIC 147362670: vetting summary, data and code. Version 1.0, preliminary report and supporting material. Use the DOI displayed on the repository record once deposited.

Cite the exact version. The report is preliminary and has not been peer reviewed.

## Licenses and credits

The licenses follow the author's earlier record. The original report, documentation, figures and derived data are licensed under CC BY 4.0. The original code is MIT-licensed. Third-party data keep their own terms and are not relicensed here. This applies to the QLP light-curve values, the TESS pixel data, the ZTF values and the catalog tables returned by ExoFOP, SIMBAD, VizieR and the NASA Exoplanet Archive. It also applies to the Gaia DR3 and DR4 catalog and epoch values copied into result files. ESA distributes Gaia data under the CC BY-NC 3.0 IGO license, which is a non-commercial license. MAST states that its QLP and TESS-SPOC products are licensed under CC BY 4.0. The four LEO-Vetter summary plots are outputs of that package. `DATA_LICENSE.txt` names the files concerned.

This work used data and software from the TESS mission, QLP, TESS-SPOC, the TESS Input Catalog, Gaia, MAST, ZTF and IRSA, ExoFOP, SIMBAD, VizieR and VSX, the NASA Exoplanet Archive, LEO-Vetter, transit-diffImage and TRICERATOPS. The table gives the identifiers and references that their providers ask users to cite.

| Product | Identifier | Reference |
|---|---|---|
| QLP light curves, sectors 6, 7, 33 and 87 | doi:10.17909/t9-r086-e880 | Huang et al. 2020, RNAAS, 4, 204 (doi:10.3847/2515-5172/abca2e) and RNAAS, 4, 206 (doi:10.3847/2515-5172/abca2d). Kunimoto et al. 2021, RNAAS, 5, 234 (doi:10.3847/2515-5172/ac2ef0) |
| TESS-SPOC full-frame light curves, sectors 6, 7 and 33 | doi:10.17909/t9-wpz1-8s54 | Caldwell et al. 2020, RNAAS, 4, 201 (doi:10.3847/2515-5172/abc9b3) |
| TESS calibrated full-frame images, the source of the TESScut cutouts, sectors 6, 7, 33, 87, 109 and 110 | doi:10.17909/0cp4-2j79 | |
| Gaia DR3 | | Gaia Collaboration, Prusti et al. 2016, A&A, 595, A1. Gaia Collaboration, Vallenari et al. 2023, A&A, 674, A1 |
| Gaia DR4 | doi:10.57780/esa-da4c46f | Gaia Collaboration et al. 2026, "Gaia Data Release 4: content and properties", submitted; see the [ESA bibliography](https://gea.esac.esa.int/archive/documentation/GDR4/bib.html) |
| NASA Exoplanet Archive | | Christiansen et al. 2025, PSJ, 6, 186 (doi:10.3847/PSJ/ade3c2) |
| SIMBAD | | Wenger et al. 2000, A&AS, 143, 9 |
| VizieR | doi:10.26093/cds/vizier | Ochsenbein, Bauer & Marcout (2000), A&AS, 143, 23 |
| ZTF | | Masci et al. 2019, PASP, 131, 018003 (doi:10.1088/1538-3873/aae8ac) |
| LEO-Vetter | | Kunimoto et al. 2025, AJ, 170, 280 (doi:10.3847/1538-3881/ae070a, arXiv:2509.10619) |

Additional software references are in `REFERENCES.md`. Credits to the data providers follow.

This paper includes data collected with the TESS mission, obtained from the MAST data archive at the Space Telescope Science Institute (STScI). Funding for US Institutions for the TESS mission is provided by the NASA Explorer Program. STScI is operated by the Association of Universities for Research in Astronomy, Inc., under NASA contract NAS5-26555.

We acknowledge the use of TESS High Level Science Products (HLSP) produced by the Quick-Look Pipeline (QLP) at the TESS Science Office at MIT, which are publicly available from the Mikulski Archive for Space Telescopes (MAST). Funding for the TESS mission is provided by NASA's Science Mission directorate.

Resources supporting the production of the SPOC data products were provided by the NASA High-End Computing Program through the NASA Advanced Supercomputing Division at Ames Research Center.

This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

This research has made use of the Exoplanet Follow-up Observation Program (ExoFOP; DOI: 10.26134/ExoFOP5) website, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.

This research has made use of the NASA Exoplanet Archive, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.

This research has made use of the SIMBAD database, operated at CDS, Strasbourg, France. This research has made use of the VizieR catalogue access tool, CDS, Strasbourg, France (DOI: 10.26093/cds/vizier). The original description of the VizieR service is Ochsenbein, Bauer & Marcout (2000), A&AS, 143, 23.

Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at the Palomar Observatory as part of the Zwicky Transient Facility project. ZTF is supported by the National Science Foundation under Grants No. AST-1440341 and AST-2034437 and a collaboration including current partners Caltech, IPAC, the Oskar Klein Center at Stockholm University, the University of Maryland, University of California, Berkeley, the University of Wisconsin at Milwaukee, University of Warwick, Ruhr University, Cornell University, Northwestern University and Drexel University. Operations are conducted by COO, IPAC, and UW.

## AI assistance

Claude (Anthropic) assisted with coding and analysis. Codex (OpenAI) assisted with review, timing analysis, figures and release preparation. Gauthier Piarrette is responsible for the content.

## Contact

Contact: gauthier.piarrette@colorado.edu. A correction should name the file or claim concerned and give enough detail to reproduce the problem.
