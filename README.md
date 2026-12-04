# TIC 147362670 — transit-signal vetting

**[Read the four-page report (PDF, about 680 KB)](report/Piarrette_TIC147362670_report_v1.0.pdf)**

[Zenodo report and code/data archive](https://doi.org/10.5281/zenodo.24835316) · [ExoFOP TIC page](https://exofop.ipac.caltech.edu/tess/target.php?id=147362670#files)

Gauthier Piarrette · Version 1.0 · Prepared 4 December 2026

A preliminary report, supporting measurements and analysis code for a **9.25-day transit-like signal** in the bright K dwarf TIC 147362670 (Tmag 9.45). The dip appears in four QLP sectors and recurs in the author's photometry of two sectors not used in the search, with a combined depth of **529 ± 92 ppm** across five additional events. This target was selected for detailed reporting after that recovery.

**The signal is unvalidated.** Its source star and planetary nature remain unresolved. The report presents the evidence and limitations for expert assessment; it has not been peer reviewed. Catalog status was checked on 2 December 2026, when no TOI or CTOI entry was found.

## Start here

| To… | Read… |
|---|---|
| Assess the candidate | [Report and figures](report/Piarrette_TIC147362670_report_v1.0.pdf) |
| Understand the unresolved issues | [Open questions](OPEN_QUESTIONS.md) |
| Trace a result to its inputs and code | [Analysis map](ANALYSIS_MAP.md) and [data guide](data/README.md) |
| Reproduce the supported calculations | [Reproduction instructions](REPRODUCE.md) and [completed checks](VALIDATION.md) |
| Check the history and public-copy edits | [Provenance](PROVENANCE.md) |

## Main limits

- **Source assignment:** a nearby variable star also shows the same-period dip in QLP. Gaia measurements disfavor it under the long-duration timing solutions, but cannot test the competing short-duration solution. The target itself has a Gaia DR4 acceleration solution; unresolved companions remain possible.
- **Vetting:** the report retains both failed and corrected LEO-Vetter runs. The 400 scrambled-control results depend on the stated event-selection rules and are not a survey-wide false-alarm rate or a planet probability.
- **Timing and completeness:** the observing windows are provisional. Full Gaia epoch data and the original cloud-fit chains are unavailable in this release. The reproducible subset and remaining gaps are documented explicitly.

## Verify and reproduce

File-integrity verification needs only Python's standard library:

```sh
python3 tools/verify_release.py
```

For numerical reproduction, use Python 3.13 in a separate environment:

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r code/requirements.txt
python tools/reproduce_offline.py --output build/reproduced
```

The runner works in an isolated copy with network access disabled. It checks the included tests, saved Gaia subset, timing fits, transit windows, QLP/TESS-SPOC depths, real periodograms and secondary scan. See [REPRODUCE.md](REPRODUCE.md) for the optional five-case LEO-Vetter check and what is not rerun.

The complete working files total about **26 MB**, or **19 MB compressed**. The report can be read on its own. [MANIFEST.sha256](MANIFEST.sha256) covers the distributed files; generated outputs and local environments are excluded.

## Citation, credits and contact

Cite Gauthier Piarrette (2026), *A 9.25-day transit-like signal in TESS photometry of TIC 147362670: vetting summary, data and code*, version 1.0, [doi:10.5281/zenodo.24835316](https://doi.org/10.5281/zenodo.24835316). [CITATION.cff](CITATION.cff) provides citation metadata.

The immutable Zenodo v1.0 archive matches repository commit [34b3e00](https://github.com/gauthierpiarrette/TIC-147362670-transit-analysis/tree/34b3e00f294a6543c68b512e2f7b086a89152860). Subsequent citation-link updates do not change its report, code or scientific results.

Original code is [MIT-licensed](LICENSE). Original report, figures, documentation and derived results are CC BY 4.0; third-party observations retain their own terms, including Gaia's non-commercial license. See [data terms](DATA_LICENSE.txt) and [references and acknowledgments](REFERENCES.md).

Claude (Anthropic) and Codex (OpenAI) were used to write and revise analysis code and report text, and to assist with analysis and review. Gauthier Piarrette is responsible for the content.

Contact: [gauthier.piarrette@colorado.edu](mailto:gauthier.piarrette@colorado.edu).
