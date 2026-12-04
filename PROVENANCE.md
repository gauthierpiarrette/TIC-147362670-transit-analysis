# Provenance and public-copy changes

Version 1.0, prepared 4 December 2026. Analysis results are dated 2–3 December 2026.

## Origin and scope

These materials are a target-specific release from the author's research project. They include TIC 147362670, the supporting analysis scripts, the search package, and selected dependencies shared with an earlier target. The original research files and previously sent outreach PDF are retained separately. The public report was revised for a standalone release and is not byte-identical to the outreach PDF.

MANIFEST.sha256 authenticates every distributed file except itself. The manifest is the authority for the bytes of this release. Checksums inside historical result files describe earlier analysis states, not necessarily the distributed source. File modification times are not evidence of when a scientific rule was chosen.

## Public-copy edits

- This target's entries were selected from wider survey and multi-target records. Other unreleased candidates, private correspondence and local machine paths are not distributed.
- Working names were made neutral (requested_checks and consistency), with matching imports and result references. Report paths were changed to reports/tic147362670 for an isolated reproduction copy. These are packaging edits, not changes to measured values.
- The report and documentation now state the nearby star's same-period QLP dip, the Gaia timing and data-availability limits, failed and corrected LEO runs, and the conditional nature of the scrambled-control results.
- The PDF renderer supports an explicit report directory and Chrome path. tools/ supplies safe verification and reproduction entry points. The underlying newstars package is unchanged.
- Unsupported automated TRICERATOPS outputs were replaced by "withheld, see PROVENANCE.md" in eight fit/candidate records. Those calculations did not include neighboring-star scenarios and are not usable as validation. The photometric fit parameters were retained. No planet probability is supplied by this release.
- Original checksums for changed or redacted files are withheld, including references in other changed files. Publishing such a checksum can allow recovery of a removed short name by guessing it. These fields contain an explicit withholding marker, not a purported hash of the public copy. Current hashes are in MANIFEST.sha256. This does not turn a redacted prediction into an independently timestamped registration.
- Four archived LEO-Vetter summary plots were regenerated with accurate labels. Their two overview rows both contain the same detrended input, because raw flux was not supplied to these runs. This corrects the former "Raw" label without changing the saved metrics or decisions.
- The data/archive files were recovered from a cache or re-downloaded and matched the historical input hashes exactly. No light-curve values were altered during packaging.

[public_copy_changes.json](public_copy_changes.json) lists the original-packaging and later release-polish change categories using only public relative paths. Its entries are descriptive; MANIFEST.sha256 supplies the final hashes.

## What the historical records establish

The project's rules, hashes and times are self-recorded. The work was not committed to version control as it ran and has no independent timestamp proving pre-registration. Several analyses followed inspection, and their rules are not blind even if recorded before a particular computation.

The sectors-109–110 prediction file was recorded about one minute before the run according to local times. The exact script version that ran was not retained. The sector-111 prediction is a redacted copy with a correction beside it: an original UTC label actually held BJD_TDB, the writing time was approximate, and data existence was overstated. Its intended rule is to test before accessing that sector, not before any observations existed.

The scratch provenance notes should not all be described as "before-run hashes". In particular, the requested-checks hash note was recorded about 1.5 minutes after the run began, and a 3 December timing-sensitivity hash note followed the result by about 47 seconds. Some notes contain multiple script versions that were not retained. These limits prevent a blanket claim that every rule or file version was independently frozen before every run.

The archived numerical outcomes are preserved even where their software labels are stronger than the report: PC, SURVIVES, "excluded", and "significant" are pipeline classifications under particular rules. They are not official candidate designations or model-independent exclusions. The report and OPEN_QUESTIONS.md give the qualified interpretation. Stored false_alarm_estimate values are conditional control statistics with finite-sample corrections, not planet probabilities or a calibrated survey false-alarm rate. Stored upper_limits_3sigma values are formal estimates, not injection-tested detection limits.

## What cannot be reproduced from the release alone

The complete Gaia epoch photometry and radial velocities, original cloud-fit chains and cloud package listing, full image cutouts, and full survey data are unavailable here. The 12-epoch Gaia timing comparison and the saved photometry computations can be rerun. See REPRODUCE.md and VALIDATION.md for exact boundaries. A complete independent scientific validation would require more than reproducing the saved calculations.

## Withheld probability fields

Eight fit, stress-test and candidate records omit unsupported TRICERATOPS false-positive probabilities, scenario shares, classification labels and a value equal to one minus the false-positive probability. The run did not consider neighboring stars, while the nearby variable star is a central unresolved question. One minus a model's false-positive probability is not, by itself, the probability that this signal is a planet. The omitted fields carry an explicit marker, and the report uses none of them.

## Recovery timing and input identifiers

For sectors 109–110, the prediction file's recorded time is 12:16:19 CET on 2 December 2026. The 36-second recovery run ended at 12:17:50 CET. The script was edited 18 minutes later. The project log describes that edit as adding an argument, but the earlier script was not retained, so that explanation cannot be independently checked from this release. These are local records, not third-party timestamps.

On 4 December 2026, all 15 retained fields in each of the four QLP inputs were compared with newly downloaded MAST v01 products and matched exactly. [The archive manifest](data/archive/archive_manifest.json) records the product URIs, versions, newly downloaded FITS hashes, parsed-field names and verification date. Those FITS hashes describe the verification downloads; the separate NPZ hashes identify the original cached arrays distributed here.

This target-specific release is separate from the author's earlier [two-target record](https://doi.org/10.5281/zenodo.24666130), which concerns TIC 116156680 and TIC 197831112. It makes no claim of discovery priority over unpublished or unindexed work.


## Report revision before deposit, 4 December 2026

The report clarifies the search's 2.5% period-ratio grouping, untested grouped peaks, image-injection sensitivity, host-density prior, reuse of the same Gaia epochs, recovery selection and alternative timing. Aggregate outcomes for nine other recovery tests were recounted from their result files and added to data/survey_context.json; no other target is identified. The report now links to this repository and gives an explicit code/text assistance statement. The Colorado address remains the author's chosen contact, without an affiliation claim. No DOI is asserted before assignment.

The requested-checks script's historical phrase "about 18:10 CET" conflicts with its recorded run time: the result ended at 18:13:19 CET after 876.9 seconds, implying a start around 17:58:42 CET. The approximate docstring time is not reliable evidence of when the rules were fixed. The reported ordering remains a self-recorded claim, as stated in the report.
