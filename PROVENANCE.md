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
- The data/archive files were recovered from a cache or re-downloaded and matched the historical input hashes exactly. No light-curve values were altered during packaging.

public_copy_changes.json lists the original-packaging change categories using only public relative paths. Its entries are descriptive; MANIFEST.sha256 supplies the final hashes.

## What the historical records establish

The project's rules, hashes and times are self-recorded. The work was not committed to version control as it ran and has no independent timestamp proving pre-registration. Several analyses followed inspection, and their rules are not blind even if recorded before a particular computation.

The sectors-109–110 prediction file was recorded about one minute before the run according to local times. The exact script version that ran was not retained. The sector-111 prediction is a redacted copy with a correction beside it: an original UTC label actually held BJD_TDB, the writing time was approximate, and data existence was overstated. Its intended rule is to test before accessing that sector, not before any observations existed.

The scratch provenance notes should not all be described as "before-run hashes". In particular, the requested-checks hash note was recorded about 1.5 minutes after the run began, and a 3 December timing-sensitivity hash note followed the result by about 47 seconds. Some notes contain multiple script versions that were not retained. These limits prevent a blanket claim that every rule or file version was independently frozen before every run.

The archived numerical outcomes are preserved even where their software labels are stronger than the report: PC, SURVIVES, "excluded", and "significant" are pipeline classifications under particular rules. They are not official candidate designations or model-independent exclusions. The report and OPEN_QUESTIONS.md give the qualified interpretation. Stored false_alarm_estimate values are conditional control statistics with finite-sample corrections, not planet probabilities or a calibrated survey false-alarm rate. Stored upper_limits_3sigma values are formal estimates, not injection-tested detection limits.

## What cannot be reproduced from the release alone

The complete Gaia epoch photometry and radial velocities, original cloud-fit chains and cloud package listing, full image cutouts, and full survey data are unavailable here. The 12-epoch Gaia timing comparison and the saved photometry computations can be rerun. See REPRODUCE.md and VALIDATION.md for exact boundaries. A complete independent scientific validation would require more than reproducing the saved calculations.
