# Archived scratch provenance

These selected historical notes and input files are retained for audit. Public-copy names and some hashes have been redacted. They are not all unchanged, and not every hash note predates its run. See the release PROVENANCE.md for the chronology and limits.

## pre_run_hashes/

Historical hash notes for analysis scripts. Some precede their runs and some do not. Earlier script versions were not retained, and changed public copies withhold their original hashes. The table gives the notes' recorded local times, not an external timestamp. See the release PROVENANCE.md.

| File | Script(s) | Last written (CET, 2 Dec 2026) |
|---|---|---|
| `leo147_more_pixel_sha_before_run.txt` | `tic147362670_leo_vetter_more.py`, `tic147362670_leo_pixel.py`, `tic147362670_requested_checks.py` | 18:00 |
| `ztf_rules_sha_before_run.txt` | `tic147362670_ztf_neighbour.py` (two versions) | 19:12 |
| `image_calibration_sha_before_run.txt` | `tic147362670_image_calibration.py` | 19:50 |
| `gaia_epoch_sha_before_run.txt` | `gaia_dr4_epoch_checks.py` (three versions) | 20:16 |
| `gaia_robustness_sha_before_run.txt` | `tic147362670_gaia_robustness.py` (three versions) | 21:37 |
| `gaia_quality_timing_sha.txt` | `tic147362670_gaia_quality_timing.py` | 22:18 |

These notes are self-recorded. They carry no external timestamp.

## leo_inputs_tic147362670/meta.json

The ephemeris, star parameters and sector lists written by `scripts/tic147362670_leo_inputs.py` on 2 December 2026
(17:49 CET). `scripts/tic147362670_leo_vetter.py`, `tic147362670_leo_vetter_more.py`, `tic147362670_leo_pixel.py` and
`tic147362670_bin_audit.py` read it from the inputs folder given on their command line. The four prepared light
curves that sat beside it (`runA.csv`, `runB_new.csv`, `runB2_new.csv`, `runC.csv`) are already kept, byte for byte,
in `results/validation/tic147362670_bin_audit_2026-12-03/`.

## leo_env_pip_freeze.txt, leo_env_python_version.txt

The packages of the separate Python environment in which LEO-Vetter was run (leo_vetter 1.2.0), listed on 3 December
2026 from the environment itself. That environment also lives in a temporary folder. transit-diffImage was installed
from a local clone; its repository and commit are given on its line.
