"""Verify distribution integrity, parseability and selected cross-file claims.

Run from any directory. This does not establish that the signal is a planet.
Only files listed in MANIFEST.sha256 are authenticated; local build outputs and
environments are ignored. Unexpected files elsewhere are reported.
"""
from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
IGNORED = {"build", ".venv", ".git", "__pycache__", ".pytest_cache"}


def load(name):
    return json.loads((ROOT / "data/results/validation" / name).read_text())


def main():
    manifest = ROOT / "MANIFEST.sha256"
    if not manifest.exists():
        raise SystemExit("MANIFEST.sha256 is missing; distribution is not finalized.")
    expected = {}
    for line in manifest.read_text().splitlines():
        digest, name = line.split("  ", 1)
        assert re.fullmatch(r"[0-9a-f]{64}", digest), name
        relative = Path(name)
        assert not relative.is_absolute() and ".." not in relative.parts, name
        assert name not in expected, name
        expected[name] = digest
    counts = {"files": 0, "python_files": 0, "json_files": 0}
    for name, digest in expected.items():
        p = ROOT / name
        assert p.is_file() and not p.is_symlink(), f"Missing or unsafe file: {name}"
        assert hashlib.sha256(p.read_bytes()).hexdigest() == digest, f"Hash mismatch: {name}"
        counts["files"] += 1
        if p.suffix == ".py":
            ast.parse(p.read_text(), filename=name)
            counts["python_files"] += 1
        if p.suffix == ".json":
            json.loads(p.read_text())
            counts["json_files"] += 1
    unexpected = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*") if p.is_file()
                  and not any(part in IGNORED for part in p.relative_to(ROOT).parts)
                  and str(p.relative_to(ROOT)) not in expected and p.name != "MANIFEST.sha256"]
    assert not unexpected, f"Unmanifested files: {unexpected}"
    d = load("tic147362670_requested_checks_2026-12-02.json")
    controls = d["controls"]
    assert len(controls) == 400
    real = d["periodograms"]["iii"]["signal"]["snr"]
    qualifying = [x["statistic"] for x in controls if x["statistic"] is not None]
    assert len(qualifying) == 42
    assert sum(x >= real for x in qualifying) == 0
    assert sum(x["top_peak"]["snr"] >= real for x in controls) == 271
    assert sum(x["top_peak"]["snr"] >= real and x["top_peak"]["n_events"] >= 3 for x in controls) == 189
    secondary = [x["secondary"]["snr"] for x in controls if x["secondary"] is not None]
    assert len(secondary) == 284
    assert sum(x >= d["secondary"]["best"]["snr"] for x in secondary) == 16
    recovery = load("TIC147362670_new_sectors_2026-12-02.json")["new"]
    assert recovery["n_transits"] == 5 and recovery["n_controls"] == 57
    assert round(recovery["depth_ppm"]) == 529 and round(recovery["sigma_ppm"]) == 92
    assert recovery["controls_at_or_above"] == 0
    a = load("tic147362670_leo_vetter_2026-12-02.json")["runs"]
    b = load("tic147362670_leo_vetter_more_2026-12-02.json")["runs"]
    c = load("tic147362670_bin_audit_2026-12-03/leo_recheck.json")["runs"]
    assert a["A"]["passes"] and not a["B"]["passes"]
    assert b["B2"]["passes"] and b["C"]["passes"] and c["corrected_mixed"]["passes"]
    assert round(c["corrected_mixed"]["metrics"]["CHI"], 2) == 12.52
    print(json.dumps({"status": "pass", **counts, "saved_control_counts": "matched", "reported_outcomes": "matched"}, indent=2))


if __name__ == "__main__":
    main()
