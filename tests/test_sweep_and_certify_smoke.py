from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path


def test_sweep_and_certify_smoke(tmp_path):
    repo_root = Path(__file__).resolve().parents[1]

    # Small, fast grid: 2x2 = 4 points
    atlas_out = tmp_path / "cglue_atlas.csv"

    cmd = [
        sys.executable,
        str(repo_root / "scripts" / "run_calibration_sweep_and_certify.py"),
        "--jobs",
        "1",
        "--lambda-model",
        "radial",
        "--kappas",
        "0.0,0.8",
        "--gammas",
        "0.0,0.2",
        "--atlas-out",
        str(atlas_out),
        "--out-overlaps-dir",
        str(tmp_path / "overlaps"),
        "--out-cglue-dir",
        str(tmp_path / "cglue"),
    ]

    rc = subprocess.run(cmd, cwd=str(repo_root)).returncode
    assert rc == 0
    assert atlas_out.exists()

    report = atlas_out.with_suffix(".report.json")
    assert report.exists()

    j = json.loads(report.read_text(encoding="utf-8"))
    counts = j.get("counts", {})
    assert counts.get("matched_files") == 4
    assert counts.get("parsed_rows") == 4
    assert counts.get("parse_failures") == 0
    assert counts.get("rejected") == 0
    assert counts.get("admissible") == 4
