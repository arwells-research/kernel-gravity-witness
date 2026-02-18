from __future__ import annotations

import subprocess
import sys
from pathlib import Path


def test_certification_contract(tmp_path):
    repo_root = Path(__file__).resolve().parents[1]

    glob_pat = str(repo_root / "tests" / "fixtures" / "cglue" / "*.json")
    out_csv = tmp_path / "atlas.csv"

    cmd = [
        "sigma-gravity-certify",
        "--glob",
        glob_pat,
        "--out",
        str(out_csv),
    ]

    rc = subprocess.run(cmd, cwd=str(repo_root)).returncode

    assert rc == 0
    assert out_csv.exists()

    report = out_csv.with_suffix(".report.json")
    assert report.exists()
