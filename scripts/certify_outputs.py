#!/usr/bin/env python3
"""
Certify kernel-gravity-witness outputs using sigma-gravity-admissibility.

This script is a thin wrapper over the certification instrument:

    sigma-gravity-certify

It does NOT compute invariants. It certifies and summarizes already-produced
witness outputs into:

    results/atlas/cglue_atlas.csv
    results/atlas/cglue_atlas.report.json

Layering:
- kernel-gravity-witness: produces witness outputs
- sigma-gravity-admissibility: certifies schema + predicate admissibility
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Certify witness outputs via sigma-gravity-admissibility.")
    ap.add_argument(
        "--glob",
        default="results/**/*.json",
        help='Glob for witness output JSON files (default: "results/**/*.json").',
    )
    ap.add_argument(
        "--out",
        default="results/atlas/cglue_atlas.csv",
        help='Output CSV atlas path (default: "results/atlas/cglue_atlas.csv").',
    )
    ap.add_argument(
        "--report",
        default=None,
        help="Optional JSON report path. If omitted, written alongside --out with .report.json.",
    )
    ap.add_argument(
        "--fail-fast",
        action="store_true",
        help="Stop on first parse error (default: continue and record parse failures).",
    )
    ap.add_argument(
        "--include-row-debug",
        action="store_true",
        help="Include full row_debug snapshots in JSON report (default: off).",
    )
    return ap.parse_args()


def main() -> int:
    args = parse_args()
    repo_root = Path(__file__).resolve().parents[1]

    out_path = Path(args.out)
    out_dir = out_path.parent
    os.makedirs(out_dir, exist_ok=True)

    cmd = [
        "sigma-gravity-certify",
        "--glob",
        args.glob,
        "--out",
        args.out,
    ]
    if args.report is not None:
        cmd.extend(["--report", args.report])
    if args.fail_fast:
        cmd.append("--fail-fast")
    if args.include_row_debug:
        cmd.append("--include-row-debug")

    # Run from repo root so default glob resolves predictably.
    try:
        return int(subprocess.run(cmd, cwd=str(repo_root)).returncode)
    except FileNotFoundError:
        print(
            "ERROR: sigma-gravity-certify not found.\n"
            "Install sigma-gravity-admissibility first, e.g.:\n"
            "  pip install -e ../sigma-gravity-admissibility\n"
            "or install it from its published package location.",
            file=sys.stderr,
        )
        return 127


if __name__ == "__main__":
    raise SystemExit(main())
    