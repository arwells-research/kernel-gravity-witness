#!/usr/bin/env python3
"""
Run a calibration sweep (synthetic overlaps -> witness outputs) and certify results.

Pipeline (layered):
  1) Generate synthetic overlap datasets (overlaps_*.json)
  2) Run witness checkpoint to produce C-GLUE outputs (cglue_*.json)
  3) Certify outputs using sigma-gravity-admissibility (CSV atlas + JSON report)

Outputs (by default):
  results/sweep/overlaps/overlaps_k{...}_g{...}.json
  results/sweep/cglue/cglue_k{...}_g{...}.json
  results/atlas/cglue_atlas.csv
  results/atlas/cglue_atlas.report.json
"""

from __future__ import annotations

import argparse
import math
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import List, Sequence, Tuple


@dataclass(frozen=True)
class SweepPoint:
    kappa: float
    gamma: float
    phi: float


def _fmt(x: float) -> str:
    # Stable filename formatting; avoid scientific notation unless needed.
    # e.g. 0.0 -> 0p0, 0.25 -> 0p25, 1.2 -> 1p2
    s = f"{x:.6f}".rstrip("0").rstrip(".")
    if s == "-0":
        s = "0"
    return s.replace(".", "p").replace("-", "m")


def _run(cmd: Sequence[str], *, cwd: Path) -> int:
    return int(subprocess.run(list(cmd), cwd=str(cwd)).returncode)


def _ensure_dir(p: Path) -> None:
    os.makedirs(p, exist_ok=True)


def _default_kappas() -> List[float]:
    return [0.0, 0.4, 0.8]


def _default_gammas() -> List[float]:
    return [0.0, 0.1, 0.2]


def _parse_floats_csv(s: str) -> List[float]:
    out: List[float] = []
    for tok in s.split(","):
        tok = tok.strip()
        if not tok:
            continue
        out.append(float(tok))
    return out


def _build_points(kappas: List[float], gammas: List[float], phis: List[float]) -> List[SweepPoint]:
    pts: List[SweepPoint] = []
    for k in kappas:
        for g in gammas:
            for p in phis:
                pts.append(SweepPoint(kappa=float(k), gamma=float(g), phi=float(p)))
    return pts


def _generate_and_witness_one(
    *,
    repo_root: Path,
    generator: Path,
    checkpoint: Path,
    out_overlaps: Path,
    out_cglue: Path,
    seed_base: int,
    idx: int,
    pt: SweepPoint,
    n: int,
    step: float,
    include_diagonal: bool,
    jitter: float,
    omega_model: str,
    lambda_model: str,
    scale: float,
    int_steps: int,
    L: float,
) -> Tuple[SweepPoint, int]:
    seed = int(seed_base + idx)

    gen_cmd = [
        sys.executable,
        str(generator),
        "--out",
        str(out_overlaps),
        "--seed",
        str(seed),
        "--n",
        str(int(n)),
        "--step",
        str(float(step)),
        "--jitter",
        str(float(jitter)),
        "--omega-model",
        str(omega_model),
        "--kappa",
        str(float(pt.kappa)),
        "--lambda-model",
        str(lambda_model),
        "--gamma",
        str(float(pt.gamma)),
        "--strain-axis-phi",
        str(float(pt.phi)),
        "--scale",
        str(float(scale)),
        "--int-steps",
        str(int(int_steps)),
        "--L",
        str(float(L)),
    ]
    if include_diagonal:
        gen_cmd.append("--include-diagonal")

    rc = _run(gen_cmd, cwd=repo_root)
    if rc != 0:
        return pt, rc

    chk_cmd = [
        sys.executable,
        str(checkpoint),
        "--infile",
        str(out_overlaps),
        "--outfile",
        str(out_cglue),
    ]
    rc = _run(chk_cmd, cwd=repo_root)
    return pt, rc


def main() -> int:
    ap = argparse.ArgumentParser(description="Run synthetic calibration sweep and certify outputs.")
    ap.add_argument("--jobs", type=int, default=0, help="Parallel jobs (0 => os.cpu_count()).")

    ap.add_argument(
        "--generator",
        default="scripts/generate_kernel_overlaps_from_connection_field_edges_nonmetric.py",
        help="Overlap generator script path (default: scripts/generate_kernel_overlaps_from_connection_field_edges_nonmetric.py).",
    )
    ap.add_argument(
        "--checkpoint",
        default="scripts/checkpoint_CGLUE_kernel_transport_obstruction.py",
        help="Witness checkpoint script path (default: scripts/checkpoint_CGLUE_kernel_transport_obstruction.py).",
    )

    ap.add_argument("--kappas", default=None, help='Comma list, e.g. "0.0,0.4,0.8" (default: built-in).')
    ap.add_argument("--gammas", default=None, help='Comma list, e.g. "0.0,0.1,0.2" (default: built-in).')
    ap.add_argument("--phis", default="0.0", help='Comma list of strain-axis-phi values (radians). Default "0.0".')

    ap.add_argument("--omega-model", choices=["flat", "vortex", "shear"], default="vortex")
    ap.add_argument("--lambda-model", choices=["flat", "radial", "linear"], default="flat")

    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--step", type=float, default=0.1)
    ap.add_argument("--include-diagonal", action="store_true")
    ap.add_argument("--jitter", type=float, default=0.0)

    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--int-steps", type=int, default=8000)
    ap.add_argument("--L", type=float, default=1.0)

    ap.add_argument("--seed-base", type=int, default=1000, help="Base seed; per-point seed = seed_base + idx.")
    ap.add_argument("--fail-fast", action="store_true", help="Stop at first failure (default: keep going).")

    ap.add_argument("--out-overlaps-dir", default="results/sweep/overlaps")
    ap.add_argument("--out-cglue-dir", default="results/sweep/cglue")
    ap.add_argument("--atlas-out", default="results/atlas/cglue_atlas.csv")
    ap.add_argument("--atlas-glob", default=None, help="Override glob for certification; default uses out-cglue-dir/*.json")
    ap.add_argument("--include-row-debug", action="store_true", help="Include row_debug in certification report.")

    args = ap.parse_args()

    repo_root = Path(__file__).resolve().parents[1]

    generator = (repo_root / args.generator).resolve()
    checkpoint = (repo_root / args.checkpoint).resolve()
    if not generator.exists():
        print(f"ERROR: generator not found: {generator}", file=sys.stderr)
        return 2
    if not checkpoint.exists():
        print(f"ERROR: checkpoint not found: {checkpoint}", file=sys.stderr)
        return 2

    kappas = _parse_floats_csv(args.kappas) if args.kappas is not None else _default_kappas()
    gammas = _parse_floats_csv(args.gammas) if args.gammas is not None else _default_gammas()
    phis = _parse_floats_csv(args.phis)

    points = _build_points(kappas, gammas, phis)
    if not points:
        print("ERROR: empty sweep (no points)", file=sys.stderr)
        return 2

    out_overlaps_dir = repo_root / args.out_overlaps_dir
    out_cglue_dir = repo_root / args.out_cglue_dir
    _ensure_dir(out_overlaps_dir)
    _ensure_dir(out_cglue_dir)
    _ensure_dir((repo_root / "results" / "atlas"))

    jobs = int(args.jobs)
    if jobs <= 0:
        jobs = os.cpu_count() or 1

    # Generate + witness each point
    failures: List[Tuple[SweepPoint, int]] = []
    futures = []

    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for idx, pt in enumerate(points):
            tag = f"k{_fmt(pt.kappa)}_g{_fmt(pt.gamma)}_phi{_fmt(pt.phi)}"
            out_overlaps = out_overlaps_dir / f"overlaps_{tag}.json"
            out_cglue = out_cglue_dir / f"cglue_{tag}.json"

            futures.append(
                ex.submit(
                    _generate_and_witness_one,
                    repo_root=repo_root,
                    generator=generator,
                    checkpoint=checkpoint,
                    out_overlaps=out_overlaps,
                    out_cglue=out_cglue,
                    seed_base=int(args.seed_base),
                    idx=idx,
                    pt=pt,
                    n=int(args.n),
                    step=float(args.step),
                    include_diagonal=bool(args.include_diagonal),
                    jitter=float(args.jitter),
                    omega_model=str(args.omega_model),
                    lambda_model=str(args.lambda_model),
                    scale=float(args.scale),
                    int_steps=int(args.int_steps),
                    L=float(args.L),
                )
            )

        for fut in as_completed(futures):
            pt, rc = fut.result()
            if rc != 0:
                failures.append((pt, rc))
                if args.fail_fast:
                    print(f"FAILED point k={pt.kappa} g={pt.gamma} phi={pt.phi} (rc={rc})", file=sys.stderr)
                    return 3

    if failures:
        print(f"WARNING: {len(failures)} sweep points failed during generation/witness.", file=sys.stderr)
        for pt, rc in failures[:10]:
            print(f"  - k={pt.kappa} g={pt.gamma} phi={pt.phi} :: rc={rc}", file=sys.stderr)
        # Continue to certification anyway; it will certify what exists.

    # Certify
    atlas_out = str((repo_root / args.atlas_out).resolve())
    atlas_glob = (
        args.atlas_glob
        if args.atlas_glob is not None
        else str((out_cglue_dir / "*.json").resolve())
    )

    cert_cmd = ["sigma-gravity-certify", "--glob", atlas_glob, "--out", atlas_out]
    if args.include_row_debug:
        cert_cmd.append("--include-row-debug")

    rc = _run(cert_cmd, cwd=repo_root)
    if rc != 0:
        print("ERROR: certification failed (sigma-gravity-certify)", file=sys.stderr)
        return rc

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
