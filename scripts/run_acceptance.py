#!/usr/bin/env python3
"""
Fully automated acceptance runner for kernel-gravity-witness.

Runs the binding acceptance tests defined in docs/ACCEPTANCE_TESTS.md by:
1) generating synthetic overlap inputs (calibration fixtures)
2) running the witness checkpoint
3) asserting scalar invariants, regime labels, and invariances

Exit code:
  0  -> all acceptance tests passed
  1  -> at least one test failed (details printed)

Usage:
  python scripts/run_acceptance.py
  python scripts/run_acceptance.py --fast
  python scripts/run_acceptance.py --keep
  python scripts/run_acceptance.py --workdir results/acceptance_runs
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple


# -----------------------------
# Utilities
# -----------------------------

def _run(cmd: List[str], *, cwd: Optional[str] = None) -> None:
    proc = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed (exit={proc.returncode}): {' '.join(cmd)}\n\n--- output ---\n{proc.stdout}\n")
    # Keep stdout quiet unless caller wants verbose; output is still available via exception.


def _read_json(path: str) -> Dict[str, Any]:
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def _f(v: Any) -> float:
    try:
        return float(v)
    except Exception:
        return float("nan")


def _isfinite(x: float) -> bool:
    return (x == x) and (abs(x) != float("inf"))


def _fmt(x: Any) -> str:
    if isinstance(x, float):
        if abs(x) < 1e-12:
            return f"{x:.3e}"
        return f"{x:.6f}"
    return str(x)


@dataclass
class WitnessScalars:
    regime: str
    curvature_norm: float
    nonmetricity: float
    sanity_enabled: Optional[bool]
    ok_Rloop_match: Optional[bool]
    ok_rot_norm_match: Optional[bool]


def _extract_scalars(outj: Dict[str, Any]) -> WitnessScalars:
    loop = outj.get("loop", {})
    regime = str(loop.get("holonomy_regime", ""))
    curv = _f(loop.get("curvature_obstruction_norm", float("nan")))
    nonmet = _f(loop.get("nonmetricity_index", float("nan")))
    sanity = loop.get("sanity", {})
    sanity_enabled = sanity.get("enabled", None)
    ok_Rloop = sanity.get("ok_Rloop_match", None)
    ok_rot = sanity.get("ok_rot_norm_match", None)
    return WitnessScalars(
        regime=regime,
        curvature_norm=curv,
        nonmetricity=nonmet,
        sanity_enabled=bool(sanity_enabled) if sanity_enabled is not None else None,
        ok_Rloop_match=bool(ok_Rloop) if ok_Rloop is not None else None,
        ok_rot_norm_match=bool(ok_rot) if ok_rot is not None else None,
    )


def _assert(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


# -----------------------------
# Fixture + checkpoint wiring
# -----------------------------

def gen_fixture(
    *,
    out_json: str,
    kappa: float,
    gamma: float,
    phi: float,
    seed: int,
    n: int,
    step: float,
    int_steps: int,
    L: float,
) -> None:
    """
    Uses the *calibration fixture generator* (not the witness) to make overlap data.
    This does not add assumptions to the witness.
    """
    cmd = [
        sys.executable,
        "scripts/generate_kernel_overlaps_from_connection_field_edges_nonmetric.py",
        "--out", out_json,
        "--omega-model", "vortex",
        "--kappa", str(kappa),
        "--lambda-model", "radial",
        "--gamma", str(gamma),
        "--strain-axis-phi", str(phi),
        "--scale", "1.0",
        "--int-steps", str(int_steps),
        "--L", str(L),
        "--seed", str(seed),
        "--n", str(n),
        "--step", str(step),
        "--include-diagonal",
        "--jitter", "0.0",
    ]
    _run(cmd)


def run_witness(
    *,
    infile: str,
    outfile: str,
    seed: int,
    bootstrap: int,
) -> None:
    cmd = [
        sys.executable,
        "scripts/checkpoint_CGLUE_kernel_transport_obstruction.py",
        "--infile", infile,
        "--outfile", outfile,
        "--bootstrap", str(bootstrap),
        "--seed", str(seed),
    ]
    _run(cmd)


# -----------------------------
# Acceptance tests
# -----------------------------

@dataclass
class Thresholds:
    eps_small: float          # generic near-zero gate
    eps_phi_var: float        # invariance tolerance
    eps_strict_inc: float     # strict monotonicity epsilon
    curv_big: float           # "clearly nonzero" curvature gate
    nonmet_big: float         # "clearly nonzero" nonmetricity gate


def test_flat(*, work: str, th: Thresholds, cfg: Dict[str, Any]) -> None:
    # Test 1 — Flat Transport
    inpath = os.path.join(work, "flat_in.json")
    outpath = os.path.join(work, "flat_out.json")
    gen_fixture(
        out_json=inpath,
        kappa=0.0,
        gamma=0.0,
        phi=0.0,
        seed=cfg["seed"],
        n=cfg["n"],
        step=cfg["step"],
        int_steps=cfg["int_steps"],
        L=cfg["L"],
    )
    run_witness(infile=inpath, outfile=outpath, seed=cfg["seed"], bootstrap=cfg["bootstrap"])
    s = _extract_scalars(_read_json(outpath))

    _assert(s.regime == "flat", f"[Flat] holonomy_regime expected 'flat', got '{s.regime}'")
    _assert(abs(s.curvature_norm) < th.eps_small, f"[Flat] curvature_obstruction_norm too large: {s.curvature_norm}")
    _assert(abs(s.nonmetricity) < th.eps_small, f"[Flat] nonmetricity_index too large: {s.nonmetricity}")


def test_pure_curvature(*, work: str, th: Thresholds, cfg: Dict[str, Any]) -> None:
    # Test 2 — Pure Curvature Channel
    inpath = os.path.join(work, "curv_in.json")
    outpath = os.path.join(work, "curv_out.json")
    gen_fixture(
        out_json=inpath,
        kappa=0.8,
        gamma=0.0,
        phi=0.0,
        seed=cfg["seed"],
        n=cfg["n"],
        step=cfg["step"],
        int_steps=cfg["int_steps"],
        L=cfg["L"],
    )
    run_witness(infile=inpath, outfile=outpath, seed=cfg["seed"], bootstrap=cfg["bootstrap"])
    s = _extract_scalars(_read_json(outpath))

    _assert(s.regime == "orthogonal_curvature", f"[PureCurv] expected 'orthogonal_curvature', got '{s.regime}'")
    _assert(s.curvature_norm > th.curv_big, f"[PureCurv] curvature_obstruction_norm too small: {s.curvature_norm}")
    _assert(abs(s.nonmetricity) < th.eps_small, f"[PureCurv] nonmetricity_index should be ~0, got: {s.nonmetricity}")


def test_mixed(*, work: str, th: Thresholds, cfg: Dict[str, Any]) -> None:
    # Test 3 — Mixed Channel Activation
    inpath = os.path.join(work, "mixed_in.json")
    outpath = os.path.join(work, "mixed_out.json")
    gen_fixture(
        out_json=inpath,
        kappa=0.8,
        gamma=0.2,
        phi=0.0,
        seed=cfg["seed"],
        n=cfg["n"],
        step=cfg["step"],
        int_steps=cfg["int_steps"],
        L=cfg["L"],
    )
    run_witness(infile=inpath, outfile=outpath, seed=cfg["seed"], bootstrap=cfg["bootstrap"])
    s = _extract_scalars(_read_json(outpath))

    _assert(s.regime == "mixed", f"[Mixed] expected 'mixed', got '{s.regime}'")
    _assert(s.curvature_norm > th.curv_big, f"[Mixed] curvature_obstruction_norm too small: {s.curvature_norm}")
    _assert(s.nonmetricity > th.nonmet_big, f"[Mixed] nonmetricity_index too small: {s.nonmetricity}")


def test_nonmetricity_monotone(*, work: str, th: Thresholds, cfg: Dict[str, Any]) -> None:
    # Test 4 — Nonmetricity Monotonicity
    gammas = [0.0, 0.05, 0.1, 0.2, 0.4]
    vals: List[float] = []

    for g in gammas:
        inpath = os.path.join(work, f"mono_in_g{str(g).replace('.','p')}.json")
        outpath = os.path.join(work, f"mono_out_g{str(g).replace('.','p')}.json")
        gen_fixture(
            out_json=inpath,
            kappa=0.8,
            gamma=float(g),
            phi=0.0,
            seed=cfg["seed"],
            n=cfg["n"],
            step=cfg["step"],
            int_steps=cfg["int_steps"],
            L=cfg["L"],
        )
        run_witness(infile=inpath, outfile=outpath, seed=cfg["seed"], bootstrap=cfg["bootstrap"])
        s = _extract_scalars(_read_json(outpath))
        vals.append(float(s.nonmetricity))

    # strict increase (with epsilon to avoid floating edge cases)
    for i in range(1, len(vals)):
        _assert(
            vals[i] > vals[i - 1] + th.eps_strict_inc,
            f"[Monotone] nonmetricity_index not strictly increasing: gamma[{i-1}]={gammas[i-1]} -> {vals[i-1]} "
            f"but gamma[{i}]={gammas[i]} -> {vals[i]}",
        )


def test_phi_invariance(*, work: str, th: Thresholds, cfg: Dict[str, Any]) -> None:
    # Test 5 — Gauge / Basis Invariance (phi sweep)
    phis = [0.0, 0.4, 0.8, 1.2]
    curvs: List[float] = []
    nonmets: List[float] = []

    for p in phis:
        inpath = os.path.join(work, f"phi_in_p{str(p).replace('.','p')}.json")
        outpath = os.path.join(work, f"phi_out_p{str(p).replace('.','p')}.json")
        gen_fixture(
            out_json=inpath,
            kappa=0.8,
            gamma=0.2,
            phi=float(p),
            seed=cfg["seed"],
            n=cfg["n"],
            step=cfg["step"],
            int_steps=cfg["int_steps"],
            L=cfg["L"],
        )
        run_witness(infile=inpath, outfile=outpath, seed=cfg["seed"], bootstrap=cfg["bootstrap"])
        s = _extract_scalars(_read_json(outpath))
        curvs.append(float(s.curvature_norm))
        nonmets.append(float(s.nonmetricity))

    curv_span = max(curvs) - min(curvs)
    nonmet_span = max(nonmets) - min(nonmets)

    _assert(curv_span < th.eps_phi_var, f"[PhiInv] curvature_obstruction_norm span too large: {curv_span} (vals={curvs})")
    _assert(nonmet_span < th.eps_phi_var, f"[PhiInv] nonmetricity_index span too large: {nonmet_span} (vals={nonmets})")


def test_sanity_rotation_consistency(*, work: str, th: Thresholds, cfg: Dict[str, Any]) -> None:
    # Test 6 — Rotation Consistency Sanity Check
    inpath = os.path.join(work, "sanity_in.json")
    outpath = os.path.join(work, "sanity_out.json")
    gen_fixture(
        out_json=inpath,
        kappa=0.8,
        gamma=0.0,
        phi=0.0,
        seed=cfg["seed"],
        n=cfg["n"],
        step=cfg["step"],
        int_steps=cfg["int_steps"],
        L=cfg["L"],
    )
    run_witness(infile=inpath, outfile=outpath, seed=cfg["seed"], bootstrap=cfg["bootstrap"])
    outj = _read_json(outpath)
    s = _extract_scalars(outj)

    _assert(abs(s.nonmetricity) < th.eps_small, f"[Sanity] expected negligible nonmetricity, got {s.nonmetricity}")
    _assert(s.sanity_enabled is True, f"[Sanity] expected sanity.enabled == true, got {s.sanity_enabled}")
    _assert(s.ok_Rloop_match is True, f"[Sanity] expected sanity.ok_Rloop_match == true, got {s.ok_Rloop_match}")
    _assert(s.ok_rot_norm_match is True, f"[Sanity] expected sanity.ok_rot_norm_match == true, got {s.ok_rot_norm_match}")


# -----------------------------
# Main
# -----------------------------

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", default=None, help="Directory to store intermediate inputs/outputs (default: temp dir)")
    ap.add_argument("--keep", action="store_true", help="Keep workdir (do not delete temp dir)")
    ap.add_argument("--fast", action="store_true", help="Use smaller bootstrap for faster run")
    ap.add_argument("--verbose", action="store_true", help="Print progress and scalar summaries")
    args = ap.parse_args()

    cfg = {
        "seed": 1,
        "n": 200,
        "step": 0.1,
        "int_steps": 8000,
        "L": 1.0,
        "bootstrap": 50 if args.fast else 200,
    }

    # Acceptance tolerances (chosen to match the current instrument numerics)
    th = Thresholds(
        eps_small=1e-8,
        eps_phi_var=1e-9,
        eps_strict_inc=1e-12,
        curv_big=1.0,
        nonmet_big=0.05,
    )

    # Workdir handling
    if args.workdir is None:
        work = tempfile.mkdtemp(prefix="acceptance_kernel_gravity_witness_")
        temp = True
    else:
        work = args.workdir
        os.makedirs(work, exist_ok=True)
        temp = False

    failures: List[str] = []
    tests = [
        ("Test 1 — Flat Transport", test_flat),
        ("Test 2 — Pure Curvature Channel", test_pure_curvature),
        ("Test 3 — Mixed Channel Activation", test_mixed),
        ("Test 4 — Nonmetricity Monotonicity", test_nonmetricity_monotone),
        ("Test 5 — Gauge / Basis Invariance (phi)", test_phi_invariance),
        ("Test 6 — Rotation Consistency Sanity", test_sanity_rotation_consistency),
    ]

    try:
        for name, fn in tests:
            if args.verbose:
                print(f"[RUN] {name}")
            try:
                fn(work=work, th=th, cfg=cfg)
                if args.verbose:
                    print(f"[OK ] {name}")
            except Exception as e:
                failures.append(f"{name}: {e}")
                if args.verbose:
                    print(f"[FAIL] {name}: {e}")

        if failures:
            print("\nACCEPTANCE: FAILED\n")
            for f in failures:
                print(f"- {f}")
            print(f"\nWorkdir: {work}")
            sys.exit(1)

        print("ACCEPTANCE: PASSED")
        if args.verbose:
            print(f"Workdir: {work}")

    finally:
        if temp and (not args.keep) and (args.workdir is None):
            shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
