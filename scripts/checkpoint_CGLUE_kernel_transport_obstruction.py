from __future__ import annotations

import os
import sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import argparse
import json
from typing import Dict, List, Tuple

from src.displacement import Disp
from src.gluing import (
    infer_patch_unit,
    loop_obstruction_from_edges,
    bootstrap_loop_obstruction_edges,
    unit_instability_from_splits,
    loop_invariants,
    loop_polar,
    rot_only_loop_witness,
    edge_polar_block,
    edge_strain_summary,
    fit_metric_tensor_least_squares,
)


def _load_steps(arr: List[List[float]]) -> List[Disp]:
    return [Disp((float(x), float(y))) for x, y in arr]


def _mat_max_abs_diff(A: List[List[float]], B: List[List[float]]) -> float:
    return float(
        max(
            abs(float(A[0][0]) - float(B[0][0])),
            abs(float(A[0][1]) - float(B[0][1])),
            abs(float(A[1][0]) - float(B[1][0])),
            abs(float(A[1][1]) - float(B[1][1])),
        )
    )


def _classify_holonomy(
    *,
    rot_only_norm: float,
    strain_max: float,
    eps_rot: float,
    eps_strain: float,
) -> str:
    """
    Diagnostic-only regime label.

    - flat: both rotation and strain below thresholds
    - orthogonal_curvature: rotation present but strain negligible
    - affine_nonmetric: strain present (dominant indicator)
    - mixed: both above thresholds (rare; indicates both curvature + nonmetricity)
    """
    r = float(rot_only_norm)
    s = float(strain_max)

    r_on = r >= float(eps_rot)
    s_on = s >= float(eps_strain)

    if (not r_on) and (not s_on):
        return "flat"
    if r_on and (not s_on):
        return "orthogonal_curvature"
    if (not r_on) and s_on:
        return "affine_nonmetric"
    return "mixed"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--infile", required=True, help="input json with overlaps.{AB,BC,CA}")
    ap.add_argument("--outfile", required=True, help="output json artifact")
    ap.add_argument("--tol-step", type=float, default=1e-9)
    ap.add_argument("--min-support", type=int, default=2)
    ap.add_argument("--bootstrap", type=int, default=0, help="bootstrap replicates (0 disables)")
    ap.add_argument("--seed", type=int, default=123, help="bootstrap RNG seed")

    # NEW: diagnostic thresholds (purely interpretive; do not affect computations)
    ap.add_argument("--eps-rot", type=float, default=1e-6, help="rotation-only norm threshold for regime label")
    ap.add_argument("--eps-strain", type=float, default=1e-10, help="strain threshold for regime label")

    # NEW: if strain_max <= eps_strain_sanity, require R_loop ~= R_polar within tol
    ap.add_argument("--eps-strain-sanity", type=float, default=1e-10, help="when strain is below this, enable sanity checks")
    ap.add_argument("--eps-sanity-mat", type=float, default=1e-10, help="matrix max-abs tolerance for sanity checks")
    ap.add_argument("--eps-sanity-scalar", type=float, default=1e-10, help="scalar tolerance for sanity checks")
    args = ap.parse_args()

    with open(args.infile, "r", encoding="utf-8") as f:
        data = json.load(f)

    overlaps = data.get("overlaps", {})
    if not all(k in overlaps for k in ("AB", "BC", "CA")):
        raise ValueError("input must include overlaps AB, BC, CA")

    AB = {"A": _load_steps(overlaps["AB"]["A"]), "B": _load_steps(overlaps["AB"]["B"])}
    BC = {"B": _load_steps(overlaps["BC"]["B"]), "C": _load_steps(overlaps["BC"]["C"])}
    CA = {"C": _load_steps(overlaps["CA"]["C"]), "A": _load_steps(overlaps["CA"]["A"])}

    # For patch-unit reporting (single merged inference per patch):
    steps_A = AB["A"] + CA["A"]
    steps_B = AB["B"] + BC["B"]
    steps_C = BC["C"] + CA["C"]

    A = infer_patch_unit("A", steps_A, tol_step=args.tol_step, min_support=args.min_support)
    B = infer_patch_unit("B", steps_B, tol_step=args.tol_step, min_support=args.min_support)
    C = infer_patch_unit("C", steps_C, tol_step=args.tol_step, min_support=args.min_support)

    obs = loop_obstruction_from_edges(AB=AB, BC=BC, CA=CA)

    # per-patch unit instability from the two incident edge ensembles
    ui_A = unit_instability_from_splits(
        "A",
        steps_edge1=AB["A"],
        steps_edge2=CA["A"],
        tol_step=args.tol_step,
        min_support=args.min_support,
        edge1_label="AB.A",
        edge2_label="CA.A",
    )
    ui_B = unit_instability_from_splits(
        "B",
        steps_edge1=AB["B"],
        steps_edge2=BC["B"],
        tol_step=args.tol_step,
        min_support=args.min_support,
        edge1_label="AB.B",
        edge2_label="BC.B",
    )
    ui_C = unit_instability_from_splits(
        "C",
        steps_edge1=BC["C"],
        steps_edge2=CA["C"],
        tol_step=args.tol_step,
        min_support=args.min_support,
        edge1_label="BC.C",
        edge2_label="CA.C",
    )

    inv = loop_invariants(obs.loop_M)
    pol = loop_polar(obs.loop_M)

    # rotation-only loop witness from polar rotation factors of edge maps
    rot_only = rot_only_loop_witness(
        M_ab=obs.T_ab.M,
        M_bc=obs.T_bc.M,
        M_ca=obs.T_ca.M,
    )

    transitions = {
        "A_to_B": {"M": obs.T_ab.M, "method": obs.T_ab.method},
        "B_to_C": {"M": obs.T_bc.M, "method": obs.T_bc.method},
        "C_to_A": {"M": obs.T_ca.M, "method": obs.T_ca.method},
    }

    # per-edge polar blocks + summary
    transitions_polar = {
        "A_to_B": edge_polar_block(obs.T_ab.M),
        "B_to_C": edge_polar_block(obs.T_bc.M),
        "C_to_A": edge_polar_block(obs.T_ca.M),
    }
    strain_summary = edge_strain_summary(transitions_polar)

    metric_fit = fit_metric_tensor_least_squares(
        transitions,
        normalize="trace",
        eps_eig=1e-12,
    )

    # diagnostic regime + “channel” scalars
    rot_only_norm = float(rot_only.get("rot_only_obstruction_norm", float("nan")))
    rot_only_angle = float(rot_only.get("rot_only_angle_rad", float("nan")))
    strain_max = float(strain_summary.get("strain_max", float("nan")))
    strain_mean = float(strain_summary.get("strain_mean", float("nan")))

    if isinstance(metric_fit, dict) and metric_fit.get("enabled", False):
        mres = float(metric_fit.get("global_residual_F", float("nan")))
        eps_ratio = float(args.eps_strain_sanity)  # treat <= this as ~0 for ratio purposes

        if (strain_max == strain_max) and (mres == mres) and (abs(strain_max) > eps_ratio):
            metric_fit["ratio_to_edge_strain_max"] = mres / float(strain_max)
        else:
            metric_fit["ratio_to_edge_strain_max"] = None

        metric_fit["ratio_note"] = (
            "Defined as metric_fit.global_residual_F / nonmetricity_index "
            "(edge_strain_summary.strain_max), with epsilon gate eps_strain_sanity."
        )
        
    regime = _classify_holonomy(
        rot_only_norm=rot_only_norm,
        strain_max=strain_max,
        eps_rot=float(args.eps_rot),
        eps_strain=float(args.eps_strain),
    )

    # sanity checks when strain is tiny
    sanity: Dict[str, object] = {
        "enabled": False,
        "note": (
            "When nonmetricity is negligible, polar loop rotation R should match the "
            "rotation-only loop R_loop (from composing per-edge polar rotations)."
        ),
    }

    if strain_max <= float(args.eps_strain_sanity):
        sanity["enabled"] = True

        R_loop_rot_only = rot_only.get("R_loop", None)
        R_loop_polar = pol.get("R", None)

        if isinstance(R_loop_rot_only, list) and isinstance(R_loop_polar, list):
            maxabs = _mat_max_abs_diff(R_loop_rot_only, R_loop_polar)
        else:
            maxabs = float("nan")

        # scalar consistency
        rot_resid_pol = float(pol.get("rot_residual_norm_F", float("nan")))
        strain_pol = float(pol.get("strain_norm_F", float("nan")))

        sanity.update(
            {
                "strain_max": strain_max,
                "strain_mean": strain_mean,
                "loop_polar_strain_norm_F": strain_pol,
                "maxabs_Rloop_diff": float(maxabs),
                "rot_only_norm": rot_only_norm,
                "loop_polar_rot_residual_norm_F": rot_resid_pol,
                "ok_Rloop_match": bool(maxabs <= float(args.eps_sanity_mat)),
                "ok_rot_norm_match": bool(abs(rot_only_norm - rot_resid_pol) <= float(args.eps_sanity_scalar)),
            }
        )

    out: Dict[str, object] = {
        "meta": {
            "checkpoint": "C-GLUE",
            "name": "Kernel Transport / Atlas Gluing Obstruction Witness",
            "infile": args.infile,
            "tol_step": args.tol_step,
            "min_support": args.min_support,
            "bootstrap": int(args.bootstrap),
            "seed": int(args.seed),
            "diagnostic_thresholds": {
                "eps_rot": float(args.eps_rot),
                "eps_strain": float(args.eps_strain),
                "eps_strain_sanity": float(args.eps_strain_sanity),
                "eps_sanity_mat": float(args.eps_sanity_mat),
                "eps_sanity_scalar": float(args.eps_sanity_scalar),
            },
            "note": (
                "Pure Σ₂ diagnostic with edge-specific overlaps. "
                "Transitions are OLS fits on paired overlap steps per edge. "
                "Loop obstruction is ||M_loop - I||_F for M_loop = M_CA M_BC M_AB. "
                "Also reports per-patch unit instability by splitting unit inference across incident edges, "
                "loop decompositions (invariants + polar decomposition), "
                "a rotation-only loop witness (polar rotation factors per edge), "
                "per-edge polar decomposition blocks with strain/rotation summary, "
                "and a diagnostic holonomy regime label (flat / orthogonal_curvature / affine_nonmetric / mixed)."
            ),
        },
        "patch_units": {
            "A": {"a": list(A.a), "b": list(A.b), "area": A.area},
            "B": {"a": list(B.a), "b": list(B.b), "area": B.area},
            "C": {"a": list(C.a), "b": list(C.b), "area": C.area},
        },
        "unit_instability": {
            "A": ui_A,
            "B": ui_B,
            "C": ui_C,
        },
        "transitions": transitions,
        "transitions_polar": transitions_polar,
        "edge_strain_summary": strain_summary,
        "loop": {
            "M_loop": obs.loop_M,
            "loop_obstruction_norm": obs.loop_obstruction_norm,
            "loop_invariants": inv,
            "loop_polar": pol,
            "loop_rot_only": rot_only,
            # NEW: headline diagnostic channels + regime
            "holonomy_regime": regime,
            "curvature_angle_rad": rot_only_angle,
            "curvature_obstruction_norm": rot_only_norm,
            "nonmetricity_index": strain_max,  # use strain_max as conservative index
            "nonmetricity_index_note": "Defined as edge_strain_summary.strain_max (max ||S_edge - I||_F).",
            "sanity": sanity,
            "meta": obs.meta,
            "metric_fit": metric_fit,
        },

    }

    if args.bootstrap and args.bootstrap > 0:
        bs = bootstrap_loop_obstruction_edges(AB=AB, BC=BC, CA=CA, n_boot=int(args.bootstrap), seed=int(args.seed))
        out["bootstrap"] = {
            "n": bs.n,
            "seed": bs.seed,
            "method": bs.method,
            "mean": bs.mean,
            "std": bs.std,
            "p05": bs.p05,
            "p50": bs.p50,
            "p95": bs.p95,
        }

    with open(args.outfile, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)


if __name__ == "__main__":
    main()
