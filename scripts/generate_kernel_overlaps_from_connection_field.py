#!/usr/bin/env python3
from __future__ import annotations

import os
import sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import argparse
import json
import math
import random
from typing import Dict, List, Tuple


Vec2 = Tuple[float, float]
Mat2 = List[List[float]]


def rot(theta: float) -> Mat2:
    c = math.cos(theta)
    s = math.sin(theta)
    return [[c, -s], [s, c]]


def mat_vec(M: Mat2, v: Vec2) -> Vec2:
    return (M[0][0] * v[0] + M[0][1] * v[1], M[1][0] * v[0] + M[1][1] * v[1])


def rot_T(theta: float) -> Mat2:
    # rotation transpose = rotation(-theta)
    return rot(-theta)


def connection_omega(x: float, y: float, *, model: str, kappa: float, scale: float) -> float:
    """
    Scalar spin-connection / rotation-rate field omega(x,y).
    Units: radians per unit length along the chosen integration path.

    Models:
      - flat: omega = 0
      - vortex: omega = kappa * exp(-r^2/scale^2)  (localized curvature-like swirl)
      - shear: omega = kappa * (x/scale)           (simple gradient)
    """
    if model == "flat":
        return 0.0

    if model == "vortex":
        r2 = x * x + y * y
        return float(kappa * math.exp(-r2 / (scale * scale)))

    if model == "shear":
        return float(kappa * (x / max(scale, 1e-12)))

    raise ValueError(f"unknown model: {model}")


def integrate_theta_along_straight_path(
    p0: Vec2,
    p1: Vec2,
    *,
    model: str,
    kappa: float,
    scale: float,
    n_steps: int,
) -> float:
    """
    Compute accumulated rotation angle theta by integrating omega along a straight path.
      theta = ∫ omega(x(s),y(s)) ds
    with ds = |p1-p0|/n_steps.

    This is the key "field-derived" ingredient: patch frame is obtained by transport,
    not by prescribing an edge map.
    """
    x0, y0 = p0
    x1, y1 = p1
    dx = (x1 - x0) / float(n_steps)
    dy = (y1 - y0) / float(n_steps)
    seg = math.hypot(dx, dy)

    theta = 0.0
    x, y = x0, y0
    for _ in range(n_steps):
        # midpoint sample
        xm = x + 0.5 * dx
        ym = y + 0.5 * dy
        omega = connection_omega(xm, ym, model=model, kappa=kappa, scale=scale)
        theta += omega * seg
        x += dx
        y += dy
    return float(theta)


def quantized_latent_step(rng: random.Random, step: float, include_diagonal: bool) -> Vec2:
    basis: List[Vec2] = [
        (step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step),
    ]
    if include_diagonal:
        basis += [
            (step, step), (step, -step), (-step, step), (-step, -step),
        ]
    return basis[rng.randrange(0, len(basis))]


def jitter(rng: random.Random, v: Vec2, amp: float) -> Vec2:
    if amp <= 0:
        return v
    jx = (rng.random() * 2.0 - 1.0) * amp
    jy = (rng.random() * 2.0 - 1.0) * amp
    return (v[0] + jx, v[1] + jy)


def main() -> None:
    ap = argparse.ArgumentParser()

    ap.add_argument("--out", required=True, help="output JSON with overlaps.{AB,BC,CA}")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--n", type=int, default=200, help="paired steps per edge")
    ap.add_argument("--step", type=float, default=0.1, help="latent step magnitude")
    ap.add_argument("--include-diagonal", action="store_true")

    # Connection field
    ap.add_argument("--model", choices=["flat", "vortex", "shear"], default="vortex")
    ap.add_argument("--kappa", type=float, default=0.8, help="connection strength")
    ap.add_argument("--scale", type=float, default=1.0, help="connection scale")

    # Integration resolution (path discretization)
    ap.add_argument("--int-steps", type=int, default=500)

    # Patch geometry (triangle centers)
    ap.add_argument("--L", type=float, default=1.0, help="triangle side length scale")

    # Optional small coordinate noise (keep << tol_step)
    ap.add_argument("--jitter", type=float, default=0.0, help="tiny jitter applied to observed steps in patch coords")

    args = ap.parse_args()

    rng = random.Random(int(args.seed))

    # Patch centers in latent plane (an equilateral-ish triangle)
    L = float(args.L)
    A = (0.0, 0.0)
    B = (L, 0.0)
    C = (0.5 * L, (math.sqrt(3.0) / 2.0) * L)

    origin = (0.0, 0.0)

    # Frame angle at each patch derived by integrating omega along origin->patch center
    th_A = integrate_theta_along_straight_path(origin, A, model=args.model, kappa=args.kappa, scale=args.scale, n_steps=int(args.int_steps))
    th_B = integrate_theta_along_straight_path(origin, B, model=args.model, kappa=args.kappa, scale=args.scale, n_steps=int(args.int_steps))
    th_C = integrate_theta_along_straight_path(origin, C, model=args.model, kappa=args.kappa, scale=args.scale, n_steps=int(args.int_steps))

    # Observed step in patch coordinates = R(theta_patch)^T * latent_step
    # (i.e., patch frame is rotated by theta; coordinates are expressed in that frame)
    RT_A = rot_T(th_A)
    RT_B = rot_T(th_B)
    RT_C = rot_T(th_C)

    n = int(args.n)
    step = float(args.step)
    inc_diag = bool(args.include_diagonal)
    jit = float(args.jitter)

    def make_edge_pairs(RT_src: Mat2, RT_dst: Mat2) -> Tuple[List[List[float]], List[List[float]]]:
        src_steps: List[List[float]] = []
        dst_steps: List[List[float]] = []
        for _ in range(n):
            d_lat = quantized_latent_step(rng, step, inc_diag)
            s = mat_vec(RT_src, d_lat)
            t = mat_vec(RT_dst, d_lat)
            s = jitter(rng, s, jit)
            t = jitter(rng, t, jit)
            src_steps.append([float(s[0]), float(s[1])])
            dst_steps.append([float(t[0]), float(t[1])])
        return src_steps, dst_steps

    AB_A, AB_B = make_edge_pairs(RT_A, RT_B)
    BC_B, BC_C = make_edge_pairs(RT_B, RT_C)
    CA_C, CA_A = make_edge_pairs(RT_C, RT_A)

    out: Dict[str, object] = {
        "meta": {
            "name": "Kernel-derived overlaps from connection field",
            "seed": int(args.seed),
            "n_steps_per_edge": n,
            "step": step,
            "include_diagonal": inc_diag,
            "jitter": jit,
            "connection": {
                "model": args.model,
                "kappa": float(args.kappa),
                "scale": float(args.scale),
                "int_steps": int(args.int_steps),
            },
            "patch_centers": {"A": list(A), "B": list(B), "C": list(C)},
            "patch_frame_angles_rad": {"A": th_A, "B": th_B, "C": th_C},
            "note": (
                "Paired overlap steps are generated by sampling a latent step in a common plane and "
                "expressing it in each patch's transported local frame. Patch frames are derived by "
                "integrating a connection omega(x,y) along origin->patch-center straight paths."
            ),
        },
        "overlaps": {
            "AB": {"A": AB_A, "B": AB_B},
            "BC": {"B": BC_B, "C": BC_C},
            "CA": {"C": CA_C, "A": CA_A},
        },
    }

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)


if __name__ == "__main__":
    main()
