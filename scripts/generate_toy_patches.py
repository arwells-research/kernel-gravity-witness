#!/usr/bin/env python3
from __future__ import annotations

import os
import sys

# allow `from src...` when running as `python scripts/...`
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import argparse
import json
import math
import random
from typing import Dict, List, Tuple


Vec2 = Tuple[float, float]
Mat2 = List[List[float]]  # [[a,b],[c,d]]


def rot(theta: float) -> Mat2:
    c = math.cos(theta)
    s = math.sin(theta)
    return [[c, -s], [s, c]]


def mat_mul(A: Mat2, B: Mat2) -> Mat2:
    return [
        [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
        [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
    ]


def mat_vec(M: Mat2, v: Vec2) -> Vec2:
    return (M[0][0] * v[0] + M[0][1] * v[1], M[1][0] * v[0] + M[1][1] * v[1])


def det2(M: Mat2) -> float:
    return float(M[0][0] * M[1][1] - M[0][1] * M[1][0])


def spd_shear(eps: float, k: float) -> Mat2:
    return [[1.0 + eps, k], [k, 1.0 - eps]]


def normalize_det_to_one(M: Mat2) -> Mat2:
    d = det2(M)
    if abs(d) < 1e-18:
        return M
    s = 1.0 / math.sqrt(abs(d))
    return [[M[0][0] * s, M[0][1] * s], [M[1][0] * s, M[1][1] * s]]


def add_noise(rng: random.Random, v: Vec2, sigma: float) -> Vec2:
    if sigma <= 0:
        return v
    nx = (rng.random() * 2.0 - 1.0) * sigma
    ny = (rng.random() * 2.0 - 1.0) * sigma
    return (v[0] + nx, v[1] + ny)


def gen_base_steps_quantized(rng: random.Random, n: int, step: float = 0.1, include_diagonal: bool = True) -> List[Vec2]:
    """
    Generate steps from a finite discrete set (exact repeats) so unit inference
    can find supported clusters at very small tol_step (e.g., 1e-9).
    """
    basis: List[Vec2] = [
        (step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step),
    ]
    if include_diagonal:
        basis += [
            (step, step), (step, -step), (-step, step), (-step, -step),
        ]
    out: List[Vec2] = []
    for _ in range(n):
        out.append(basis[rng.randrange(0, len(basis))])
    return out


def gen_base_steps_noisy(rng: random.Random, n: int, step: float = 0.1, texture: float = 0.02) -> List[Vec2]:
    """
    Noisy step generator (NOT compatible with extremely small tol_step unless
    texture is also extremely small).
    """
    out: List[Vec2] = []
    for _ in range(n):
        u = rng.random()
        if u < 0.25:
            v = (step, 0.0)
        elif u < 0.50:
            v = (0.0, step)
        elif u < 0.75:
            v = (-step, 0.0)
        else:
            v = (0.0, -step)

        jx = (rng.random() * 2.0 - 1.0) * texture
        jy = (rng.random() * 2.0 - 1.0) * texture
        out.append((v[0] + jx, v[1] + jy))
    return out


def pairs_from_map(
    *,
    rng: random.Random,
    steps_src: List[Vec2],
    M: Mat2,
    noise_sigma: float,
) -> Tuple[List[Vec2], List[Vec2]]:
    src = steps_src
    dst: List[Vec2] = []
    for v in src:
        w = mat_vec(M, v)
        w = add_noise(rng, w, noise_sigma)
        dst.append(w)
    return src, dst


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, help="output json file")
    ap.add_argument("--mode", required=True, choices=["flat", "curved", "curved_orthogonal"])
    ap.add_argument("--n-steps", type=int, default=200, help="paired steps per edge (default 200)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--noise", type=float, default=0.0, help="additive noise amplitude in dst steps")
    ap.add_argument("--step-mode", choices=["quantized", "noisy"], default="quantized")
    ap.add_argument("--step", type=float, default=0.1, help="base step magnitude for quantized/noisy generators")
    ap.add_argument("--include-diagonal", action="store_true", help="include diagonal steps in quantized basis")
    ap.add_argument("--texture", type=float, default=0.02, help="texture amplitude for step-mode=noisy")
    args = ap.parse_args()

    rng = random.Random(int(args.seed))
    n = int(args.n_steps)
    noise = float(args.noise)

    # Edge maps
    if args.mode == "flat":
        M_ab = [[1.0, 0.0], [0.0, 1.0]]
        M_bc = [[1.0, 0.0], [0.0, 1.0]]
        M_ca = [[1.0, 0.0], [0.0, 1.0]]

    elif args.mode == "curved_orthogonal":
        th_ab = +0.050
        th_bc = -0.070
        th_ca = +0.075
        M_ab = rot(th_ab)
        M_bc = rot(th_bc)
        M_ca = rot(th_ca)

    else:  # "curved"
        th_ab = +0.050
        th_bc = -0.070
        th_ca = +0.075

        R_ab = rot(th_ab)
        R_bc = rot(th_bc)
        R_ca = rot(th_ca)

        S_ab = spd_shear(eps=+0.03, k=+0.18)
        S_bc = spd_shear(eps=-0.02, k=-0.14)
        S_ca = spd_shear(eps=+0.01, k=+0.12)

        M_ab = normalize_det_to_one(mat_mul(R_ab, S_ab))
        M_bc = normalize_det_to_one(mat_mul(R_bc, S_bc))
        M_ca = normalize_det_to_one(mat_mul(R_ca, S_ca))

    # Step generator
    if args.step_mode == "quantized":
        def gen(nsteps: int) -> List[Vec2]:
            return gen_base_steps_quantized(
                rng, nsteps, step=float(args.step), include_diagonal=bool(args.include_diagonal)
            )
    else:
        def gen(nsteps: int) -> List[Vec2]:
            return gen_base_steps_noisy(
                rng, nsteps, step=float(args.step), texture=float(args.texture)
            )

    # Independent per-edge step ensembles (paired by index)
    steps_AB_A = gen(n)
    AB_A, AB_B = pairs_from_map(rng=rng, steps_src=steps_AB_A, M=M_ab, noise_sigma=noise)

    steps_BC_B = gen(n)
    BC_B, BC_C = pairs_from_map(rng=rng, steps_src=steps_BC_B, M=M_bc, noise_sigma=noise)

    steps_CA_C = gen(n)
    CA_C, CA_A = pairs_from_map(rng=rng, steps_src=steps_CA_C, M=M_ca, noise_sigma=noise)

    out: Dict[str, object] = {
        "meta": {
            "name": "Toy patch overlap generator (kernel-gravity-witness)",
            "mode": args.mode,
            "seed": int(args.seed),
            "n_steps_per_edge": n,
            "noise": noise,
            "step_mode": args.step_mode,
            "step": float(args.step),
            "include_diagonal": bool(args.include_diagonal),
            "texture": float(args.texture),
            "note": (
                "Produces paired overlap step ensembles per edge: AB(A,B), BC(B,C), CA(C,A). "
                "Use step-mode=quantized for exact repeated steps compatible with small tol_step."
            ),
        },
        "true_edge_maps": {
            "A_to_B": {"M": M_ab, "det": det2(M_ab)},
            "B_to_C": {"M": M_bc, "det": det2(M_bc)},
            "C_to_A": {"M": M_ca, "det": det2(M_ca)},
        },
        "overlaps": {
            "AB": {
                "A": [[float(x), float(y)] for (x, y) in AB_A],
                "B": [[float(x), float(y)] for (x, y) in AB_B],
            },
            "BC": {
                "B": [[float(x), float(y)] for (x, y) in BC_B],
                "C": [[float(x), float(y)] for (x, y) in BC_C],
            },
            "CA": {
                "C": [[float(x), float(y)] for (x, y) in CA_C],
                "A": [[float(x), float(y)] for (x, y) in CA_A],
            },
        },
    }

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)


if __name__ == "__main__":
    main()
