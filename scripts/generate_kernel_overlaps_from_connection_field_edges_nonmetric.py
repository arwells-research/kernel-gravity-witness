#!/usr/bin/env python3
from __future__ import annotations

import os, sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import argparse, json, math, random
from typing import Dict, List, Tuple

Vec2 = Tuple[float, float]
Mat2 = List[List[float]]


def rot(theta: float) -> Mat2:
    c = math.cos(theta); s = math.sin(theta)
    return [[c, -s], [s, c]]


def mat_mul(A: Mat2, B: Mat2) -> Mat2:
    return [
        [A[0][0]*B[0][0] + A[0][1]*B[1][0], A[0][0]*B[0][1] + A[0][1]*B[1][1]],
        [A[1][0]*B[0][0] + A[1][1]*B[1][0], A[1][0]*B[0][1] + A[1][1]*B[1][1]],
    ]


def mat_vec(M: Mat2, v: Vec2) -> Vec2:
    return (M[0][0]*v[0] + M[0][1]*v[1], M[1][0]*v[0] + M[1][1]*v[1])


def omega(x: float, y: float, *, model: str, kappa: float, scale: float) -> float:
    if model == "flat":
        return 0.0
    if model == "vortex":
        r2 = x*x + y*y
        return float(kappa * math.exp(-r2 / (scale*scale)))
    if model == "shear":
        return float(kappa * (x / max(scale, 1e-12)))
    raise ValueError(model)


def lam(x: float, y: float, *, model: str, gamma: float, scale: float) -> float:
    """
    Scalar nonmetricity/strain-rate field lambda(x,y) integrated along edges to produce eta_edge.
    Models:
      - flat: 0
      - radial: gamma * exp(-r^2/scale^2)
      - linear: gamma * (y/scale)
    """
    if model == "flat":
        return 0.0
    if model == "radial":
        r2 = x*x + y*y
        return float(gamma * math.exp(-r2 / (scale*scale)))
    if model == "linear":
        return float(gamma * (y / max(scale, 1e-12)))
    raise ValueError(model)


def integrate_scalar(
    f,
    p0: Vec2,
    p1: Vec2,
    *,
    n_steps: int,
) -> float:
    x0,y0 = p0; x1,y1 = p1
    dx = (x1-x0)/n_steps; dy = (y1-y0)/n_steps
    ds = math.hypot(dx,dy)
    acc = 0.0
    x,y = x0,y0
    for _ in range(n_steps):
        xm = x + 0.5*dx; ym = y + 0.5*dy
        acc += float(f(xm, ym)) * ds
        x += dx; y += dy
    return float(acc)


def strain_det1(eta: float, *, phi: float) -> Mat2:
    """
    Determinant-1 anisotropic strain (pure shear) rotated by angle phi:
      S = R(phi) diag(e^eta, e^-eta) R(-phi)
    det(S)=1 exactly.
    """
    e = math.exp(eta)
    em = math.exp(-eta)
    D = [[e, 0.0], [0.0, em]]
    R = rot(phi)
    RT = rot(-phi)
    return mat_mul(R, mat_mul(D, RT))


def quant_step(rng: random.Random, step: float, diag: bool) -> Vec2:
    basis = [(step,0.0),(-step,0.0),(0.0,step),(0.0,-step)]
    if diag:
        basis += [(step,step),(step,-step),(-step,step),(-step,-step)]
    return basis[rng.randrange(len(basis))]


def jitter(rng: random.Random, v: Vec2, amp: float) -> Vec2:
    if amp <= 0: return v
    return (v[0] + (rng.random()*2-1)*amp, v[1] + (rng.random()*2-1)*amp)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--step", type=float, default=0.1)
    ap.add_argument("--include-diagonal", action="store_true")
    ap.add_argument("--jitter", type=float, default=0.0)

    # Curvature (rotation holonomy) field
    ap.add_argument("--omega-model", choices=["flat","vortex","shear"], default="vortex")
    ap.add_argument("--kappa", type=float, default=0.8)

    # Nonmetricity (strain) field
    ap.add_argument("--lambda-model", choices=["flat","radial","linear"], default="flat")
    ap.add_argument("--gamma", type=float, default=0.0)
    ap.add_argument("--strain-axis-phi", type=float, default=0.0,
                    help="strain principal axis rotation angle (radians)")

    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--int-steps", type=int, default=8000)
    ap.add_argument("--L", type=float, default=1.0)
    args = ap.parse_args()

    rng = random.Random(int(args.seed))

    L = float(args.L)
    A = (0.0, 0.0)
    B = (L, 0.0)
    C = (0.5*L, (math.sqrt(3)/2)*L)

    # Edge-integrated curvature angles
    th_AB = integrate_scalar(
        lambda x,y: omega(x,y, model=args.omega_model, kappa=args.kappa, scale=args.scale),
        A, B, n_steps=int(args.int_steps)
    )
    th_BC = integrate_scalar(
        lambda x,y: omega(x,y, model=args.omega_model, kappa=args.kappa, scale=args.scale),
        B, C, n_steps=int(args.int_steps)
    )
    th_CA = integrate_scalar(
        lambda x,y: omega(x,y, model=args.omega_model, kappa=args.kappa, scale=args.scale),
        C, A, n_steps=int(args.int_steps)
    )

    # Edge-integrated nonmetricity/strain parameters (eta)
    eta_AB = integrate_scalar(
        lambda x,y: lam(x,y, model=args.lambda_model, gamma=args.gamma, scale=args.scale),
        A, B, n_steps=int(args.int_steps)
    )
    eta_BC = integrate_scalar(
        lambda x,y: lam(x,y, model=args.lambda_model, gamma=args.gamma, scale=args.scale),
        B, C, n_steps=int(args.int_steps)
    )
    eta_CA = integrate_scalar(
        lambda x,y: lam(x,y, model=args.lambda_model, gamma=args.gamma, scale=args.scale),
        C, A, n_steps=int(args.int_steps)
    )

    # Edge maps: M_edge = R(theta_edge) * S(eta_edge)
    # det(M_edge)=1 (det R=1, det S=1).
    R_AB = rot(th_AB); R_BC = rot(th_BC); R_CA = rot(th_CA)
    S_AB = strain_det1(eta_AB, phi=float(args.strain_axis_phi))
    S_BC = strain_det1(eta_BC, phi=float(args.strain_axis_phi))
    S_CA = strain_det1(eta_CA, phi=float(args.strain_axis_phi))

    M_AB = mat_mul(R_AB, S_AB)
    M_BC = mat_mul(R_BC, S_BC)
    M_CA = mat_mul(R_CA, S_CA)

    n = int(args.n)
    step = float(args.step)
    diag = bool(args.include_diagonal)
    jit = float(args.jitter)

    def make_edge(M_edge: Mat2) -> Tuple[List[List[float]], List[List[float]]]:
        src: List[List[float]] = []
        dst: List[List[float]] = []
        for _ in range(n):
            v = quant_step(rng, step, diag)
            v_src = jitter(rng, v, jit)
            v_dst = jitter(rng, mat_vec(M_edge, v), jit)
            src.append([float(v_src[0]), float(v_src[1])])
            dst.append([float(v_dst[0]), float(v_dst[1])])
        return src, dst

    AB_A, AB_B = make_edge(M_AB)
    BC_B, BC_C = make_edge(M_BC)
    CA_C, CA_A = make_edge(M_CA)

    # Predicted loop (angle is not meaningful with strain; still record)
    pred_loop_theta = float(th_AB + th_BC + th_CA)
    pred_loop_eta = float(eta_AB + eta_BC + eta_CA)

    out: Dict[str, object] = {
        "meta": {
            "name": "Kernel-derived overlaps (edge-integrated omega + lambda)",
            "seed": int(args.seed),
            "n_steps_per_edge": n,
            "step": step,
            "include_diagonal": diag,
            "jitter": float(jit),
            "patch_centers": {"A": list(A), "B": list(B), "C": list(C)},
            "scale": float(args.scale),
            "int_steps": int(args.int_steps),
            "omega": {"model": args.omega_model, "kappa": float(args.kappa)},
            "lambda": {"model": args.lambda_model, "gamma": float(args.gamma), "strain_axis_phi": float(args.strain_axis_phi)},
            "edge_angles_rad": {"A_to_B": th_AB, "B_to_C": th_BC, "C_to_A": th_CA},
            "edge_strain_eta": {"A_to_B": eta_AB, "B_to_C": eta_BC, "C_to_A": eta_CA},
            "pred_loop_theta_sum_rad": pred_loop_theta,
            "pred_loop_eta_sum": pred_loop_eta,
            "note": (
                "Edge maps use M_edge = R(theta_edge) S(eta_edge) with det(S)=1. "
                "theta_edge is omega-integrated along the edge; eta_edge is lambda-integrated along the edge. "
                "This produces controlled nonmetricity while keeping area/scale neutral (det=1)."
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
    