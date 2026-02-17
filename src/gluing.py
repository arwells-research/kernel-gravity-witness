from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

from src.displacement import Disp
from src.unit_cell_stats import derive_unit_cell_from_steps

Vec2 = Tuple[float, float]


# -----------------------------
# Small linear algebra helpers (2D)
# -----------------------------

def _mat_mul(A: List[List[float]], B: List[List[float]]) -> List[List[float]]:
    return [
        [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
        [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
    ]


def _mat_inv2(M: List[List[float]]) -> List[List[float]]:
    det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    if abs(det) < 1e-18:
        raise ValueError("singular 2x2 matrix")
    inv = 1.0 / det
    return [
        [M[1][1] * inv, -M[0][1] * inv],
        [-M[1][0] * inv, M[0][0] * inv],
    ]


def _mat_norm_fro(M: List[List[float]]) -> float:
    return (M[0][0] * M[0][0] + M[0][1] * M[0][1] + M[1][0] * M[1][0] + M[1][1] * M[1][1]) ** 0.5


def _mat_sub(A: List[List[float]], B: List[List[float]]) -> List[List[float]]:
    return [[A[0][0] - B[0][0], A[0][1] - B[0][1]], [A[1][0] - B[1][0], A[1][1] - B[1][1]]]


def _mat_add(A: List[List[float]], B: List[List[float]]) -> List[List[float]]:
    return [[A[0][0] + B[0][0], A[0][1] + B[0][1]], [A[1][0] + B[1][0], A[1][1] + B[1][1]]]


def _mat_scale(A: List[List[float]], s: float) -> List[List[float]]:
    return [[A[0][0] * s, A[0][1] * s], [A[1][0] * s, A[1][1] * s]]


def _mat_T(A: List[List[float]]) -> List[List[float]]:
    return [[A[0][0], A[1][0]], [A[0][1], A[1][1]]]


def _I2() -> List[List[float]]:
    return [[1.0, 0.0], [0.0, 1.0]]


def _det2(M: List[List[float]]) -> float:
    return float(M[0][0] * M[1][1] - M[0][1] * M[1][0])


def _trace2(M: List[List[float]]) -> float:
    return float(M[0][0] + M[1][1])


# -----------------------------
# Metric-compatibility (LSQ) diagnostic
# -----------------------------

def _sym_vec(G: List[List[float]]) -> List[float]:
    """vec_s([[g11,g12],[g12,g22]]) -> [g11,g12,g22]"""
    return [float(G[0][0]), float(G[0][1]), float(G[1][1])]


def _sym_mat(v: List[float]) -> List[List[float]]:
    """[g11,g12,g22] -> [[g11,g12],[g12,g22]]"""
    return [[float(v[0]), float(v[1])], [float(v[1]), float(v[2])]]


def _mat_sym(A: List[List[float]]) -> List[List[float]]:
    return _mat_scale(_mat_add(A, _mat_T(A)), 0.5)


def _eig2_sym(G: List[List[float]]) -> Tuple[float, float, List[List[float]]]:
    """
    Eigen-decomposition of 2x2 symmetric matrix G:
      returns (lam1, lam2, Q) where Q orthonormal and Q^T G Q = diag(lam1, lam2)
    """
    import math
    a = float(G[0][0]); b = float(G[0][1]); c = float(G[1][1])
    tr = a + c
    det = a * c - b * b
    disc = max(0.0, tr * tr - 4.0 * det)
    s = math.sqrt(disc)
    lam1 = 0.5 * (tr + s)
    lam2 = 0.5 * (tr - s)

    # eigenvector for lam1
    if abs(b) > 1e-18 or abs(a - lam1) > 1e-18:
        vx = b
        vy = lam1 - a
        n = math.hypot(vx, vy)
        if n < 1e-18:
            vx, vy = 1.0, 0.0
        else:
            vx /= n; vy /= n
    else:
        vx, vy = 1.0, 0.0

    # orthonormal Q = [v, v_perp]
    Q = [[vx, -vy], [vy, vx]]
    return float(lam1), float(lam2), Q


def _spd_project_and_normalize(
    G: List[List[float]],
    *,
    eps_eig: float = 1e-12,
    normalize: str = "trace",
) -> List[List[float]]:
    """
    Project symmetric G to SPD by clamping eigenvalues, then normalize.
    normalize:
      - "trace": trace(G)=2
      - "det": det(G)=1
    """
    import math
    Gs = _mat_sym(G)
    lam1, lam2, Q = _eig2_sym(Gs)
    lam1c = max(float(lam1), float(eps_eig))
    lam2c = max(float(lam2), float(eps_eig))

    # reconstruct: G = Q diag(lam1c, lam2c) Q^T
    D = [[lam1c, 0.0], [0.0, lam2c]]
    QT = _mat_T(Q)
    Gp = _mat_mul(Q, _mat_mul(D, QT))

    if normalize == "trace":
        tr = _trace2(Gp)
        if abs(tr) < 1e-18:
            return [[1.0, 0.0], [0.0, 1.0]]
        return _mat_scale(Gp, 2.0 / tr)

    if normalize == "det":
        det = _det2(Gp)
        if det <= 0.0:
            return [[1.0, 0.0], [0.0, 1.0]]
        s = math.sqrt(det)
        return _mat_scale(Gp, 1.0 / s)

    raise ValueError(f"unknown normalize={normalize!r}")


def _A_for_edge(M: List[List[float]]) -> List[List[float]]:
    """
    Build 4x3 linear operator A such that:
      vec(M^T G M - G) = A * vec_s(G)
    where vec is full 2x2 stacking in order [00,01,10,11]
    and vec_s(G) = [g11,g12,g22] for symmetric G.
    """
    m00, m01 = float(M[0][0]), float(M[0][1])
    m10, m11 = float(M[1][0]), float(M[1][1])

    # For symmetric G = [[g11,g12],[g12,g22]]:
    # Compute H = M^T G M entrywise as linear form in (g11,g12,g22).
    # H00 = g11*m00^2 + 2*g12*m00*m10 + g22*m10^2
    # H01 = g11*m00*m01 + g12*(m00*m11 + m10*m01) + g22*m10*m11
    # H10 = g11*m01*m00 + g12*(m01*m10 + m11*m00) + g22*m11*m10  (same as H01)
    # H11 = g11*m01^2 + 2*g12*m01*m11 + g22*m11^2
    #
    # Residual R = H - G:
    # R00 = H00 - g11
    # R01 = H01 - g12
    # R10 = H10 - g12
    # R11 = H11 - g22
    #
    # So each Rij gives a row of A multiplying [g11,g12,g22].
    A = [
        [m00*m00 - 1.0, 2.0*m00*m10,        m10*m10],        # R00
        [m00*m01,       (m00*m11 + m10*m01) - 1.0, m10*m11],  # R01
        [m01*m00,       (m01*m10 + m11*m00) - 1.0, m11*m10],  # R10
        [m01*m01,       2.0*m01*m11,        m11*m11 - 1.0],   # R11
    ]
    return A


def _stack_rows(rows: List[List[float]]) -> List[List[float]]:
    return [list(r) for r in rows]


def _matT_mat(A: List[List[float]]) -> List[List[float]]:
    """Return A^T A for A (n x 3)."""
    AtA = [[0.0, 0.0, 0.0] for _ in range(3)]
    for r in A:
        for i in range(3):
            for j in range(3):
                AtA[i][j] += float(r[i]) * float(r[j])
    return AtA


def _eig3_sym_minvec(AtA: List[List[float]]) -> List[float]:
    """
    Smallest-eigenvector for symmetric 3x3 matrix via numpy if available,
    fallback to simple power-iteration on inverse-shift is overkill here.
    We use numpy if installed (it is acceptable for this project).
    """
    try:
        import numpy as np
        w, V = np.linalg.eigh(np.array(AtA, dtype=float))
        idx = int(np.argmin(w))
        v = V[:, idx].astype(float).tolist()
        return [float(v[0]), float(v[1]), float(v[2])]
    except Exception as e:
        # Minimal fallback: brute sample on circle is not robust; require numpy.
        raise RuntimeError("metric LSQ requires numpy for stable 3x3 eigensolve") from e


def fit_metric_tensor_least_squares(
    transitions: Dict[str, Dict[str, object]],
    *,
    normalize: str = "trace",
    eps_eig: float = 1e-12,
) -> Dict[str, object]:
    """
    Fit an SPD metric tensor G* minimizing:
      sum_e || M_e^T G M_e - G ||_F^2
    over symmetric positive definite G, up to scale.

    Returns a JSON-ready dict:
      {
        "G": [[..],[..]],
        "normalize": "trace"|"det",
        "global_residual_F": ...,
        "per_edge_residual_F": {...},
        "note": ...
      }

    This is a parallel diagnostic only (no effect on holonomy regime classification).
    """
    # Extract edge matrices
    Ms: Dict[str, List[List[float]]] = {}
    for edge, blk in transitions.items():
        M = blk.get("M", None)
        if M is None:
            continue
        Ms[str(edge)] = [
            [float(M[0][0]), float(M[0][1])],
            [float(M[1][0]), float(M[1][1])],
        ]

    if not Ms:
        return {
            "enabled": False,
            "note": "No transitions provided; metric fit skipped.",
        }

    # Build stacked linear system A g ≈ 0
    rows: List[List[float]] = []
    per_edge_rows: Dict[str, List[List[float]]] = {}
    for edge, M in Ms.items():
        Ae = _A_for_edge(M)  # 4x3
        per_edge_rows[edge] = Ae
        rows.extend(Ae)

    A = _stack_rows(rows)          # (4E) x 3
    AtA = _matT_mat(A)             # 3 x 3

    # Smallest eigenvector of A^T A gives minimizer of ||A g|| with ||g||=1
    g = _eig3_sym_minvec(AtA)      # 3-vector

    # Construct, project SPD, normalize
    G0 = _sym_mat(g)
    Gs = _spd_project_and_normalize(G0, eps_eig=eps_eig, normalize=normalize)

    # Interpret G*: eigenvalues + principal-axis angle
    lam1, lam2, Q = _eig2_sym(Gs)
    # Q[:,0] is the eigenvector for lam1
    import math
    axis_angle = float(math.atan2(Q[1][0], Q[0][0]))

    eigs = [float(lam1), float(lam2)]
    eigs.sort(reverse=True)

    anis = None
    if len(eigs) == 2 and abs(float(eigs[1])) > 0.0:
        anis = float(eigs[0]) / float(eigs[1])

    # Residuals
    def _residual_F(M: List[List[float]], G: List[List[float]]) -> float:
        MT = _mat_T(M)
        H = _mat_mul(MT, _mat_mul(G, M))
        R = _mat_sub(H, G)
        return float(_mat_norm_fro(R))

    per_edge_res: Dict[str, float] = {}
    vals: List[float] = []
    for edge, M in Ms.items():
        r = _residual_F(M, Gs)
        per_edge_res[edge] = float(r)
        vals.append(float(r))

    # Global residual: Frobenius over stacked residuals
    global_res = float((sum(v*v for v in vals)) ** 0.5)

    return {
        "enabled": True,
        "G": [[float(Gs[0][0]), float(Gs[0][1])], [float(Gs[1][0]), float(Gs[1][1])]],
        "eigs": eigs,
        "anisotropy_ratio": anis,
        "axis_angle_rad": float(axis_angle),
        "normalize": str(normalize),
        "eps_eig": float(eps_eig),
        "global_residual_F": float(global_res),
        "per_edge_residual_F": per_edge_res,
        "note": (
            "Least-squares SPD metric fit minimizing sum_e ||M_e^T G M_e - G||_F^2 "
            "over symmetric G up to scale; projected to SPD by eigenvalue clamp and normalized."
        ),
    }

# -----------------------------
# Loop invariant / polar tools
# -----------------------------

def loop_invariants(M: List[List[float]]) -> Dict[str, object]:
    import math

    MT = _mat_T(M)
    sym = _mat_scale(_mat_add(M, MT), 0.5)
    skew = _mat_scale(_mat_sub(M, MT), 0.5)

    sym_minus_I = _mat_sub(sym, _I2())

    det = _det2(M)
    tr = _trace2(M)

    if det == 0.0:
        log_abs_det = float("inf")
    else:
        log_abs_det = float(math.log(abs(det)))

    return {
        "det_M_loop": float(det),
        "trace_M_loop": float(tr),
        "sym_norm_F": float(_mat_norm_fro(sym_minus_I)),
        "skew_norm_F": float(_mat_norm_fro(skew)),
        "scale_log_abs_det": float(log_abs_det),
        "note": (
            "sym_norm_F measures symmetric deviation from identity; "
            "skew_norm_F measures antisymmetric part magnitude; "
            "det_M_loop captures signed area/scale distortion."
        ),
    }


def _sqrt_spd_2x2(A: List[List[float]]) -> List[List[float]]:
    """
    Closed-form principal square root for 2x2 SPD matrix A.

    For SPD A:
      sqrt(A) = (A + s I) / t
    where:
      s = sqrt(det(A))
      t = sqrt(trace(A) + 2 s)
    """
    import math
    detA = _det2(A)
    if detA <= 0:
        raise ValueError("sqrt_spd_2x2 requires det(A) > 0 (SPD)")
    s = math.sqrt(detA)
    tr = _trace2(A)
    t = math.sqrt(max(0.0, tr + 2.0 * s))
    if t < 1e-18:
        raise ValueError("sqrt_spd_2x2 ill-conditioned: t too small")
    num = _mat_add(A, _mat_scale(_I2(), s))
    return _mat_scale(num, 1.0 / t)


def _invsqrt_spd_2x2(A: List[List[float]]) -> List[List[float]]:
    S = _sqrt_spd_2x2(A)
    return _mat_inv2(S)


def polar_factors(M: List[List[float]]) -> Tuple[List[List[float]], List[List[float]]]:
    """
    Return (R, S) such that M = R S (polar decomposition),
    with S = sqrt(M^T M), R = M (M^T M)^(-1/2).
    """
    MT = _mat_T(M)
    A = _mat_mul(MT, M)          # SPD if M nonsingular
    invsqrtA = _invsqrt_spd_2x2(A)
    R = _mat_mul(M, invsqrtA)
    S = _sqrt_spd_2x2(A)
    return R, S


def loop_polar(M: List[List[float]]) -> Dict[str, object]:
    import math

    R, S = polar_factors(M)

    rot_angle = float(math.atan2(R[1][0], R[0][0]))

    rot_resid = float(_mat_norm_fro(_mat_sub(R, _I2())))
    strain_resid = float(_mat_norm_fro(_mat_sub(S, _I2())))
    recon_err = float(_mat_norm_fro(_mat_sub(M, _mat_mul(R, S))))

    return {
        "R": [[float(R[0][0]), float(R[0][1])], [float(R[1][0]), float(R[1][1])]],
        "S": [[float(S[0][0]), float(S[0][1])], [float(S[1][0]), float(S[1][1])]],
        "rot_angle_rad": float(rot_angle),
        "rot_residual_norm_F": float(rot_resid),
        "strain_norm_F": float(strain_resid),
        "reconstruction_error_F": float(recon_err),
        "note": "Polar decomposition M = R S with S = sqrt(M^T M), R = M (M^T M)^(-1/2).",
    }


def rot_only_loop_witness(
    M_ab: List[List[float]],
    M_bc: List[List[float]],
    M_ca: List[List[float]],
) -> Dict[str, object]:
    """
    Rotation-only loop witness:
      - take polar rotation factor R_edge for each edge map M_edge
      - compose R_loop = R_ca R_bc R_ab
      - report ||R_loop - I||_F and angle(R_loop)
    """
    import math

    R_ab, _ = polar_factors(M_ab)
    R_bc, _ = polar_factors(M_bc)
    R_ca, _ = polar_factors(M_ca)

    R_loop = _mat_mul(R_ca, _mat_mul(R_bc, R_ab))
    obs = float(_mat_norm_fro(_mat_sub(R_loop, _I2())))
    ang = float(math.atan2(R_loop[1][0], R_loop[0][0]))

    return {
        "R_edges": {
            "A_to_B": [[float(R_ab[0][0]), float(R_ab[0][1])], [float(R_ab[1][0]), float(R_ab[1][1])]],
            "B_to_C": [[float(R_bc[0][0]), float(R_bc[0][1])], [float(R_bc[1][0]), float(R_bc[1][1])]],
            "C_to_A": [[float(R_ca[0][0]), float(R_ca[0][1])], [float(R_ca[1][0]), float(R_ca[1][1])]],
        },
        "R_loop": [[float(R_loop[0][0]), float(R_loop[0][1])], [float(R_loop[1][0]), float(R_loop[1][1])]],
        "rot_only_obstruction_norm": float(obs),
        "rot_only_angle_rad": float(ang),
        "note": "Rotation-only loop witness from polar rotation factors per edge.",
    }


def edge_polar_block(M: List[List[float]]) -> Dict[str, object]:
    """
    Per-edge polar decomposition block:
      M = R S
    and basic scalar magnitudes.
    """
    import math
    R, S = polar_factors(M)
    rot_angle = float(math.atan2(R[1][0], R[0][0]))
    rot_resid = float(_mat_norm_fro(_mat_sub(R, _I2())))
    strain_resid = float(_mat_norm_fro(_mat_sub(S, _I2())))
    recon_err = float(_mat_norm_fro(_mat_sub(M, _mat_mul(R, S))))
    return {
        "R": [[float(R[0][0]), float(R[0][1])], [float(R[1][0]), float(R[1][1])]],
        "S": [[float(S[0][0]), float(S[0][1])], [float(S[1][0]), float(S[1][1])]],
        "rot_angle_rad": float(rot_angle),
        "rot_residual_norm_F": float(rot_resid),
        "strain_norm_F": float(strain_resid),
        "reconstruction_error_F": float(recon_err),
        "note": "Per-edge polar decomposition M = R S.",
    }


def edge_strain_summary(edges_polar: Dict[str, Dict[str, object]]) -> Dict[str, object]:
    """
    Summarize per-edge strain/rotation magnitudes.
    """
    strain_norms: Dict[str, float] = {}
    rot_norms: Dict[str, float] = {}

    for k, blk in edges_polar.items():
        strain_norms[k] = float(blk.get("strain_norm_F", float("nan")))
        rot_norms[k] = float(blk.get("rot_residual_norm_F", float("nan")))

    strain_vals = [v for v in strain_norms.values() if v == v]
    rot_vals = [v for v in rot_norms.values() if v == v]

    def _mean(xs: List[float]) -> float:
        return float(sum(xs) / len(xs)) if xs else float("nan")

    def _max(xs: List[float]) -> float:
        return float(max(xs)) if xs else float("nan")

    return {
        "strain_norms": strain_norms,
        "rot_norms": rot_norms,
        "strain_mean": _mean(strain_vals),
        "strain_max": _max(strain_vals),
        "rot_mean": _mean(rot_vals),
        "rot_max": _max(rot_vals),
        "note": "Edge-wise polar strain/rotation magnitudes; purely diagnostic.",
    }


# -----------------------------
# Vector helpers
# -----------------------------

def _dot(u: Vec2, v: Vec2) -> float:
    return float(u[0]) * float(v[0]) + float(u[1]) * float(v[1])


def _norm(u: Vec2) -> float:
    return (_dot(u, u)) ** 0.5


def _angle(u: Vec2, v: Vec2) -> float:
    import math
    nu = _norm(u)
    nv = _norm(v)
    if nu < 1e-18 or nv < 1e-18:
        return float("nan")
    c = _dot(u, v) / (nu * nv)
    c = max(-1.0, min(1.0, c))
    return float(math.acos(c))


# -----------------------------
# Data structures
# -----------------------------

@dataclass(frozen=True)
class PatchUnit:
    patch_id: str
    a: Vec2
    b: Vec2
    area: float


@dataclass(frozen=True)
class Transition:
    src: str
    dst: str
    M: List[List[float]]  # 2x2 map from src coords to dst coords
    method: str          # "ols_overlap"


@dataclass(frozen=True)
class GlueObstruction:
    T_ab: Transition
    T_bc: Transition
    T_ca: Transition
    loop_M: List[List[float]]
    loop_obstruction_norm: float
    meta: Dict[str, object]


@dataclass(frozen=True)
class BootstrapSummary:
    n: int
    seed: int
    method: str
    mean: float
    std: float
    p05: float
    p50: float
    p95: float


# -----------------------------
# Unit inference
# -----------------------------

def infer_patch_unit(
    patch_id: str,
    steps: Sequence[Disp],
    *,
    tol_step: float = 1e-9,
    min_support: int = 2,
) -> PatchUnit:
    unit = derive_unit_cell_from_steps(list(steps), tol_step=tol_step, min_support=min_support)
    return PatchUnit(patch_id=patch_id, a=unit.a, b=unit.b, area=float(unit.area))


def _apply_basis_gauge(a: Vec2, b: Vec2, gauge: str) -> Tuple[Vec2, Vec2]:
    ax, ay = float(a[0]), float(a[1])
    bx, by = float(b[0]), float(b[1])

    if gauge.startswith("swap"):
        ax, ay, bx, by = bx, by, ax, ay

    if "flip_ab" in gauge:
        ax, ay = -ax, -ay
        bx, by = -bx, -by
    else:
        if "flip_a" in gauge:
            ax, ay = -ax, -ay
        if "flip_b" in gauge:
            bx, by = -bx, -by

    return (ax, ay), (bx, by)


def unit_instability_from_splits(
    patch_id: str,
    *,
    steps_edge1: Sequence[Disp],
    steps_edge2: Sequence[Disp],
    tol_step: float = 1e-9,
    min_support: int = 2,
    edge1_label: str = "edge1",
    edge2_label: str = "edge2",
) -> Dict[str, object]:
    u1 = infer_patch_unit(f"{patch_id}:{edge1_label}", steps_edge1, tol_step=tol_step, min_support=min_support)
    u2 = infer_patch_unit(f"{patch_id}:{edge2_label}", steps_edge2, tol_step=tol_step, min_support=min_support)

    a1, b1, A1 = (u1.a, u1.b, float(u1.area))
    a2, b2, A2 = (u2.a, u2.b, float(u2.area))

    amin = min(A1, A2)
    amax = max(A1, A2)
    area_ratio = float("inf") if amin <= 0 else float(amax / amin)

    ang_a_raw = float(_angle(a1, a2))
    ang_b_raw = float(_angle(b1, b2))

    gauges = [
        "id", "flip_a", "flip_b", "flip_ab",
        "swap", "swap+flip_a", "swap+flip_b", "swap+flip_ab"
    ]

    best = {
        "gauge": "id",
        "ang_a": ang_a_raw,
        "ang_b": ang_b_raw,
        "score": ang_a_raw + ang_b_raw,
    }

    for g in gauges:
        ga2, gb2 = _apply_basis_gauge(a2, b2, g)
        aa = float(_angle(a1, ga2))
        bb = float(_angle(b1, gb2))
        score = aa + bb
        if score < best["score"]:
            best = {"gauge": g, "ang_a": aa, "ang_b": bb, "score": score}

    return {
        "patch": patch_id,
        "edge1": edge1_label,
        "edge2": edge2_label,
        "area_edge1": A1,
        "area_edge2": A2,
        "area_ratio": float(area_ratio),
        "a_edge1": [float(a1[0]), float(a1[1])],
        "b_edge1": [float(b1[0]), float(b1[1])],
        "a_edge2": [float(a2[0]), float(a2[1])],
        "b_edge2": [float(b2[0]), float(b2[1])],
        "angle_a_rad": ang_a_raw,
        "angle_b_rad": ang_b_raw,
        "best_gauge": str(best["gauge"]),
        "angle_a_rad_min_gauge": float(best["ang_a"]),
        "angle_b_rad_min_gauge": float(best["ang_b"]),
        "basis_mismatch_min_gauge": float(best["score"]),
        "note": (
            "Unit inference performed separately on two incident-edge step ensembles. "
            "Raw angles include discrete lattice-basis gauge ambiguity (sign flips, swaps). "
            "Min-gauge fields report the best alignment under 8 discrete basis gauges."
        ),
    }


# -----------------------------
# Transition estimation (OLS on paired edge overlaps)
# -----------------------------

def _ols_fit_M_from_pairs(src_steps: Sequence[Disp], dst_steps: Sequence[Disp]) -> List[List[float]]:
    if len(src_steps) != len(dst_steps):
        raise ValueError("paired OLS requires equal-length src/dst step lists")
    n = len(src_steps)
    if n < 2:
        raise ValueError("need at least 2 paired steps for OLS")

    XXT = [[0.0, 0.0], [0.0, 0.0]]
    YXT = [[0.0, 0.0], [0.0, 0.0]]

    for xs, ys in zip(src_steps, dst_steps):
        x0, x1 = float(xs.dx[0]), float(xs.dx[1])
        y0, y1 = float(ys.dx[0]), float(ys.dx[1])

        XXT[0][0] += x0 * x0
        XXT[0][1] += x0 * x1
        XXT[1][0] += x1 * x0
        XXT[1][1] += x1 * x1

        YXT[0][0] += y0 * x0
        YXT[0][1] += y0 * x1
        YXT[1][0] += y1 * x0
        YXT[1][1] += y1 * x1

    return _mat_mul(YXT, _mat_inv2(XXT))


def estimate_transition_ols(src_id: str, dst_id: str, src_steps: Sequence[Disp], dst_steps: Sequence[Disp]) -> Transition:
    M = _ols_fit_M_from_pairs(src_steps, dst_steps)
    return Transition(src=src_id, dst=dst_id, M=M, method="ols_overlap")


# -----------------------------
# Loop obstruction from edge overlaps
# -----------------------------

def loop_obstruction_from_edges(
    *,
    AB: Dict[str, Sequence[Disp]],
    BC: Dict[str, Sequence[Disp]],
    CA: Dict[str, Sequence[Disp]],
) -> GlueObstruction:
    for edge, req in [("AB", ("A", "B")), ("BC", ("B", "C")), ("CA", ("C", "A"))]:
        d = {"AB": AB, "BC": BC, "CA": CA}[edge]
        if not all(k in d for k in req):
            raise ValueError(f"{edge} must contain keys {req}")

    T_ab = estimate_transition_ols("A", "B", AB["A"], AB["B"])
    T_bc = estimate_transition_ols("B", "C", BC["B"], BC["C"])
    T_ca = estimate_transition_ols("C", "A", CA["C"], CA["A"])

    M_loop = _mat_mul(T_ca.M, _mat_mul(T_bc.M, T_ab.M))
    M_diff = _mat_sub(M_loop, _I2())

    meta = {
        "transition_methods": {"A_to_B": T_ab.method, "B_to_C": T_bc.method, "C_to_A": T_ca.method},
        "note": "Edge-specific overlaps; loop closure is not guaranteed even for linear maps.",
    }

    return GlueObstruction(
        T_ab=T_ab,
        T_bc=T_bc,
        T_ca=T_ca,
        loop_M=M_loop,
        loop_obstruction_norm=float(_mat_norm_fro(M_diff)),
        meta=meta,
    )


# -----------------------------
# Bootstrap (paired within each edge independently)
# -----------------------------

def _bootstrap_pct(vals_sorted: List[float], p: float) -> float:
    k = int(round(p * (len(vals_sorted) - 1)))
    k = max(0, min(k, len(vals_sorted) - 1))
    return float(vals_sorted[k])


def bootstrap_loop_obstruction_edges(
    *,
    AB: Dict[str, Sequence[Disp]],
    BC: Dict[str, Sequence[Disp]],
    CA: Dict[str, Sequence[Disp]],
    n_boot: int,
    seed: int,
) -> BootstrapSummary:
    if n_boot <= 0:
        raise ValueError("n_boot must be > 0")

    n_ab = len(AB["A"])
    n_bc = len(BC["B"])
    n_ca = len(CA["C"])
    if len(AB["B"]) != n_ab:
        raise ValueError("AB paired lengths differ")
    if len(BC["C"]) != n_bc:
        raise ValueError("BC paired lengths differ")
    if len(CA["A"]) != n_ca:
        raise ValueError("CA paired lengths differ")
    if min(n_ab, n_bc, n_ca) < 2:
        raise ValueError("each edge needs at least 2 paired steps for bootstrap")

    import random
    rng = random.Random(seed)

    vals: List[float] = []
    for _ in range(n_boot):
        idx_ab = [rng.randrange(0, n_ab) for _ in range(n_ab)]
        idx_bc = [rng.randrange(0, n_bc) for _ in range(n_bc)]
        idx_ca = [rng.randrange(0, n_ca) for _ in range(n_ca)]

        ABs = {"A": [AB["A"][i] for i in idx_ab], "B": [AB["B"][i] for i in idx_ab]}
        BCs = {"B": [BC["B"][i] for i in idx_bc], "C": [BC["C"][i] for i in idx_bc]}
        CAs = {"C": [CA["C"][i] for i in idx_ca], "A": [CA["A"][i] for i in idx_ca]}

        obs = loop_obstruction_from_edges(AB=ABs, BC=BCs, CA=CAs)
        vals.append(float(obs.loop_obstruction_norm))

    vals_sorted = sorted(vals)
    mean = sum(vals) / len(vals)
    var = sum((v - mean) ** 2 for v in vals) / max(1, (len(vals) - 1))
    std = var ** 0.5

    return BootstrapSummary(
        n=int(n_boot),
        seed=int(seed),
        method="edge_paired_bootstrap",
        mean=float(mean),
        std=float(std),
        p05=_bootstrap_pct(vals_sorted, 0.05),
        p50=_bootstrap_pct(vals_sorted, 0.50),
        p95=_bootstrap_pct(vals_sorted, 0.95),
    )
