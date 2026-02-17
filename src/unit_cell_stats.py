from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

from src.displacement import Disp

Vec2 = Tuple[float, float]


def _norm(v: Vec2) -> float:
    return (v[0] * v[0] + v[1] * v[1]) ** 0.5


def _cross(a: Vec2, b: Vec2) -> float:
    return a[0] * b[1] - a[1] * b[0]


def _dot(a: Vec2, b: Vec2) -> float:
    return a[0] * b[0] + a[1] * b[1]


def _sub(a: Vec2, b: Vec2) -> Vec2:
    return (a[0] - b[0], a[1] - b[1])


def _close(a: Vec2, b: Vec2, tol: float) -> bool:
    return _norm(_sub(a, b)) <= tol


@dataclass(frozen=True)
class UnitCell:
    """
    Minimal unit-cell structure required by kernel_v1:
    - basis vectors a, b
    - area = |cross(a,b)|
    """
    a: Vec2
    b: Vec2
    area: float
    meta: Dict[str, object]


def derive_unit_cell_from_steps(
    steps: List[Disp],
    *,
    tol_step: float = 1e-9,
    min_support: int = 2,
) -> UnitCell:
    """
    Minimal, deterministic inference of a unit cell basis from observed step vectors.

    Strategy:
      1) Cluster steps by tol_step
      2) Take most frequent representative as candidate a
      3) Take next most frequent representative that is not collinear with a as b
      4) area = |cross(a,b)|

    This is intentionally simple: it is a *Σ₂ operational unit inference*, not a physics model.
    """
    if not steps:
        raise ValueError("no steps provided")

    # cluster
    reps: List[Vec2] = []
    counts: List[int] = []

    for d in steps:
        v = (float(d.dx[0]), float(d.dx[1]))
        placed = False
        for i, r in enumerate(reps):
            if _close(v, r, tol_step):
                counts[i] += 1
                placed = True
                break
        if not placed:
            reps.append(v)
            counts.append(1)

    # filter by support
    items = [(c, v) for c, v in zip(counts, reps) if c >= min_support]
    if len(items) < 2:
        raise ValueError(f"insufficient supported step clusters (need >=2, got {len(items)})")

    items.sort(key=lambda t: (-t[0], _norm(t[1]), t[1][0], t[1][1]))
    a = items[0][1]

    # pick b not collinear with a
    b = None
    for _, v in items[1:]:
        if abs(_cross(a, v)) > 1e-15:
            b = v
            break
    if b is None:
        raise ValueError("could not find a non-collinear second basis vector")

    area = abs(_cross(a, b))
    if area <= 0.0:
        raise ValueError("degenerate unit cell (area=0)")

    return UnitCell(
        a=a,
        b=b,
        area=float(area),
        meta={"clusters": len(items), "tol_step": tol_step, "min_support": min_support},
    )
    