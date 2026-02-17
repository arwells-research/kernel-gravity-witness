from __future__ import annotations

from dataclasses import dataclass
from typing import List, Sequence, Tuple

Point2 = Tuple[float, float]


def _poly_area(pts: Sequence[Point2]) -> float:
    """
    Signed polygon area (shoelace). Assumes pts is a closed loop with last point == first point
    or will treat as cyclic.
    """
    if len(pts) < 3:
        return 0.0
    s = 0.0
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        s += x0 * y1 - x1 * y0
    return 0.5 * s


def _close(p: Point2, q: Point2, tol: float) -> bool:
    dx = p[0] - q[0]
    dy = p[1] - q[1]
    return (dx * dx + dy * dy) ** 0.5 <= tol


def _commensurate(area: float, unit_area: float, tol_comm: float) -> bool:
    if unit_area <= 0.0:
        return False
    q = area / unit_area
    q_round = round(q)
    return abs(q - q_round) <= tol_comm


@dataclass(frozen=True)
class Subloop:
    i: int
    j: int
    area: float
    commensurate: bool


def find_subloops_2d_from_points(
    pts: Sequence[Point2],
    *,
    unit,
    tol_point: float = 1e-9,
    tol_comm: float = 1e-6,
    mode: str = "minimal",
) -> List[Subloop]:
    """
    Detect subloops by finding repeated points (within tol_point).
    For each (i<j) where pts[i] == pts[j], define subloop on point span [i..j].
    Compute area and commensurability.

    mode="minimal":
      - return only subloops that are minimal spans for each end j (earliest i)
      - this is a simple approximation of "minimal" loop extraction
    """
    n = len(pts)
    if n < 2:
        return []

    pairs: List[Tuple[int, int]] = []
    for j in range(1, n):
        for i in range(0, j):
            if _close(pts[i], pts[j], tol_point):
                pairs.append((i, j))

    if not pairs:
        return []

    if mode == "minimal":
        # for each j, keep smallest span (max i)
        by_j = {}
        for i, j in pairs:
            span = j - i
            cur = by_j.get(j, None)
            if cur is None:
                by_j[j] = (i, j, span)
            else:
                _, _, span0 = cur
                if span < span0:
                    by_j[j] = (i, j, span)
        pairs = [(i, j) for (i, j, _) in by_j.values()]

    out: List[Subloop] = []
    for i, j in pairs:
        loop_pts = list(pts[i:j + 1])
        # ensure explicit closure segment for area computation
        if not _close(loop_pts[0], loop_pts[-1], tol_point):
            loop_pts.append(loop_pts[0])
        area = _poly_area(loop_pts)
        comm = _commensurate(area, float(unit.area), tol_comm)
        out.append(Subloop(i=i, j=j, area=float(area), commensurate=bool(comm)))

    return out
