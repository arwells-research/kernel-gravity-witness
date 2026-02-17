from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, List, Sequence, Tuple

Point2 = Tuple[float, float]


@dataclass(frozen=True)
class Disp:
    dx: Tuple[float, float]


def path_points(path: Sequence[Disp], *, x0: Point2 = (0.0, 0.0)) -> List[Point2]:
    x, y = float(x0[0]), float(x0[1])
    pts: List[Point2] = [(x, y)]
    for d in path:
        x += float(d.dx[0])
        y += float(d.dx[1])
        pts.append((x, y))
    return pts


def steps_from_points(pts: Sequence[Point2]) -> List[Disp]:
    if len(pts) < 2:
        return []
    out: List[Disp] = []
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
        out.append(Disp((float(x1 - x0), float(y1 - y0))))
    return out
