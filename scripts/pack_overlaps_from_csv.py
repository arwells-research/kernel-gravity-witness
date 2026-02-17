#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import os
from typing import List, Tuple


def read_steps_csv(path: str) -> List[Tuple[float, float]]:
    """
    Read steps from a CSV with header containing dx,dy (case-insensitive).
    Accepts extra columns; ignores them.
    """
    with open(path, "r", encoding="utf-8") as f:
        r = csv.DictReader(f)
        if r.fieldnames is None:
            raise ValueError(f"{path}: missing header row")

        # normalize header keys
        fields = {name.lower(): name for name in r.fieldnames}
        if "dx" not in fields or "dy" not in fields:
            raise ValueError(f"{path}: CSV must contain columns dx,dy (got {r.fieldnames})")

        kx = fields["dx"]
        ky = fields["dy"]

        out: List[Tuple[float, float]] = []
        for row in r:
            out.append((float(row[kx]), float(row[ky])))
        return out


def ensure_same_len(a: List[Tuple[float, float]], b: List[Tuple[float, float]], name: str) -> None:
    if len(a) != len(b):
        raise ValueError(f"{name}: paired lists must have same length (got {len(a)} vs {len(b)})")
    if len(a) < 2:
        raise ValueError(f"{name}: need at least 2 paired steps for OLS (got {len(a)})")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ab-a", required=True, help="CSV steps on AB overlap as seen in patch A (dx,dy)")
    ap.add_argument("--ab-b", required=True, help="CSV steps on AB overlap as seen in patch B (dx,dy)")
    ap.add_argument("--bc-b", required=True, help="CSV steps on BC overlap as seen in patch B (dx,dy)")
    ap.add_argument("--bc-c", required=True, help="CSV steps on BC overlap as seen in patch C (dx,dy)")
    ap.add_argument("--ca-c", required=True, help="CSV steps on CA overlap as seen in patch C (dx,dy)")
    ap.add_argument("--ca-a", required=True, help="CSV steps on CA overlap as seen in patch A (dx,dy)")
    ap.add_argument("--out", required=True, help="output JSON in checkpoint input format")
    ap.add_argument("--name", default="Kernel-derived overlaps (packed)", help="meta.name")
    args = ap.parse_args()

    AB_A = read_steps_csv(args.ab_a)
    AB_B = read_steps_csv(args.ab_b)
    BC_B = read_steps_csv(args.bc_b)
    BC_C = read_steps_csv(args.bc_c)
    CA_C = read_steps_csv(args.ca_c)
    CA_A = read_steps_csv(args.ca_a)

    ensure_same_len(AB_A, AB_B, "AB")
    ensure_same_len(BC_B, BC_C, "BC")
    ensure_same_len(CA_C, CA_A, "CA")

    out = {
        "meta": {
            "name": args.name,
            "note": (
                "Packed from CSV step ensembles. Each edge overlap is paired-by-index: "
                "AB(A,B), BC(B,C), CA(C,A)."
            ),
            "counts": {
                "AB": len(AB_A),
                "BC": len(BC_B),
                "CA": len(CA_C),
            },
        },
        "overlaps": {
            "AB": {
                "A": [[float(x), float(y)] for x, y in AB_A],
                "B": [[float(x), float(y)] for x, y in AB_B],
            },
            "BC": {
                "B": [[float(x), float(y)] for x, y in BC_B],
                "C": [[float(x), float(y)] for x, y in BC_C],
            },
            "CA": {
                "C": [[float(x), float(y)] for x, y in CA_C],
                "A": [[float(x), float(y)] for x, y in CA_A],
            },
        },
    }

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)


if __name__ == "__main__":
    main()
