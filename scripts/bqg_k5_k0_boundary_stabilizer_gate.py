#!/usr/bin/env python3
"""Finite K5 boundary-stabilizer diagnostic for the fixed K=0 environment.

This tests the induced relabeling of the four local legs at every leaf vertex
under the S4 graph-automorphism subgroup fixing vertex 0. It deliberately
isolates the recoupling-label tensor product from edge-orientation duality
phases and from the full Hamiltonian. It is a diagnostic, not a physical
operator-covariance proof.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math

import numpy as np


VERTICES = tuple(range(5))
LEAVES = (1, 2, 3, 4)


def neighbors(v: int) -> tuple[int, ...]:
    return tuple(w for w in VERTICES if w != v)


def singlet_tensor(spin2: int) -> np.ndarray:
    """Normalized SU(2) singlet on two equal-spin legs (doubled-spin input)."""
    if spin2 < 0 or not isinstance(spin2, int):
        raise ValueError("spin2 must be a nonnegative integer")
    m2 = tuple(range(spin2, -spin2 - 1, -2))
    d = spin2 + 1
    eps = np.zeros((d, d), dtype=np.complex128)
    for i, m in enumerate(m2):
        eps[i, m2.index(-m)] = (-1) ** ((spin2 - m) // 2)
    return eps / math.sqrt(d)


def k0_pair_pair_state(spin2: int) -> np.ndarray:
    """K=0 pair-coupled four-leg tensor in the canonical neighbor order."""
    singlet = singlet_tensor(spin2)
    return np.einsum("ab,cd->abcd", singlet, singlet)


def induced_leg_permutation(v: int, g: dict[int, int]) -> tuple[int, ...]:
    """Old-axis index supplying each axis in the target canonical leg order."""
    inverse = {image: source for source, image in g.items()}
    old_order = neighbors(v)
    target_order = neighbors(g[v])
    return tuple(old_order.index(inverse[target]) for target in target_order)


def evaluate(spin2: int) -> dict:
    state = k0_pair_pair_state(spin2)
    records = []
    for image_tuple in itertools.permutations(LEAVES):
        g = {0: 0, **{v: image_tuple[v - 1] for v in LEAVES}}
        local = []
        for v in LEAVES:
            axes = induced_leg_permutation(v, g)
            transformed = np.transpose(state, axes=axes)
            overlap = np.vdot(state, transformed)
            local.append({
                "vertex": v,
                "image_vertex": g[v],
                "axes": list(axes),
                "overlap_real": float(overlap.real),
                "overlap_imag": float(overlap.imag),
                "overlap_abs": float(abs(overlap)),
            })
        total = complex(np.prod([
            complex(x["overlap_real"], x["overlap_imag"]) for x in local
        ]))
        records.append({
            "permutation": list(image_tuple),
            "local": local,
            "environment_overlap_real": float(total.real),
            "environment_overlap_imag": float(total.imag),
            "environment_overlap_abs": float(abs(total)),
        })

    stabilizer = [
        row for row in records
        if abs(row["environment_overlap_abs"] - 1.0) < 1e-10
    ]
    return {
        "status": "finite recoupling-pattern stabilizer diagnostic",
        "spin2": spin2,
        "spin": spin2 / 2,
        "group": "S4 fixing K5 vertex 0",
        "tested_elements": len(records),
        "stabilizer_order": len(stabilizer),
        "stabilizer": [row["permutation"] for row in stabilizer],
        "distinct_environment_overlap_abs": sorted({
            round(row["environment_overlap_abs"], 12) for row in records
        }),
        "records": records,
        "scope_note": (
            "Tests only the product of local K=0 pair-pair recoupling tensors "
            "under induced leg permutations. Does not include edge-orientation "
            "duality phases, a full spin-network contraction, boundary dynamics, "
            "or Hamiltonian/master-operator covariance."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--spin2", type=int, default=4,
                        help="doubled spin; default 4 means j=2")
    parser.add_argument("--output")
    args = parser.parse_args()
    result = evaluate(args.spin2)
    payload = json.dumps(result, indent=2, sort_keys=True)
    print(payload)
    if args.output:
        with open(args.output, "w", encoding="utf-8") as stream:
            stream.write(payload + "\n")
    if args.spin2 == 4:
        assert result["tested_elements"] == 24
        assert result["stabilizer_order"] == 2
        assert result["stabilizer"] == [[1, 2, 3, 4], [1, 2, 4, 3]]
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
