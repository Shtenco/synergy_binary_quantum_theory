#!/usr/bin/env python3
"""Finite product-local overlap diagnostic; not a contracted K5 boundary test.

This tests the induced relabeling of the four local legs at every leaf vertex
under the S4 graph-automorphism subgroup fixing vertex 0. It includes the
epsilon_j duality map whenever a canonical edge orientation flips, following
the local oriented-intertwiner convention. It remains a boundary-pattern
diagnostic, not a full spin-network or operator-covariance proof.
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


def apply_axis(tensor: np.ndarray, axis: int, matrix: np.ndarray) -> np.ndarray:
    moved = np.moveaxis(tensor, axis, 0)
    transformed = np.tensordot(matrix, moved, axes=(1, 0))
    return np.moveaxis(transformed, 0, axis)


def oriented_k0_tensor(v: int, state: np.ndarray,
                       epsilon: np.ndarray) -> np.ndarray:
    """Match PW.oriented_intertwiner: dualize legs whose neighbor index is < v."""
    result = state.copy()
    for axis, w in enumerate(neighbors(v)):
        if w < v:
            result = apply_axis(result, axis, epsilon)
    return result


def orientation_aware_overlap(v: int, g: dict[int, int],
                              state: np.ndarray,
                              epsilon: np.ndarray) -> complex:
    """Relabel legs and apply epsilon when a canonical edge orientation flips."""
    inverse = {image: source for source, image in g.items()}
    axes = induced_leg_permutation(v, g)
    transformed = np.transpose(oriented_k0_tensor(v, state, epsilon),
                               axes=axes)
    for target_axis, target_neighbor in enumerate(neighbors(g[v])):
        source_neighbor = inverse[target_neighbor]
        old_forward = v < source_neighbor
        new_forward = g[v] < target_neighbor
        if old_forward != new_forward:
            transformed = apply_axis(transformed, target_axis, epsilon)
    target = oriented_k0_tensor(g[v], state, epsilon)
    return complex(np.vdot(target, transformed))


def evaluate(spin2: int) -> dict:
    state = k0_pair_pair_state(spin2)
    epsilon = singlet_tensor(spin2) * math.sqrt(spin2 + 1)
    records = []
    for image_tuple in itertools.permutations(LEAVES):
        g = {0: 0, **{v: image_tuple[v - 1] for v in LEAVES}}
        local = []
        oriented_local = []
        for v in LEAVES:
            axes = induced_leg_permutation(v, g)
            transformed = np.transpose(state, axes=axes)
            overlap = np.vdot(state, transformed)
            oriented_overlap = orientation_aware_overlap(v, g, state, epsilon)
            local.append({
                "vertex": v,
                "image_vertex": g[v],
                "axes": list(axes),
                "overlap_real": float(overlap.real),
                "overlap_imag": float(overlap.imag),
                "overlap_abs": float(abs(overlap)),
            })
            oriented_local.append({
                "vertex": v,
                "image_vertex": g[v],
                "overlap_real": float(oriented_overlap.real),
                "overlap_imag": float(oriented_overlap.imag),
                "overlap_abs": float(abs(oriented_overlap)),
            })
        total = complex(np.prod([
            complex(x["overlap_real"], x["overlap_imag"]) for x in local
        ]))
        oriented_total = complex(np.prod([
            complex(x["overlap_real"], x["overlap_imag"])
            for x in oriented_local
        ]))
        records.append({
            "permutation": list(image_tuple),
            "local": local,
            "local_product_overlap_real": float(total.real),
            "local_product_overlap_imag": float(total.imag),
            "local_product_overlap_abs": float(abs(total)),
            "orientation_aware_local": oriented_local,
            "orientation_aware_local_product_overlap_real": float(oriented_total.real),
            "orientation_aware_local_product_overlap_imag": float(oriented_total.imag),
            "orientation_aware_local_product_overlap_abs": float(abs(oriented_total)),
        })

    stabilizer = [
        row for row in records
        if abs(row["local_product_overlap_abs"] - 1.0) < 1e-10
    ]
    orientation_aware_stabilizer = [
        row for row in records
        if abs(row["orientation_aware_local_product_overlap_abs"] - 1.0) < 1e-10
    ]
    return {
        "status": "finite product-local overlap diagnostic (not contracted boundary)",
        "spin2": spin2,
        "spin": spin2 / 2,
        "group": "S4 fixing K5 vertex 0",
        "tested_elements": len(records),
        "stabilizer_order": len(stabilizer),
        "stabilizer": [row["permutation"] for row in stabilizer],
        "orientation_aware_stabilizer_order": len(orientation_aware_stabilizer),
        "orientation_aware_stabilizer": [
            row["permutation"] for row in orientation_aware_stabilizer
        ],
        "distinct_orientation_aware_local_product_overlap_abs": sorted({
            round(row["orientation_aware_local_product_overlap_abs"], 12)
            for row in records
        }),
        "distinct_local_product_overlap_abs": sorted({
            round(row["local_product_overlap_abs"], 12) for row in records
        }),
        "records": records,
        "scope_note": (
            "Multiplies local tensor overlaps before contracting shared internal edges. "
            "This is not a boundary-state overlap. Use "
            "bqg_k5_contracted_boundary_stabilizer_gate.py for the contracted "
            "rank-four environment. Neither script tests Hamiltonian/master-" 
            "operator covariance or the physical kernel."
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
        assert result["orientation_aware_stabilizer_order"] == 2
        assert result["orientation_aware_stabilizer"] == [
            [1, 2, 3, 4], [1, 2, 4, 3]
        ]
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
