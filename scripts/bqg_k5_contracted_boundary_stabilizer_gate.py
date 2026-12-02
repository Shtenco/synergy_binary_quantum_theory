#!/usr/bin/env python3
"""Contracted K5 boundary stabilizer for a fixed K=0 leaf environment.

Unlike the local-product diagnostic, this contracts the four leaf tensors
(nodes 1..4) along all six internal K4 edges and leaves the four edges to
node 0 open. The resulting rank-four tensor is the actual finite boundary
environment in the stated Peter-Weyl magnetic-index convention.

The implementation is self-contained and uses NumPy only.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math

import numpy as np

VERTICES = tuple(range(5))
LEAVES = (1, 2, 3, 4)
PERMUTATIONS = tuple(itertools.permutations(LEAVES))


def neighbors(v: int) -> tuple[int, ...]:
    return tuple(w for w in VERTICES if w != v)


def epsilon_matrix(spin2: int) -> np.ndarray:
    """Unnormalized SU(2) duality matrix in descending magnetic order."""
    m2 = tuple(range(spin2, -spin2 - 1, -2))
    d = spin2 + 1
    eps = np.zeros((d, d), dtype=np.complex128)
    for i, m in enumerate(m2):
        eps[i, m2.index(-m)] = (-1) ** ((spin2 - m) // 2)
    return eps


def k0_pair_pair_tensor(spin2: int) -> np.ndarray:
    """Normalized four-leg K=0 tensor: (12) singlet times (34) singlet."""
    eps = epsilon_matrix(spin2) / math.sqrt(spin2 + 1)
    return np.einsum("ab,cd->abcd", eps, eps)


def apply_axis(tensor: np.ndarray, axis: int, matrix: np.ndarray) -> np.ndarray:
    moved = np.moveaxis(tensor, axis, 0)
    transformed = np.tensordot(matrix, moved, axes=(1, 0))
    return np.moveaxis(transformed, 0, axis)


def orient_local_tensor(v: int, tensor: np.ndarray,
                        epsilon: np.ndarray) -> np.ndarray:
    """Apply epsilon on local legs whose neighbor index is below v."""
    out = tensor.copy()
    for axis, w in enumerate(neighbors(v)):
        if w < v:
            out = apply_axis(out, axis, epsilon)
    return out


def transform_local_tensor(tensor: np.ndarray, source_vertex: int,
                           permutation: dict[int, int],
                           epsilon: np.ndarray) -> np.ndarray:
    """Transport a local tensor to its image vertex, including edge duality."""
    inverse = {image: source for source, image in permutation.items()}
    source_order = neighbors(source_vertex)
    target_vertex = permutation[source_vertex]
    target_order = neighbors(target_vertex)
    axes = tuple(source_order.index(inverse[target]) for target in target_order)
    out = np.transpose(tensor, axes=axes)

    # Convert each leg if the canonical lower->higher edge orientation flips.
    for target_axis, target_neighbor in enumerate(target_order):
        source_neighbor = inverse[target_neighbor]
        source_forward = source_vertex < source_neighbor
        target_forward = target_vertex < target_neighbor
        if source_forward != target_forward:
            out = apply_axis(out, target_axis, epsilon)
    return out


def contract_leaf_environment(tensors: dict[int, np.ndarray]) -> np.ndarray:
    """Contract nodes 1..4 over K4's six edges; keep (0,1)..(0,4) open."""
    edge_labels: dict[tuple[int, int], int] = {}
    next_label = 4  # output labels 0..3 are the open edges (0,v)
    operands: list[object] = []
    for v in LEAVES:
        labels = []
        for w in neighbors(v):
            if w == 0:
                labels.append(v - 1)
            else:
                edge = tuple(sorted((v, w)))
                if edge not in edge_labels:
                    edge_labels[edge] = next_label
                    next_label += 1
                labels.append(edge_labels[edge])
        operands.extend((tensors[v], labels))
    return np.einsum(*operands, [0, 1, 2, 3], optimize="greedy")


def all_permutations() -> tuple[dict[int, int], ...]:
    return tuple({0: 0, **dict(zip(LEAVES, p))} for p in PERMUTATIONS)


def compose(first: dict[int, int], second: dict[int, int]) -> dict[int, int]:
    """Return second after first."""
    return {v: second[first[v]] for v in VERTICES}


def group_law_error(spin2: int, epsilon: np.ndarray) -> float:
    """Test the local induced action on arbitrary complex rank-four tensors."""
    rng = np.random.default_rng(20261202)
    d = spin2 + 1
    sample = rng.normal(size=(d,) * 4) + 1j * rng.normal(size=(d,) * 4)
    group = all_permutations()
    maximum = 0.0
    for first in group:
        for second in group:
            combined = compose(first, second)
            for v in LEAVES:
                sequential = transform_local_tensor(
                    transform_local_tensor(sample, v, first, epsilon),
                    first[v], second, epsilon
                )
                direct = transform_local_tensor(sample, v, combined, epsilon)
                maximum = max(maximum, float(np.max(np.abs(sequential - direct))))
    return maximum


def evaluate(spin2: int) -> dict:
    if not isinstance(spin2, int) or spin2 < 0:
        raise ValueError("spin2 must be a nonnegative integer")
    d = spin2 + 1
    epsilon = epsilon_matrix(spin2)
    base = k0_pair_pair_tensor(spin2)
    base_tensors = {
        v: orient_local_tensor(v, base, epsilon) for v in LEAVES
    }
    environment = contract_leaf_environment(base_tensors)
    norm = float(np.linalg.norm(environment))
    if norm == 0.0:
        raise RuntimeError("contracted boundary environment is zero")

    records = []
    for permutation in all_permutations():
        transported = {
            permutation[v]: transform_local_tensor(
                base_tensors[v], v, permutation, epsilon
            )
            for v in LEAVES
        }
        transformed_environment = contract_leaf_environment(transported)
        overlap = np.vdot(environment, transformed_environment) / (
            np.linalg.norm(environment) * np.linalg.norm(transformed_environment)
        )
        # The graph action on the four open (0,v) edges is an ordinary axis
        # permutation because 0 remains fixed and all four edges point 0 -> v.
        inverse = {image: source for source, image in permutation.items()}
        output_axes = tuple(LEAVES.index(inverse[target]) for target in LEAVES)
        permuted_environment = np.transpose(environment, axes=output_axes)
        covariance_error = float(np.linalg.norm(
            transformed_environment - permuted_environment
        ))
        records.append({
            "permutation": [permutation[v] for v in LEAVES],
            "overlap_real": float(overlap.real),
            "overlap_imag": float(overlap.imag),
            "overlap_abs": float(abs(overlap)),
            "covariance_error": covariance_error,
        })

    stabilizer = [
        row for row in records if abs(row["overlap_abs"] - 1.0) < 1e-10
    ]
    max_covariance_error = max(row["covariance_error"] for row in records)
    law_error = group_law_error(spin2, epsilon)
    result = {
        "status": "contracted finite boundary-environment diagnostic",
        "spin2": spin2,
        "spin": spin2 / 2,
        "magnetic_dimension": d,
        "contracted_environment_shape": list(environment.shape),
        "contracted_environment_norm": norm,
        "permutations_tested": len(records),
        "stabilizer_order": len(stabilizer),
        "stabilizer": [row["permutation"] for row in stabilizer],
        "distinct_overlap_magnitudes": sorted({
            round(row["overlap_abs"], 12) for row in records
        }),
        "max_graph_covariance_error": max_covariance_error,
        "local_group_law_max_error": law_error,
        "records": records,
        "scope": (
            "Contracts the four fixed K=0 leaf tensors over all six internal "
            "K4 edges, leaving the four edges incident to node 0 open. Tests "
            "the induced S4 action, local epsilon orientation conversion, "
            "boundary-tensor overlap, and local group law. Does not test the "
            "Hamiltonian/master operator, dynamics, or physical kernel."
        ),
    }
    if spin2 == 4:
        assert len(records) == 24
        assert [row["permutation"] for row in stabilizer] == [
            [1, 2, 3, 4], [1, 2, 4, 3],
            [2, 1, 3, 4], [2, 1, 4, 3],
            [3, 4, 1, 2], [3, 4, 2, 1],
            [4, 3, 1, 2], [4, 3, 2, 1],
        ]
        assert abs(norm - 0.04) < 1e-12
        assert abs(max_covariance_error) < 1e-12
        assert law_error < 1e-12
        assert sorted(round(x["overlap_abs"], 12) for x in records).count(1.0) == 8
        assert sorted(round(x["overlap_abs"], 12) for x in records).count(0.2) == 16
    return result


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
            stream.write(payload + "\\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
