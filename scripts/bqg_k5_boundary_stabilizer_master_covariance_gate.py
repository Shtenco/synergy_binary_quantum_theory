#!/usr/bin/env python3
"""Test the actual j=2 local Euclidean master against the contracted K5 boundary stabilizer.

The boundary stabilizer is obtained by contracting the four K=0 leaf tensors
over all six internal K4 edges (see bqg_k5_contracted_boundary_stabilizer_gate).
The local constraint images use the repository's production safe_H_sine
implementation. The test compares the raw Gram matrix M=C^dagger C with the
node-0 S4 action, without twirling M.

This is a finite, boundary-conditioned quadratic-form covariance diagnostic.
It is not a full graph-changing operator intertwining theorem or a physical
symmetry/physical-kernel result.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import bqg_k5_contracted_boundary_stabilizer_gate as BOUNDARY
import k5_peter_weyl_safe_hda_column as PW
import peter_weyl_euclidean_sine_ordering_gate as SINE
import peter_weyl_j1_s4_block_gate as J1
import peter_weyl_zeroaware_volume_migration_experiment as ZVM

SPIN2 = 4
JMAX2 = 7
K2 = (0, 2, 4, 6, 8)
TOL = 2e-7


def state_key(K: int):
    return (SPIN2,) * len(PW.EDGES), (K, 0, 0, 0, 0)


def sparse_inner(a, b):
    if len(a) > len(b):
        return np.conj(sparse_inner(b, a))
    return sum(np.conj(value) * b.get(key, 0j) for key, value in a.items())


def constraint_gram():
    images = [
        SINE.safe_H_sine({state_key(K): 1.0 + 0.0j}, 0, JMAX2)
        for K in K2
    ]
    n = len(images)
    M = np.zeros((n, n), dtype=np.complex128)
    for i in range(n):
        for j in range(i, n):
            value = sparse_inner(images[i], images[j])
            M[i, j] = value
            M[j, i] = np.conj(value)
    return (M + M.conj().T) / 2, images


def permutation_matrix(permutation_1based):
    p = tuple(value - 1 for value in permutation_1based)
    return J1.permutation_matrix(SPIN2, p)


def evaluate() -> dict:
    # Match the exact zero-volume convention used by the existing j=2 gate.
    ZVM.patch_and_clear()

    boundary = BOUNDARY.evaluate(SPIN2)
    M, images = constraint_gram()
    mnorm = float(np.linalg.norm(M, ord=2))
    if mnorm <= 1e-30:
        raise RuntimeError("local constraint Gram matrix is numerically zero")
    gram_eigenvalues = np.linalg.eigvalsh(M).real
    gram_min_eigenvalue = float(np.min(gram_eigenvalues))
    gram_psd_passed = gram_min_eigenvalue >= -1e-10 * mnorm

    stabilizer_rows = boundary["stabilizer"]
    stabilizer = {tuple(row) for row in stabilizer_rows}
    expected = {
        (1, 2, 3, 4), (1, 2, 4, 3),
        (2, 1, 3, 4), (2, 1, 4, 3),
        (3, 4, 1, 2), (3, 4, 2, 1),
        (4, 3, 1, 2), (4, 3, 2, 1),
    }
    if stabilizer != expected:
        raise AssertionError("contracted boundary stabilizer differs from the audited D8 set")

    rows = []
    all_errors = []
    unitary_errors = []
    for p in itertools.permutations((1, 2, 3, 4)):
        U = permutation_matrix(p)
        unitary_error = float(np.linalg.norm(U.conj().T @ U - np.eye(5)))
        unitary_errors.append(unitary_error)
        defect = U.conj().T @ M @ U - M
        relative = float(np.linalg.norm(defect) / mnorm)
        all_errors.append(relative)
        is_stabilizer = p in stabilizer
        rows.append({
            "permutation": list(p),
            "in_boundary_stabilizer": is_stabilizer,
            "unitarity_error": unitary_error,
            "raw_gram_covariance_relative_error": relative,
        })

    stabilizer_errors = [
        row["raw_gram_covariance_relative_error"]
        for row in rows if row["in_boundary_stabilizer"]
    ]
    complement_errors = [
        row["raw_gram_covariance_relative_error"]
        for row in rows if not row["in_boundary_stabilizer"]
    ]

    result = {
        "status": "finite contracted-boundary local-master covariance diagnostic",
        "spin": 2.0,
        "spin2": SPIN2,
        "jmax": JMAX2 / 2,
        "constraint": "M = C_0^dagger C_0, C_0 = safe_H_sine at node 0",
        "basis_K2": list(K2),
        "column_supports": [len(image) for image in images],
        "gram_matrix": [
            [[float(value.real), float(value.imag)] for value in row]
            for row in M
        ],
        "gram_spectral_norm": mnorm,
        "gram_eigenvalues": [float(value) for value in gram_eigenvalues],
        "gram_min_eigenvalue": gram_min_eigenvalue,
        "gram_psd_passed": gram_psd_passed,
        "contracted_boundary_stabilizer_order": len(stabilizer),
        "contracted_boundary_stabilizer": [list(p) for p in sorted(stabilizer)],
        "permutations_tested": len(rows),
        "max_representation_unitarity_error": max(unitary_errors),
        "max_stabilizer_gram_covariance_relative_error": max(stabilizer_errors),
        "max_nonstabilizer_gram_covariance_relative_error": max(complement_errors),
        "stabilizer_covariance_passed": max(stabilizer_errors) < TOL,
        "all_s4_covariance_passed": max(all_errors) < TOL,
        "tolerance": TOL,
        "permutation_results": rows,
        "scope": (
            "Tests invariance of the actual finite node-0 Euclidean constraint "
            "Gram form under the eight permutations preserving the fully "
            "contracted K=0 leaf boundary tensor. This is a boundary-conditioned "
            "quadratic-form test only; it does not prove covariance of the full "
            "graph-changing operator, physical symmetry, or physical-kernel "
            "preservation."
        ),
    }
    # The diagnostic is reproducible even if covariance fails. The process
    # exits successfully when the exact stabilizer and finite computations
    # are well-formed; the covariance result remains an explicit data field.
    if len(rows) != 24 or max(unitary_errors) > 1e-10:
        raise AssertionError("S4 basis action failed its finite unitarity check")
    if not gram_psd_passed:
        raise AssertionError("constraint Gram matrix failed positive-semidefinite check")
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = evaluate()
    payload = json.dumps(result, indent=2, sort_keys=True)
    print(payload)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(payload + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
