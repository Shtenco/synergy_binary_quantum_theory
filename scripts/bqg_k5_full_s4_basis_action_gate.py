#!/usr/bin/env python3
"""Finite full-K5 S4 basis action with edge relabelling and epsilon phases.

Constructs the induced action on every node intertwiner factor, transports
all ten edge-spin labels, and tests unitarity plus the global group law.
Local intertwiner actions may be projective for half-integer edge spins; their
phases must cancel in the tensor product over all five vertices.

Kinematic representation gate only; no Hamiltonian covariance claim.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import k5_peter_weyl_safe_hda_column as PW
import bqg_k5_contracted_boundary_stabilizer_gate as BOUNDARY

VERTICES = tuple(range(5))
LEAVES = (1, 2, 3, 4)
PERMS = tuple(itertools.permutations(LEAVES))
PERM_MAPS = tuple({0: 0, **dict(zip(LEAVES, p))} for p in PERMS)
TOL = 2e-9


def pkey(p):
    return tuple(p[v] for v in VERTICES)


def compose(first, second):
    """Return second after first."""
    return {v: second[first[v]] for v in VERTICES}


def relabel_spins(spins, permutation):
    out = [None] * len(PW.EDGES)
    for edge_index, (u, v) in enumerate(PW.EDGES):
        target = tuple(sorted((permutation[u], permutation[v])))
        out[PW.EIDX[target]] = spins[edge_index]
    return tuple(out)


def local_action(spins, source_vertex, permutation):
    """Matrix from source intertwiner basis to its image-vertex basis."""
    target_vertex = permutation[source_vertex]
    source_local = PW.local_spins(spins, source_vertex)
    target_spins = relabel_spins(spins, permutation)
    target_local = PW.local_spins(target_spins, target_vertex)
    source_ks = PW.allowed_k2_t(*source_local)
    target_ks = PW.allowed_k2_t(*target_local)
    if not source_ks or len(source_ks) != len(target_ks):
        raise AssertionError("permutation changed/emptied local intertwiner space")

    epsilon = {
        s: PW.epsilon_j(s)
        for s in set(source_local + target_local)
    }
    U = np.zeros((len(target_ks), len(source_ks)), dtype=np.complex128)
    for col, K in enumerate(source_ks):
        source_tensor = PW.oriented_intertwiner(
            source_vertex, source_local, K
        )
        transported = BOUNDARY.transform_local_tensor(
            source_tensor, source_vertex, permutation, epsilon
        )
        for row, Kout in enumerate(target_ks):
            target_tensor = PW.oriented_intertwiner(
                target_vertex, target_local, Kout
            )
            U[row, col] = np.vdot(target_tensor, transported)
    return U, source_ks, target_ks


def phase_residual(A, B):
    """Return phase and non-scalar residual for A ~= phase * B."""
    denom = np.vdot(B, B)
    phase = np.vdot(B, A) / denom if abs(denom) else 1.0 + 0.0j
    if abs(phase):
        phase /= abs(phase)
    residual = float(
        np.linalg.norm(A - phase * B)
        / max(np.linalg.norm(A), np.linalg.norm(B), 1e-30)
    )
    return phase, residual


def evaluate_sector(spins, label):
    if len(spins) != len(PW.EDGES):
        raise ValueError("sector must specify all ten K5 edge spins")
    for v in VERTICES:
        if not PW.allowed_k2_t(*PW.local_spins(spins, v)):
            raise ValueError(f"empty intertwiner space at vertex {v}")

    cache = {}

    def get_action(source_spins, permutation, vertex):
        key = (source_spins, pkey(permutation), vertex)
        if key not in cache:
            cache[key] = local_action(source_spins, vertex, permutation)[0]
        return cache[key]

    max_unitarity = 0.0
    for p in PERM_MAPS:
        for v in VERTICES:
            U = get_action(spins, p, v)
            err = float(np.linalg.norm(U.conj().T @ U - np.eye(U.shape[1])))
            max_unitarity = max(max_unitarity, err)

    max_local_projective_residual = 0.0
    max_global_phase_error = 0.0
    max_edge_relabel_mismatch_count = 0
    phase_pattern_counts = {}
    for p1 in PERM_MAPS:
        spins1 = relabel_spins(spins, p1)
        for p2 in PERM_MAPS:
            combined = compose(p1, p2)
            phase_product = 1.0 + 0.0j
            local_phases = []
            for v in VERTICES:
                U1 = get_action(spins, p1, v)
                U2 = get_action(spins1, p2, p1[v])
                direct = get_action(spins, combined, v)
                phase, residual = phase_residual(U2 @ U1, direct)
                phase_product *= phase
                local_phases.append(phase)
                max_local_projective_residual = max(
                    max_local_projective_residual, residual
                )
            max_global_phase_error = max(
                max_global_phase_error, float(abs(phase_product - 1.0))
            )
            pattern = tuple(sorted(round(float(np.angle(z)), 8)
                                   for z in local_phases))
            phase_pattern_counts[str(pattern)] = (
                phase_pattern_counts.get(str(pattern), 0) + 1
            )
            sequential = relabel_spins(spins1, p2)
            direct_spins = relabel_spins(spins, combined)
            max_edge_relabel_mismatch_count = max(
                max_edge_relabel_mismatch_count,
                sum(a != b for a, b in zip(sequential, direct_spins))
            )

    max_global_residual = max(
        max_local_projective_residual, max_global_phase_error
    )
    passed = (
        max_unitarity < TOL
        and max_local_projective_residual < TOL
        and max_global_phase_error < TOL
        and max_edge_relabel_mismatch_count == 0
    )
    return {
        "label": label,
        "edge_spin2": list(spins),
        "edge_spin2_values": sorted(set(spins)),
        "local_intertwiner_dimensions": [
            len(PW.allowed_k2_t(*PW.local_spins(spins, v)))
            for v in VERTICES
        ],
        "permutations": len(PERM_MAPS),
        "ordered_group_pairs": len(PERM_MAPS) ** 2,
        "local_action_matrices_checked": len(PERMS) * len(VERTICES),
        "max_local_unitarity_error": max_unitarity,
        "max_local_projective_non_scalar_residual": max_local_projective_residual,
        "max_global_projective_phase_error": max_global_phase_error,
        "max_edge_relabel_mismatch_count": max_edge_relabel_mismatch_count,
        "local_projective_phase_pattern_counts": phase_pattern_counts,
        "passed": passed,
        "scope": (
            "Full K5 kinematic tensor-product basis action: all ten edge labels "
            "are relabelled and all five local intertwiner factors are "
            "transformed with canonical edge-orientation duality maps. Local "
            "actions may be projective; the product phase over all five "
            "vertices must cancel. No Hamiltonian covariance or physical-kernel "
            "claim."
        ),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--spin2", type=int, nargs="+", default=[1, 2, 3, 4])
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    sectors = [
        evaluate_sector((s2,) * len(PW.EDGES), f"uniform_spin2_{s2}")
        for s2 in args.spin2
    ]
    # A deterministic nonuniform integer-spin sector. The edge assignment
    # gives a nonempty invariant space at every vertex and tests true edge
    # relabelling, not merely a uniform-spin special case.
    mixed = tuple(2 + 2 * ((u + v) % 3) for u, v in PW.EDGES)
    sectors.append(evaluate_sector(mixed, "nonuniform_integer_spin_sector"))
    result = {
        "status": "finite full-K5 S4 kinematic representation diagnostic",
        "tolerance": TOL,
        "sectors": sectors,
        "passed": all(item["passed"] for item in sectors),
        "scope": "Kinematic representation only; no operator covariance.",
    }
    payload = json.dumps(result, indent=2, sort_keys=True)
    print(payload)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(payload + "\n", encoding="utf-8")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
