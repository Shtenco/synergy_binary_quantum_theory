#!/usr/bin/env python3
"""Finite full-K5 S4 basis-action gate with edge relabelling and epsilon phases.

This constructs the induced action on every node intertwiner factor, transports
the ten edge-spin labels, and tests unitarity plus the *global* group law. Local
intertwiner actions may be projective for half-integer edge spins; their phases
must cancel in the tensor product over all five vertices.

This is a kinematic representation gate. It does not test Hamiltonian
covariance or physical-kernel preservation.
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
    """Matrix from source intertwiner basis to the image-vertex basis."""
    target_vertex = permutation[source_vertex]
    source_local = PW.local_spins(spins, source_vertex)
    target_spins = relabel_spins(spins, permutation)
    target_local = PW.local_spins(target_spins, target_vertex)
    source_ks = PW.allowed_k2_t(*source_local)
    target_ks = PW.allowed_k2_t(*target_local)
    if len(source_ks) != len(target_ks):
        raise AssertionError("permutation changed local intertwiner dimension")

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
        target_basis = [
            PW.oriented_intertwiner(target_vertex, target_local, Kout)
            for Kout in target_ks
        ]
        for row, target_tensor in enumerate(target_basis):
            U[row, col] = np.vdot(target_tensor, transported)
    return U, source_ks, target_ks


def phase_residual(A, B):
    """Return scalar phase and normalized non-scalar residual for A ~= phase B."""
    denom = np.vdot(B, B)
    phase = np.vdot(B, A) / denom if abs(denom) else 1.0 + 0.0j
    if abs(phase):
        phase /= abs(phase)
    residual = float(np.linalg.norm(A - phase * B) /
                     max(np.linalg.norm(A), np.linalg.norm(B), 1e-30))
    return phase, residual


def evaluate_uniform(spin2):
    spins = (spin2,) * len(PW.EDGES)
    actions = {}
    dimensions = {}
    max_unitarity = 0.0
    for p in PERM_MAPS:
        for v in VERTICES:
            U, source_ks, target_ks = local_action(spins, v, p)
            err = float(np.linalg.norm(U.conj().T @ U - np.eye(len(source_ks))))
            max_unitarity = max(max_unitarity, err)
            actions[(tuple(p[x] for x in VERTICES), v)] = U
            dimensions[(tuple(p[x] for x in VERTICES), v)] = (
                len(source_ks), len(target_ks)
            )

    max_local_projective_residual = 0.0
    max_global_group_residual = 0.0
    max_global_phase_error = 0.0
    max_edge_relabel_error = 0.0
    projective_phase_counts = {}
    for p1 in PERM_MAPS:
        p1key = tuple(p1[x] for x in VERTICES)
        for p2 in PERM_MAPS:
            p2key = tuple(p2[x] for x in VERTICES)
            combined = compose(p1, p2)
            ckey = tuple(combined[x] for x in VERTICES)
            phase_product = 1.0 + 0.0j
            local_phases = []
            for v in VERTICES:
                U1 = actions[(p1key, v)]
                U2 = actions[(p2key, p1[v])]
                direct = actions[(ckey, v)]
                sequential = U2 @ U1
                phase, residual = phase_residual(sequential, direct)
                phase_product *= phase
                local_phases.append(phase)
                max_local_projective_residual = max(
                    max_local_projective_residual, residual
                )
            phase_error = abs(phase_product - 1.0)
            max_global_phase_error = max(max_global_phase_error, phase_error)
            # The local maps are square; a scalar phase on each factor induces
            # the product phase on the full tensor-product intertwiner space.
            max_global_group_residual = max(
                max_global_group_residual,
                max(phase_error, max_local_projective_residual)
            )
            label = tuple(sorted(round(float(np.angle(z)), 8) for z in local_phases))
            projective_phase_counts[str(label)] = (
                projective_phase_counts.get(str(label), 0) + 1
            )
            sequential_spins = relabel_spins(
                relabel_spins(spins, p1), p2
            )
            direct_spins = relabel_spins(spins, combined)
            max_edge_relabel_error = max(
                max_edge_relabel_error,
                float(sum(a != b for a, b in zip(sequential_spins, direct_spins)))
            )

    return {
        "spin2": spin2,
        "spin": spin2 / 2,
        "local_intertwiner_dimensions": sorted(set(
            len(PW.allowed_k2_t(*(PW.local_spins(spins, v))))
            for v in VERTICES
        )),
        "permutations": len(PERM_MAPS),
        "ordered_group_pairs": len(PERM_MAPS) ** 2,
        "max_local_unitarity_error": max_unitarity,
        "max_local_projective_non_scalar_residual": max_local_projective_residual,
        "max_global_projective_phase_error": max_global_phase_error,
        "max_global_group_residual": max_global_group_residual,
        "max_edge_relabel_mismatch_count": max_edge_relabel_error,
        "local_projective_phase_pattern_counts": projective_phase_counts,
        "passed": (
            max_unitarity < TOL
            and max_local_projective_residual < TOL
            and max_global_phase_error < TOL
            and max_edge_relabel_error == 0.0
        ),
        "scope": (
            "Full K5 kinematic tensor-product basis action for uniform edge "
            "spin: all ten edge labels are relabelled and all five local "
            "intertwiner factors are transformed with canonical edge-orientation "
            "duality maps. Local actions are allowed to be projective; only the "
            "global tensor-product group law is required to be exact. No "
            "Hamiltonian covariance or physical-kernel claim."
        ),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--spin2", type=int, nargs="+", default=[1, 2, 3, 4])
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    results = [evaluate_uniform(s2) for s2 in args.spin2]
    result = {
        "status": "finite full-K5 S4 kinematic representation diagnostic",
        "tolerance": TOL,
        "sectors": results,
        "passed": all(item["passed"] for item in results),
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
