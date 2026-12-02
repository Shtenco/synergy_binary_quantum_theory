#!/usr/bin/env python3
"""Single-column full-K5 graph-action covariance probe for H_E,sine at node 0.

Uses the full S4 kinematic basis action (edge relabelling + five local
intertwiner maps) on both the input and output of the production safe sine
constraint. Tests U H_0 |psi> = H_0 U |psi> for all 24 permutations fixing
node 0, at one finite spin-network column and a finite link cutoff.

A pass is a finite vector-level falsifier/control, not a full operator identity.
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

import k5_peter_weyl_safe_hda_column as PW
import peter_weyl_euclidean_sine_ordering_gate as SINE
import peter_weyl_zeroaware_volume_migration_experiment as ZVM
import bqg_k5_full_s4_basis_action_gate as REP

VERTICES = tuple(range(5))
PERMS = REP.PERM_MAPS
SPIN2 = 1
JMAX2 = 3
DROP_TOL = 2e-12
COV_TOL = 2e-7


def add(dst, key, value):
    new = dst.get(key, 0.0 + 0.0j) + value
    if abs(new) > DROP_TOL:
        dst[key] = new
    else:
        dst.pop(key, None)


def transform_sparse_state(state, permutation):
    """Apply the full K5 kinematic action to a sparse spin-network state."""
    out = {}
    for (spins, Ks), amplitude in state.items():
        target_spins = REP.relabel_spins(spins, permutation)
        local_rows = []
        for v in VERTICES:
            U, source_ks, target_ks = REP.local_action(spins, v, permutation)
            if Ks[v] not in source_ks:
                raise AssertionError("source K label absent from local basis")
            col = source_ks.index(Ks[v])
            expansion = [
                (Kout, U[row, col])
                for row, Kout in enumerate(target_ks)
                if abs(U[row, col]) > DROP_TOL
            ]
            if not expansion:
                raise AssertionError("local graph action annihilated a basis vector")
            local_rows.append(expansion)

        for choice in itertools.product(*local_rows):
            target_Ks = tuple(item[0] for item in choice)
            coefficient = amplitude
            for _, local_coefficient in choice:
                coefficient *= local_coefficient
            add(out, (target_spins, target_Ks), coefficient)
    return out


def state_norm(state):
    return math.sqrt(sum(abs(value) ** 2 for value in state.values()))


def relative_difference(a, b):
    keys = set(a) | set(b)
    diff2 = sum(abs(a.get(k, 0j) - b.get(k, 0j)) ** 2 for k in keys)
    scale = max(state_norm(a), state_norm(b), 1e-30)
    return math.sqrt(diff2) / scale


def evaluate():
    ZVM.patch_and_clear()
    initial = ((SPIN2,) * len(PW.EDGES), (0, 0, 0, 0, 0))
    psi = {initial: 1.0 + 0.0j}
    Hpsi = SINE.safe_H_sine(psi, 0, JMAX2)
    if not Hpsi:
        raise RuntimeError("reference H_E,sine column is zero")

    rows = []
    for p in PERMS:
        transformed_input = transform_sparse_state(psi, p)
        transformed_output = transform_sparse_state(Hpsi, p)
        H_transformed_input = SINE.safe_H_sine(
            transformed_input, 0, JMAX2
        )
        error = relative_difference(
            transformed_output, H_transformed_input
        )
        rows.append({
            "permutation": [p[v] for v in VERTICES],
            "input_support": len(transformed_input),
            "output_support_transported": len(transformed_output),
            "output_support_recomputed": len(H_transformed_input),
            "transported_output_norm": state_norm(transformed_output),
            "recomputed_output_norm": state_norm(H_transformed_input),
            "relative_covariance_error": error,
        })

    maximum = max(row["relative_covariance_error"] for row in rows)
    result = {
        "status": "finite full-K5 sine-constraint covariance probe",
        "constraint": "H_E,sine at vertex 0",
        "spin2_initial": SPIN2,
        "j_initial": SPIN2 / 2,
        "link_cutoff_jmax": JMAX2 / 2,
        "input": "all ten links j=1/2; all five K_v=0",
        "permutations_tested": len(rows),
        "reference_output_support": len(Hpsi),
        "reference_output_norm": state_norm(Hpsi),
        "max_relative_covariance_error": maximum,
        "tolerance": COV_TOL,
        "passed": maximum < COV_TOL,
        "permutation_results": rows,
        "scope": (
            "Tests U(p) H_E,sine,0 |psi> against H_E,sine,0 U(p)|psi> "
            "for one finite K5 basis column and all 24 graph automorphisms "
            "fixing node 0. The action includes all ten edge labels and all "
            "five intertwiner factors. This is not a full matrix/operator "
            "identity, does not cover all source spin sectors, and does not "
            "establish physical-kernel preservation or continuum closure."
        ),
    }
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    result = evaluate()
    payload = json.dumps(result, indent=2, sort_keys=True)
    print(payload)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(payload + "\n", encoding="utf-8")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
