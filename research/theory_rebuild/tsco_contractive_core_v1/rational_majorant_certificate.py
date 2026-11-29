#!/usr/bin/env python3
"""Exact rational audit of the binary64 center Jacobian majorant.

This verifies a rational inequality for the matrix produced by the existing
float64 analytic-Jacobian routine. It does NOT enclose the real Jacobian.
"""
from fractions import Fraction
import json
import numpy as np
from analytic_coupled_jacobian import analytic_jacobian, iterate_fixed_point, pack_state
from coupled_metric_core import coupled_step


def as_fraction(x):
    return Fraction.from_float(float(x))


def rational_perron_weights(A, max_denominator=10**9):
    values, vectors = np.linalg.eig(A)
    idx = int(np.argmax(values.real))
    v = np.abs(vectors[:, idx].real)
    if np.min(v) <= 0:
        raise ArithmeticError("Perron vector is not strictly positive numerically")
    v /= np.max(v)
    w = [Fraction(float(x)).limit_denominator(max_denominator) for x in v]
    if min(w) <= 0:
        raise ArithmeticError("rationalized weights are not positive")
    return w, float(values[idx].real)


def exact_weighted_row_ratios(A, w):
    n = len(w)
    ratios = []
    for i in range(n):
        numerator = sum((as_fraction(A[i, j])*w[j] for j in range(n)),
                        Fraction(0, 1))
        ratios.append(numerator/w[i])
    return ratios


def build_certificate(q_target=Fraction(95, 100)):
    n = 16
    forcing = 4.0*np.sin(2.0*np.pi*np.arange(n)/n)
    state = iterate_fixed_point(forcing, q0=0.01, chi=10.0,
                                theta=0.05, iterations=300)
    J = analytic_jacobian(state, forcing, q0=0.01, chi=10.0, theta=0.05)
    A = np.abs(J)
    w, rho_float = rational_perron_weights(A)
    ratios = exact_weighted_row_ratios(A, w)
    q_center = max(ratios)
    if q_center >= q_target:
        raise ArithmeticError("rational center bound exceeds target")
    budgets = [q_target-r for r in ratios]
    if min(budgets) <= 0:
        raise ArithmeticError("nonpositive row uncertainty budget")
    nxt = coupled_step(*state, forcing, q0=0.01, chi=10.0, theta=0.05)
    residual = float(np.max(np.abs(pack_state(nxt)-pack_state(state))))
    return {
        "dimension": len(w),
        "metric_contrast": float(state[3].max()/state[3].min()),
        "fixed_point_residual_inf": residual,
        "float_perron_radius": rho_float,
        "rational_center_bound": str(q_center),
        "rational_center_bound_decimal": float(q_center),
        "target_contraction": str(q_target),
        "target_contraction_decimal": float(q_target),
        "minimum_weight": str(min(w)),
        "maximum_weight": str(max(w)),
        "weights": [str(x) for x in w],
        "row_ratios": [str(x) for x in ratios],
        "row_uncertainty_budgets": [str(x) for x in budgets],
        "minimum_row_uncertainty_budget": str(min(budgets)),
        "minimum_row_uncertainty_budget_decimal": float(min(budgets)),
        "interpretation": "Exact rational inequality for the binary64 center matrix only; not an interval enclosure of the real Jacobian."
    }


if __name__ == "__main__":
    print(json.dumps(build_certificate(), indent=2, sort_keys=True))
