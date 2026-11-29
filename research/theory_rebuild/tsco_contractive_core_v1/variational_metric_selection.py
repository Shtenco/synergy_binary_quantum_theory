#!/usr/bin/env python3
"""Finite-cycle variational metric selection (candidate closure v1).

Requires NumPy and SciPy. The optimizer solves a strictly convex simplex
problem; it is a numerical implementation, not a proof of the theorem.
"""
import numpy as np
from scipy.optimize import minimize


def metric_energy(lengths, psi, theta=0.05, tau=0.02, q0=1e-3,
                  field_coupling=1.0):
    lengths = np.asarray(lengths, dtype=float)
    psi = np.asarray(psi, dtype=float)
    if lengths.ndim != 1 or psi.shape != lengths.shape or len(psi) < 3:
        raise ValueError("lengths and psi must be 1-D arrays of equal size >= 3")
    if np.any(lengths <= 0.0) or not np.isclose(lengths.sum(), 1.0):
        raise ValueError("lengths must be positive and sum to one")
    if theta <= 0.0 or tau < 0.0 or q0 <= 0.0 or field_coupling < 0.0:
        raise ValueError("require theta>0, tau>=0, q0>0, field_coupling>=0")
    delta_psi = np.roll(psi, -1) - psi
    q = q0 + field_coupling * delta_psi**2
    roughness = lengths - np.roll(lengths, 1)
    return float(
        np.sum(q / (2.0 * lengths))
        - theta * np.sum(np.log(len(lengths) * lengths))
        + 0.5 * tau * np.dot(roughness, roughness)
    )


def metric_gradient(lengths, psi, theta=0.05, tau=0.02, q0=1e-3,
                    field_coupling=1.0):
    lengths = np.asarray(lengths, dtype=float)
    psi = np.asarray(psi, dtype=float)
    delta_psi = np.roll(psi, -1) - psi
    q = q0 + field_coupling * delta_psi**2
    return (
        -q / (2.0 * lengths**2)
        - theta / lengths
        + tau * (2.0 * lengths - np.roll(lengths, 1)
                 - np.roll(lengths, -1))
    )


def select_metric(psi, theta=0.05, tau=0.02, q0=1e-3,
                  numerical_floor=1e-10, field_coupling=1.0):
    """Return the unique variational metric and optimizer diagnostics."""
    psi = np.asarray(psi, dtype=float)
    if psi.ndim != 1 or len(psi) < 3 or not np.all(np.isfinite(psi)):
        raise ValueError("psi must be a finite 1-D array of size >= 3")
    if np.max(np.abs(psi)) > 1.0:
        raise ValueError("the theorem assumes psi in [-1,1]")
    if field_coupling < 0.0:
        raise ValueError("field_coupling must be nonnegative")
    n = len(psi)
    if not (0.0 < numerical_floor < 1.0 / n):
        raise ValueError("numerical_floor must lie in (0,1/n)")

    initial = np.full(n, 1.0 / n)
    objective = lambda ell: metric_energy(
        ell, psi, theta, tau, q0, field_coupling
    )
    gradient = lambda ell: metric_gradient(
        ell, psi, theta, tau, q0, field_coupling
    )
    result = minimize(
        objective, initial, jac=gradient, method="SLSQP",
        bounds=[(numerical_floor, 1.0)] * n,
        constraints=[{
            "type": "eq",
            "fun": lambda ell: np.sum(ell) - 1.0,
            "jac": lambda ell: np.ones(n),
        }],
        options={"ftol": 1e-12, "maxiter": 3000},
    )
    if not result.success:
        raise RuntimeError(f"metric optimization failed: {result.message}")
    if np.min(result.x) <= 10.0 * numerical_floor:
        raise RuntimeError("optimizer approached the numerical positivity floor")
    return result.x, {
        "objective": float(result.fun),
        "iterations": int(result.nit),
        "kkt_gradient_spread": float(np.ptp(gradient(result.x))),
        "success": bool(result.success),
    }


if __name__ == "__main__":
    n = 32
    x = np.arange(n) / n
    psi = 0.4 * np.sin(2.0 * np.pi * x) + 0.2 * np.cos(4.0 * np.pi * x)
    ell, info = select_metric(psi)
    print("length_sum:", float(ell.sum()))
    print("min_length:", float(ell.min()))
    print("max_length:", float(ell.max()))
    print("diagnostics:", info)
