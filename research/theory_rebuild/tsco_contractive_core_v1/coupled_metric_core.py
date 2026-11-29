#!/usr/bin/env python3
"""Coupled finite-cycle field/metric core for the tau=0 variational closure.

The analytic joint-contraction theorem is in
RELATIVE_FORM_RESOLVENT_AND_COUPLED_CONTRACTION_V1.md.
"""
import numpy as np


def select_separable_metric(psi, q0=1000.0, chi=1.0, theta=0.05,
                            tol=2e-14, max_iter=250):
    """Solve the tau=0 KKT system by scalar bisection on its multiplier."""
    psi = np.asarray(psi, dtype=float)
    if psi.ndim != 1 or psi.size < 3 or not np.all(np.isfinite(psi)):
        raise ValueError("psi must be a finite 1-D array with at least 3 entries")
    if np.max(np.abs(psi)) > 1.0:
        raise ValueError("psi must lie in [-1,1]")
    if q0 <= 0.0 or chi < 0.0 or theta <= 0.0:
        raise ValueError("require q0>0, chi>=0 and theta>0")

    edge_diff = np.roll(psi, -1) - psi
    q = q0 + chi * edge_diff**2

    def lengths(multiplier):
        return (theta + np.sqrt(theta * theta + 2.0 * multiplier * q)) / (
            2.0 * multiplier
        )

    lo = 1.0
    while np.sum(lengths(lo)) < 1.0:
        lo *= 0.5
    hi = 1.0
    while np.sum(lengths(hi)) > 1.0:
        hi *= 2.0

    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        ell = lengths(mid)
        total = float(np.sum(ell))
        if abs(total - 1.0) <= tol:
            break
        if total > 1.0:
            lo = mid
        else:
            hi = mid
    ell = lengths(0.5 * (lo + hi))
    return ell


def cycle_laplacian(lengths):
    """Reversible cycle Laplacian with dual masses and conductance 1/ell."""
    ell = np.asarray(lengths, dtype=float)
    n = ell.size
    if n < 3 or np.any(ell <= 0.0) or not np.isclose(ell.sum(), 1.0):
        raise ValueError("lengths must be positive, normalized, and size >= 3")
    mass = 0.5 * (ell + np.roll(ell, 1))
    stiffness = np.zeros((n, n), dtype=float)
    for i, edge_length in enumerate(ell):
        j = (i + 1) % n
        conductance = 1.0 / edge_length
        stiffness[i, i] += conductance
        stiffness[j, j] += conductance
        stiffness[i, j] -= conductance
        stiffness[j, i] -= conductance
    laplacian = stiffness / mass[:, None]
    return laplacian, mass


def coupled_step(psi, memory, metric_field, lengths, forcing,
                 sigma=0.3, eta=0.1, alpha=0.2, mu=1.0,
                 lam=0.2, kappa=0.1, a=0.2, b=0.05, c=0.02,
                 r=0.8, delta=0.1, q0=1000.0, chi=1.0,
                 theta=0.05):
    """One synchronous step (X+,ell+) of the coupled finite-cycle map."""
    psi = np.asarray(psi, dtype=float)
    memory = np.asarray(memory, dtype=float)
    metric_field = np.asarray(metric_field, dtype=float)
    forcing = np.asarray(forcing, dtype=float)
    n = psi.size
    if any(v.shape != (n,) for v in (memory, metric_field, forcing)):
        raise ValueError("all state and forcing vectors must have equal shape")
    if np.max(np.abs(psi)) > 1.0 or np.max(np.abs(memory)) > 1.1:
        raise ValueError("state is outside the invariant field/memory box")
    if np.min(metric_field) < 0.8 or np.max(metric_field) > 1.2:
        raise ValueError("metric response field is outside its invariant box")

    L, _ = cycle_laplacian(lengths)
    eye = np.eye(n)
    P = np.linalg.solve(eye + sigma * L, eye)
    m = mu + lam
    R = np.linalg.solve(eye + eta * (alpha * L + m * eye), eye)
    h = 1.0 + (lam * kappa / m) * psi**2

    psi_next = np.tanh(a * (P @ psi) + b * memory
                       + c * (metric_field - 1.0) + forcing)
    memory_next = r * memory + (1.0 - r) * (
        P @ psi + delta * np.tanh(psi)
    )
    metric_next = R @ metric_field + eta * m * (R @ h)
    lengths_next = select_separable_metric(
        psi, q0=q0, chi=chi, theta=theta
    )
    return psi_next, memory_next, metric_next, lengths_next


def joint_distance(state_a, state_b, beta=79.65,
                   weights=(2.3661, 28.7339)):
    """Product distance used in the contraction proof."""
    pa, ia, ga, la = state_a
    pb, ib, gb, lb = state_b
    w_i, w_g = weights
    field_distance = max(
        float(np.max(np.abs(pa - pb))),
        float(np.max(np.abs(ia - ib))) / w_i,
        float(np.max(np.abs(ga - gb))) / w_g,
    )
    metric_distance = float(np.max(np.abs(np.log(la) - np.log(lb))))
    return max(field_distance, beta * metric_distance)


if __name__ == "__main__":
    n = 24
    x = np.arange(n) / n
    psi = 0.4 * np.sin(2.0 * np.pi * x)
    ell = select_separable_metric(psi)
    print("sum_lengths:", float(ell.sum()))
    print("min_length:", float(ell.min()))
    print("max_length:", float(ell.max()))
    print("relative_nonuniformity:", float(ell.max() / ell.min() - 1.0))
