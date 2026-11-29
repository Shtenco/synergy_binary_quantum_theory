#!/usr/bin/env python3
"""Numerical regression checks for TSCO Contractive Core v1."""
import numpy as np
from tsco_contractive_core import (
    ContractiveTSCO, WEIGHTS, Q_CERTIFIED
)


def cycle_laplacian(n):
    L = np.zeros((n, n))
    for i in range(n):
        L[i, i] = 2.0
        L[i, (i-1) % n] -= 1.0
        L[i, (i+1) % n] -= 1.0
    return L


def make_model(n=24):
    L = cycle_laplacian(n)
    P = np.linalg.inv(np.eye(n) + 0.2*L)
    P = P / P.sum(axis=1, keepdims=True)
    u = np.linspace(-0.05, 0.05, n)
    return ContractiveTSCO(P, L, u)


def main():
    model = make_model()
    ratios = model.K @ WEIGHTS / WEIGHTS
    assert np.max(ratios) < Q_CERTIFIED
    assert np.all(model.K >= 0)

    rng = np.random.default_rng(20261130)
    for _ in range(100):
        x = (
            rng.uniform(-1, 1, model.n),
            rng.uniform(-1.1, 1.1, model.n),
            rng.uniform(0.8, 1.2, model.n),
        )
        y = (
            rng.uniform(-1, 1, model.n),
            rng.uniform(-1.1, 1.1, model.n),
            rng.uniform(0.8, 1.2, model.n),
        )
        tx = model.step(*x)
        ty = model.step(*y)
        assert model.in_domain(*tx)
        assert model.in_domain(*ty)
        d0 = model.weighted_distance(x, y)
        d1 = model.weighted_distance(tx, ty)
        assert d1 <= Q_CERTIFIED*d0 + 1e-12

    x0 = (
        rng.uniform(-1, 1, model.n),
        rng.uniform(-1.1, 1.1, model.n),
        rng.uniform(0.8, 1.2, model.n),
    )
    x1 = (
        rng.uniform(-1, 1, model.n),
        rng.uniform(-1.1, 1.1, model.n),
        rng.uniform(0.8, 1.2, model.n),
    )
    a = model.iterate(x0, 500)
    b = model.iterate(x1, 500)
    assert model.weighted_distance(a, b) < 1e-14

    # Numerically check the proven Lipschitz dependence on fixed forcing.
    du = rng.uniform(-1e-4, 1e-4, model.n)
    perturbed = ContractiveTSCO(model.P, model.L, model.u + du)
    fixed_u = model.iterate(x0, 500)
    fixed_v = perturbed.iterate(x0, 500)
    sensitivity = model.weighted_distance(fixed_u, fixed_v)
    assert sensitivity <= (1000.0/107.0)*np.max(np.abs(du)) + 1e-12

    # A constant field has an explicitly non-boundary metric equilibrium.
    s = 0.5
    psi = np.full(model.n, s)
    memory = np.full(model.n, s + 0.1*np.tanh(s))
    p = model.p
    gstar = 1.0 + p.lam*p.kappa/(p.mu+p.lam)*s*s
    metric = np.full(model.n, gstar)
    # Choose forcing so that the field equation is also stationary.
    u = np.arctanh(s) - p.a*s - p.b*memory[0] - p.c*(gstar-1.0)
    model2 = ContractiveTSCO(model.P, model.L, np.full(model.n, u))
    out = model2.step(psi, memory, metric)
    assert np.max(np.abs(out[0]-psi)) < 1e-12
    assert np.max(np.abs(out[1]-memory)) < 1e-12
    assert np.max(np.abs(out[2]-metric)) < 1e-12
    assert 0.8 < gstar < 1.2 and gstar > 1.0

    print("PASS: weighted contraction bound, invariant domain, global convergence, nontrivial metric fixed point")
    print("comparison_matrix:", model.K.tolist())
    print("weighted_ratios:", ratios.tolist())
    print("q_bound:", Q_CERTIFIED)
    print("constant_field_metric_equilibrium:", gstar)


if __name__ == "__main__":
    main()
