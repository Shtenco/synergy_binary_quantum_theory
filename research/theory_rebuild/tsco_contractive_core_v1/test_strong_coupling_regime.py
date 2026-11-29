#!/usr/bin/env python3
"""Regression diagnostics for a strongly nonuniform coupled fixed point."""
import numpy as np

from coupled_metric_core import coupled_step, joint_distance


def _iterate(state, forcing, q0, chi, count=300):
    for _ in range(count):
        state = coupled_step(*state, forcing, q0=q0, chi=chi)
    return state


def test_strong_coupling_selects_nonuniform_stationary_metric():
    n = 16
    grid = np.arange(n) / n
    forcing = 4.0 * np.sin(2.0 * np.pi * grid)
    q0, chi = 0.01, 10.0
    initial = (
        np.zeros(n), np.zeros(n), np.ones(n), np.full(n, 1.0 / n)
    )
    fixed = _iterate(initial, forcing, q0, chi)
    residual_state = coupled_step(*fixed, forcing, q0=q0, chi=chi)
    residual = joint_distance(fixed, residual_state, beta=1.0)
    contrast = float(fixed[3].max() / fixed[3].min())
    assert residual < 1e-10
    assert contrast > 20.0


def test_strong_coupling_independent_starts_reach_same_numerical_state():
    n = 16
    grid = np.arange(n) / n
    forcing = 4.0 * np.sin(2.0 * np.pi * grid)
    q0, chi = 0.01, 10.0
    reference = _iterate((
        np.zeros(n), np.zeros(n), np.ones(n), np.full(n, 1.0 / n)
    ), forcing, q0, chi)
    rng = np.random.default_rng(20261130)
    for _ in range(3):
        initial = (
            rng.uniform(-1.0, 1.0, n),
            rng.uniform(-1.1, 1.1, n),
            rng.uniform(0.8, 1.2, n),
            rng.dirichlet(np.full(n, 0.5)),
        )
        candidate = _iterate(initial, forcing, q0, chi)
        assert joint_distance(reference, candidate, beta=1.0) < 1e-9


if __name__ == "__main__":
    test_strong_coupling_selects_nonuniform_stationary_metric()
    test_strong_coupling_independent_starts_reach_same_numerical_state()
    print("PASS strong-coupling numerical diagnostics")
