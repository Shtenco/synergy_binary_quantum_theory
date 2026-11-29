#!/usr/bin/env python3
"""Regression tests for finite-cycle variational metric selection."""
import numpy as np

from variational_metric_selection import select_metric, metric_gradient


def test_positive_normalized_unique_solver():
    n = 24
    x = np.arange(n) / n
    psi = 0.35 * np.sin(2 * np.pi * x) + 0.15 * np.cos(6 * np.pi * x)
    ell, info = select_metric(psi)
    assert np.all(ell > 0.0)
    assert abs(float(ell.sum()) - 1.0) < 1e-10
    assert info["kkt_gradient_spread"] < 2e-5


def test_constant_field_selects_uniform_metric():
    psi = np.full(16, 0.37)
    ell, _ = select_metric(psi)
    assert np.max(np.abs(ell - 1.0 / len(psi))) < 2e-7


def test_zero_field_coupling_selects_uniform_metric():
    n = 14
    x = np.arange(n) / n
    psi = 0.5 * np.sin(2 * np.pi * x)
    ell, _ = select_metric(psi, field_coupling=0.0)
    assert np.max(np.abs(ell - 1.0 / n)) < 2e-7


def test_cycle_rotation_equivariance():
    n = 20
    x = np.arange(n) / n
    psi = 0.4 * np.sin(2 * np.pi * x) + 0.1 * np.cos(4 * np.pi * x)
    ell, _ = select_metric(psi)
    shift = 5
    shifted, _ = select_metric(np.roll(psi, shift))
    assert np.max(np.abs(shifted - np.roll(ell, shift))) < 2e-6


def test_reflection_equivariance():
    # Vertex reflection j -> -j maps edge i -> -i-1.
    n = 18
    x = np.arange(n) / n
    psi = 0.3 * np.sin(2 * np.pi * x) + 0.17 * np.cos(6 * np.pi * x)
    ell, _ = select_metric(psi)
    reflected_vertices = psi[np.mod(-np.arange(n), n)]
    reflected, _ = select_metric(reflected_vertices)
    expected_edges = ell[np.mod(-np.arange(n) - 1, n)]
    assert np.max(np.abs(reflected - expected_edges)) < 2e-6


def test_kkt_gradient_is_constant_at_solution():
    n = 12
    psi = np.linspace(-0.4, 0.5, n)
    ell, _ = select_metric(psi)
    grad = metric_gradient(ell, psi)
    assert np.ptp(grad) < 2e-5


if __name__ == "__main__":
    for test in (
        test_positive_normalized_unique_solver,
        test_constant_field_selects_uniform_metric,
        test_zero_field_coupling_selects_uniform_metric,
        test_cycle_rotation_equivariance,
        test_reflection_equivariance,
        test_kkt_gradient_is_constant_at_solution,
    ):
        test()
        print("PASS", test.__name__)
