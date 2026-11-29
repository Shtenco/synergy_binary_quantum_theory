#!/usr/bin/env python3
"""Numerical checks for the relative-form coupled finite-cycle model."""
import numpy as np

from coupled_metric_core import (
    select_separable_metric,
    coupled_step,
    joint_distance,
)


def test_separable_metric_positive_normalized_and_kkt():
    n = 24
    x = np.arange(n) / n
    psi = 0.4 * np.sin(2 * np.pi * x) + 0.1 * np.cos(4 * np.pi * x)
    q0, chi, theta = 1000.0, 1.0, 0.05
    ell = select_separable_metric(psi, q0=q0, chi=chi, theta=theta)
    q = q0 + chi * (np.roll(psi, -1) - psi) ** 2
    grad = -q / (2 * ell**2) - theta / ell
    assert np.all(ell > 0.0)
    assert abs(float(ell.sum()) - 1.0) < 1e-12
    assert np.ptp(grad) < 1e-6


def test_constant_field_selects_uniform_metric():
    psi = np.full(20, -0.31)
    ell = select_separable_metric(psi)
    assert np.max(np.abs(ell - 1.0 / len(psi))) < 1e-12


def test_nonconstant_field_selects_nonuniform_metric():
    n = 32
    x = np.arange(n) / n
    psi = 0.5 * np.sin(2 * np.pi * x)
    ell = select_separable_metric(psi)
    assert ell.max() / ell.min() > 1.000001
    assert ell.max() / ell.min() < 1.01


def test_logarithmic_sensitivity_bound():
    n = 18
    x = np.arange(n) / n
    psi = 0.3 * np.sin(2 * np.pi * x)
    phi = psi + 1e-4 * np.cos(6 * np.pi * x)
    lpsi = select_separable_metric(psi)
    lphi = select_separable_metric(phi)
    lhs = np.max(np.abs(np.log(lpsi) - np.log(lphi)))
    rhs = 12.0 / 1000.0 * np.max(np.abs(psi - phi))
    assert lhs <= rhs + 1e-12


def test_two_joint_trajectories_converge_together():
    n = 12
    x = np.arange(n) / n
    forcing = 0.03 * np.sin(2 * np.pi * x)
    ell_a = np.full(n, 1.0 / n)
    psi_a = np.zeros(n)
    mem_a = np.zeros(n)
    g_a = np.ones(n)

    psi_b = 0.45 * np.sin(2 * np.pi * x)
    mem_b = 0.15 * np.cos(2 * np.pi * x)
    g_b = np.full(n, 1.08)
    ell_b = select_separable_metric(psi_b)

    state_a = (psi_a, mem_a, g_a, ell_a)
    state_b = (psi_b, mem_b, g_b, ell_b)
    initial_distance = joint_distance(state_a, state_b)

    for _ in range(1400):
        state_a = coupled_step(*state_a, forcing)
        state_b = coupled_step(*state_b, forcing)

    final_distance = joint_distance(state_a, state_b)
    assert final_distance < 1e-8
    assert final_distance < initial_distance


def test_relative_form_resolvent_bound():
    from coupled_metric_core import cycle_laplacian

    for n in (12, 24, 48):
        i = np.arange(n)
        k = np.full(n, 1.0 / n)
        ell = k * (1.0 + 0.12 * np.sin(2 * np.pi * i / n))
        ell /= ell.sum()
        ratios = ell / k
        rho = float(np.max(np.abs(ratios - 1.0)))
        assert rho < 0.5

        Lk, muk = cycle_laplacian(k)
        Ll, mul = cycle_laplacian(ell)
        # Recover symmetric stiffness matrices from L and the vertex masses.
        Kk = muk[:, None] * Lk
        Kl = mul[:, None] * Ll
        f = np.sin(2 * np.pi * i / n) + 0.3 * np.cos(4 * np.pi * i / n)

        for A, s in ((1.0, 0.3), (1.12, 0.02)):
            uk = np.linalg.solve(A * np.diag(muk) + s * Kk, muk * f)
            ul = np.linalg.solve(A * np.diag(mul) + s * Kl, mul * f)
            diff = ul - uk
            lhs = np.sqrt(
                A * np.sum(muk * diff**2) + s * float(diff @ Kk @ diff)
            )
            rhs_norm = np.sqrt(np.sum(muk * f**2))
            C_rho = rho * (
                np.sqrt((1 + rho) / (1 - rho))
                + (1 + rho) / (1 - rho) + 1
            )
            assert lhs <= C_rho * rhs_norm + 1e-10
            assert np.max(np.abs(diff)) <= (
                (1.0 + 1.0 / np.sqrt(s)) * C_rho * rhs_norm + 1e-10
            )


def test_exact_metric_contrast_bound():
    rng = np.random.default_rng(20261130)
    for n, q0, chi, theta in (
        (7, 0.2, 3.0, 0.01),
        (19, 2.0, 1.0, 0.05),
        (41, 1000.0, 1.0, 0.05),
    ):
        psi = rng.uniform(-1.0, 1.0, size=n)
        ell = select_separable_metric(
            psi, q0=q0, chi=chi, theta=theta
        )
        contrast = float(ell.max() / ell.min())
        bound = np.sqrt(1.0 + 4.0 * chi / q0)
        assert contrast <= bound + 2e-11


if __name__ == "__main__":
    for test in (
        test_separable_metric_positive_normalized_and_kkt,
        test_constant_field_selects_uniform_metric,
        test_nonconstant_field_selects_nonuniform_metric,
        test_logarithmic_sensitivity_bound,
        test_relative_form_resolvent_bound,
        test_exact_metric_contrast_bound,
        test_two_joint_trajectories_converge_together,
    ):
        test()
        print("PASS", test.__name__)
