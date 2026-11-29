#!/usr/bin/env python3
"""Manufactured-solution regression on a smoothly graded irregular cycle."""
import numpy as np


def continuum_profile(x, sigma=0.3):
    s, amp, k = 0.25, 0.12, 2.0 * np.pi
    psi = s + amp * np.cos(k * x)
    ppsi = s + amp / (1.0 + sigma * k * k) * np.cos(k * x)
    memory = ppsi + 0.1 * np.tanh(psi)

    alpha, m, lam, kappa = 0.2, 1.2, 0.2, 0.1
    c0 = s * s + amp * amp / 2.0
    c1 = 2.0 * s * amp
    c2 = amp * amp / 2.0
    metric = 1.0 + lam * kappa * (
        c0 / m
        + c1 / (alpha * k * k + m) * np.cos(k * x)
        + c2 / (alpha * (2.0 * k) ** 2 + m) * np.cos(2.0 * k * x)
    )
    forcing = (
        np.arctanh(psi) - 0.2 * ppsi - 0.05 * memory
        - 0.02 * (metric - 1.0)
    )
    return psi, memory, metric, forcing


def solve(n, mesh_amplitude=0.35, iterations=1200):
    t = np.arange(n, dtype=float) / n
    x = t + mesh_amplitude / (2.0 * np.pi) * np.sin(2.0 * np.pi * t)
    edge = np.roll(x, -1) - x
    edge[-1] += 1.0
    previous_edge = np.roll(edge, 1)
    mass = 0.5 * (previous_edge + edge)

    conductance = np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        conductance[i, j] = conductance[j, i] = 1.0 / edge[i]

    degree = conductance.sum(axis=1)
    laplacian = np.diag(1.0 / mass) @ (
        np.diag(degree) - conductance
    )
    eye = np.eye(n)
    P = np.linalg.solve(eye + 0.3 * laplacian, eye)
    R = np.linalg.solve(
        eye + 0.1 * (0.2 * laplacian + 1.2 * eye), eye
    )

    psi_ref, memory_ref, metric_ref, forcing = continuum_profile(x)
    psi = np.zeros(n)
    memory = np.zeros(n)
    metric = np.ones(n)

    for _ in range(iterations):
        psi_next = np.tanh(
            0.2 * (P @ psi) + 0.05 * memory
            + 0.02 * (metric - 1.0) + forcing
        )
        memory_next = (
            0.8 * memory + 0.2 * (P @ psi + 0.1 * np.tanh(psi))
        )
        metric_next = (
            R @ metric + 0.12 * (R @ (1.0 + (0.02 / 1.2) * psi**2))
        )
        psi, memory, metric = psi_next, memory_next, metric_next

    error = max(
        np.max(np.abs(psi - psi_ref)),
        np.max(np.abs(memory - memory_ref)) / 2.3661,
        np.max(np.abs(metric - metric_ref)) / 28.7339,
    )
    return float(error), edge, mass, laplacian, P, R


def main():
    ns = (16, 32, 64, 128, 256)
    errors = {}
    for n in ns:
        errors[n], edge, mass, L, P, R = solve(n)
        assert np.all(edge > 0.0)
        assert np.all(mass > 0.0)
        assert abs(mass.sum() - 1.0) < 1e-12
        assert np.max(np.abs(P.sum(axis=1) - 1.0)) < 1e-10
        assert np.max(np.abs(R.sum(axis=1) - 1.0 / 1.12)) < 1e-10
        assert P.min() > -1e-10 and R.min() > -1e-10

    ratios = [errors[n] / errors[2 * n] for n in ns[:-1]]
    assert all(3.8 < ratio < 4.2 for ratio in ratios), (errors, ratios)

    print("irregular_mesh_errors:", errors)
    print("successive_error_ratios:", ratios)
    print("PASS: second-order convergence on smoothly graded irregular cycles")


if __name__ == "__main__":
    main()
