#!/usr/bin/env python3
"""Regression for finite-time absorption of the source metric at its lower clip."""
import math
import numpy as np


def cycle_laplacian(n):
    L = np.zeros((n, n))
    for i in range(n):
        L[i, i] = 2.0
        L[i, (i - 1) % n] -= 1.0
        L[i, (i + 1) % n] -= 1.0
    return L


def main():
    dt, alpha_s = 0.005, 0.2
    beta_s, gamma_s, lam = 0.8, 0.1, 0.05
    q = 1.0 - dt * (beta_s + gamma_s * 0.5**2)
    assert abs(q - 0.995875) < 1e-15
    n_source = math.ceil(math.log(0.5 / 1.3) / math.log(q))
    n_wide = math.ceil(math.log(0.5 / 2.0) / math.log(q))
    assert n_source == 232
    assert n_wide == 336
    assert 1.3 * q**231 > 0.5
    assert 1.3 * q**232 < 0.5
    assert 2.0 * q**335 > 0.5
    assert 2.0 * q**336 < 0.5

    for n in (5, 11, 23):
        L = cycle_laplacian(n)
        M = np.linalg.inv(np.eye(n) + dt * alpha_s * L)
        assert np.min(M) > -1e-12
        assert np.max(np.abs(M @ np.ones(n) - 1.0)) < 1e-12
        assert abs(np.max(np.sum(np.abs(M), axis=1)) - 1.0) < 1e-12

        g = np.linspace(0.7, 1.3, n)
        rng = np.random.default_rng(n)
        for _ in range(n_source):
            psi = rng.uniform(-1.0, 1.0, n)
            y = g - dt * (lam * psi**2 + beta_s * g + gamma_s * g**3)
            g = np.clip(M @ y, 0.5, 2.0)
        assert np.all(g == 0.5)

        # The floor is absorbing for arbitrary real field values.
        psi = rng.uniform(-3.0, 3.0, n)
        y = 0.5 - dt * (lam * psi**2 + beta_s * 0.5 + gamma_s * 0.5**3)
        assert np.all(np.clip(M @ y, 0.5, 2.0) == 0.5)

    print("PASS: source metric reaches and remains at the hard lower clip")


if __name__ == "__main__":
    main()
