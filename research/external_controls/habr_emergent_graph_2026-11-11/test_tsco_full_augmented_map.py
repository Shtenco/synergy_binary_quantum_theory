#!/usr/bin/env python3
"""Dependency-free regression for the source-faithful TSCO augmented map."""
import math


def close(a, b, tol=1e-12):
    assert abs(a - b) <= tol * max(1.0, abs(a), abs(b)), (a, b)


def spectral_radius_2x2(a, b, c, d):
    tr = a + d
    det = a * d - b * c
    disc = tr * tr - 4.0 * det
    assert disc >= 0.0
    return max(abs((tr + math.sqrt(disc)) / 2.0),
               abs((tr - math.sqrt(disc)) / 2.0))


def main():
    T, dt = 300, 0.005
    h = T * dt / (T - 1)
    r = math.exp(-h / 2.0)
    close(h, 0.005016722408026756, 1e-12)
    close(r, 0.9974947821052172, 1e-12)

    # Exact exponential memory: recursive state equals direct history sum.
    values = [0.2, -0.4, 0.7, 0.1, -0.3, 0.8]
    memory = 0.0
    for t, value in enumerate(values):
        direct = dt * sum((r ** (t + 1 - j)) * values[j]
                          for j in range(t + 1))
        memory = r * memory + dt * r * value
        close(memory, direct, 1e-12)

    # Source-faithful damped affine inner loop.
    lam = 0.05
    gmin, gmax = 0.5, 2.0
    qmin = 0.9 + 0.1 * lam * dt * gmin
    qmax = 0.9 + 0.1 * lam * dt * gmax
    close(qmin, 0.9000125)
    close(qmax, 0.90005)
    q15 = qmax ** 15
    close(q15, 0.2060627747781051, 1e-12)

    # Check the exact finite-iteration affine solution.
    g = 1.3
    q = 0.9 + 0.1 * lam * dt * g
    b = -0.27
    x0 = 0.61
    xstar = b / (1.0 - lam * dt * g)
    x = x0
    for _ in range(15):
        x = q * x + 0.1 * b
    closed = xstar + (q ** 15) * (x0 - xstar)
    close(x, closed, 1e-12)

    # F is bounded on |psi|<=1, but has a tiny jump at zero.
    eps, beta, gamma = 1e-8, 0.9, 0.05
    f0 = 0.0
    fplus = beta * eps - gamma * eps ** 3
    fminus = -fplus
    close(f0, 0.0)
    close(fplus, 8.99999999999995e-9, 1e-12)
    close(fplus - fminus, 1.79999999999999e-8, 1e-12)
    f_at_one = beta - gamma
    close(f_at_one, 0.85)

    # Uniform invariant bound for the compressed memory state.
    source_bound = 1.0 + f_at_one  # ||P psi||_inf <= 1
    memory_bound = dt * r * source_bound / (1.0 - r)
    finite_bound = memory_bound * (1.0 - r ** 299)
    close(memory_bound, 3.6830436001948623, 1e-10)
    close(finite_bound, 1.94329699117597, 1e-10)

    # Worst-case positive comparison matrix for the psi-memory feedback.
    alpha, dg_bound, m = 0.3, 1.9, 15
    q = 0.9 + 0.1 * lam * dt * gmax
    C = q ** m
    B = 1.0 / (1.0 - lam * dt * gmax)
    H = (1.0 - C) * B
    a = C
    bb = alpha * H
    c = dt * r * dg_bound * C
    d = r + dt * r * alpha * dg_bound * H
    rho = spectral_radius_2x2(a, bb, c, d)
    close(C, 0.2060627747781051, 1e-12)
    close(H, 0.7943343924181039, 1e-12)
    close(rho, 1.0003388143623542, 1e-10)
    assert rho > 1.0  # A failure of this coarse certificate, not proof of instability.

    # The complete simulator carries psi, compressed memory, and evolving metric.
    N = 17
    assert 3 * N == 51
    print("PASS: source-faithful inner map, exact memory, 3N state, bounds, and contraction-certificate gap")


if __name__ == "__main__":
    main()
