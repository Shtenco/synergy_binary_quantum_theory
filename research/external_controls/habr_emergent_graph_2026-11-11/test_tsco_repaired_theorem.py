#!/usr/bin/env python3
"""Dependency-free regression checks for the repaired finite-dimensional TSCO theorem.

This is an algebraic scalar/diagonal test of the theorem's constants, not a
numerical proof of the article's physical model.
"""
from math import isclose


def proximal_quadratic(z, gamma, mu):
    """prox_{gamma * (mu/2)|.|^2}(z)."""
    return z / (1.0 + gamma * mu)


def tsco_step(x, c, source, gamma, mu):
    return proximal_quadratic(c * x + source, gamma, mu)


def fixed_point(c, source, gamma, mu):
    denominator = 1.0 + gamma * mu - c
    if denominator == 0:
        raise ZeroDivisionError("fixed point is not uniquely determined")
    return source / denominator


def run():
    gamma, mu, c, source = 0.4, 1.7, 0.8, -2.0
    q = abs(c) / (1.0 + gamma * mu)
    assert q < 1.0

    x_star = fixed_point(c, source, gamma, mu)
    assert isclose(tsco_step(x_star, c, source, gamma, mu),
                   x_star, rel_tol=1e-13, abs_tol=1e-13)

    x = 12.0
    for _ in range(100):
        x = tsco_step(x, c, source, gamma, mu)
    assert isclose(x, x_star, rel_tol=1e-12, abs_tol=1e-12)

    # The exact error contracts by q at each iteration.
    x0, y0 = 3.0, -5.0
    x1 = tsco_step(x0, c, source, gamma, mu)
    y1 = tsco_step(y0, c, source, gamma, mu)
    assert abs(x1 - y1) <= q * abs(x0 - y0) + 1e-14

    # Verify the source-sensitivity denominator from the theorem.
    source2 = source + 0.25
    x_star2 = fixed_point(c, source2, gamma, mu)
    bound = abs(source2 - source) / (1.0 + gamma * mu - abs(c))
    assert abs(x_star2 - x_star) <= bound + 1e-14

    # A unitary scalar phase has |c|=1; strong convexity still makes
    # the proximal fixed-point map contractive.
    phase = complex(0.6, 0.8)
    q_phase = abs(phase) / (1.0 + gamma * mu)
    assert isclose(abs(phase), 1.0, rel_tol=0.0, abs_tol=1e-14)
    assert q_phase < 1.0

    print("PASS: proximal fixed point, uniqueness formula, contraction,")
    print("      source sensitivity, and unitary-phase compatibility.")
    print(f"q_scalar={q:.12g}; q_unitary_phase={q_phase:.12g}; x*={x_star:.12g}")


if __name__ == "__main__":
    run()
