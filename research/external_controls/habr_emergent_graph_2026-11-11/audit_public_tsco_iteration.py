#!/usr/bin/env python3
"""Audit the scalar iteration actually implemented by public draft/tsco.py.

The source update is x_{k+1}=(1-d)x_k+d(a+c*x_k), where
c=lambda_coupling*g*dt and a is fixed during the inner loop.
This script checks its exact contraction factor and finite-iteration error.
No third-party packages are required.
"""
from math import isclose


def iterate(x0, a, c, damping, count):
    x = x0
    for _ in range(count):
        x = (1.0 - damping) * x + damping * (a + c * x)
    return x


def fixed_point(a, c):
    if isclose(1.0 - c, 0.0):
        raise ZeroDivisionError("fixed point is not unique")
    return a / (1.0 - c)


def run():
    damping = 0.1
    dt = 0.005
    coupling = 0.05
    g = 1.0
    c = coupling * g * dt
    q = 1.0 - damping + damping * c
    assert abs(q) < 1.0

    a, x0 = 0.7, -0.2
    x15 = iterate(x0, a, c, damping, 15)
    xstar = fixed_point(a, c)
    exact_error_ratio = abs(x15 - xstar) / abs(x0 - xstar)
    expected_ratio = abs(q) ** 15
    assert isclose(exact_error_ratio, expected_ratio, rel_tol=1e-12, abs_tol=1e-12)

    # The tanh post-map changes the value and generally destroys the
    # fixed-point equation of the pre-tanh affine iteration.
    post = __import__("math").tanh(x15)
    assert not isclose(post, xstar, rel_tol=1e-6, abs_tol=1e-6)

    # linspace(0, steps*dt, steps) has spacing steps*dt/(steps-1),
    # not dt. Verify the discrepancy for a representative run.
    steps = 300
    actual_spacing = steps * dt / (steps - 1)
    assert actual_spacing > dt

    print("PASS: source iteration algebra reproduced.")
    print(f"q={q:.12f}; q^15={expected_ratio:.12f}")
    print(f"x15={x15:.12f}; affine fixed point={xstar:.12f}; post-tanh={post:.12f}")
    print(f"dt argument={dt:.12f}; actual linspace spacing={actual_spacing:.12f}")


if __name__ == "__main__":
    run()
