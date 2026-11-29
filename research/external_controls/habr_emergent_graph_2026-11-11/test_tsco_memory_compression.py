#!/usr/bin/env python3
"""Verify exact exponential-memory compression and inner affine iteration formulas."""

import math


def main():
    # Direct finite-history sum and its one-vector recursion must agree.
    dt = 0.005
    h = 300 * dt / 299
    r = math.exp(-h / 2.0)
    seq = [1.2, -0.3, 0.7, 0.1, -0.9, 0.4]
    memory = 0.0
    for t, value in enumerate(seq):
        direct = dt * sum((r ** (t + 1 - tau)) * seq[tau]
                          for tau in range(t + 1))
        memory = r * memory + dt * r * value
        assert abs(memory - direct) < 1e-14

    # Exact scalar affine iteration x_{m+1}=q*x_m+d*b.
    damping = 0.1
    lam = 0.05
    g = 1.3
    q = 1 - damping + damping * lam * dt * g
    b = 0.8
    x0 = -0.2
    x_star = b / (1 - lam * dt * g)
    x = x0
    for _ in range(15):
        x = q * x + damping * b
    closed = x_star + (q ** 15) * (x0 - x_star)
    assert abs(x - closed) < 1e-13

    # A posteriori bound from the last step.
    last_step = abs(x - (q * (x - damping * b) + damping * b))
    # Easier direct preceding iterate reconstruction.
    x_prev = x_star + (q ** 14) * (x0 - x_star)
    last_step = abs(x - x_prev)
    error = abs(x - x_star)
    bound = q / (1 - q) * last_step
    assert error <= bound + 1e-13

    qmax = 1 - damping + damping * lam * dt * 1.3
    posterior_factor = qmax / (1 - qmax)
    assert posterior_factor > 9.0
    assert qmax ** 15 > 0.20

    # Source F(x) has a small but genuine jump at zero because clip(|x|, eps, ...)
    # is multiplied by sign(x), while sign(0)=0.
    beta = 0.9
    gamma = 0.05
    eps = 1e-8
    def source_F(value):
        safe = min(max(abs(value), eps), 10.0) * (1 if value > 0 else -1 if value < 0 else 0)
        return beta * safe - gamma * safe ** 3
    assert source_F(0.0) == 0.0
    assert abs(source_F(1e-12) - (beta * eps - gamma * eps ** 3)) < 1e-20
    assert source_F(1e-12) > 0.0

    print("PASS")
    print(f"memory_compression_direct_vs_recursive=PASS; r={r:.12f}")
    print(f"inner_iteration_closed_form_error={abs(x-closed):.3e}")
    print(f"q_max={qmax:.7f}; q_max^15={qmax**15:.12f}")
    print(f"posterior_error_factor={posterior_factor:.9f}")
    print(f"source_F_right_limit_at_zero={beta*eps-gamma*eps**3:.12g}; F(0)=0")


if __name__ == "__main__":
    main()
