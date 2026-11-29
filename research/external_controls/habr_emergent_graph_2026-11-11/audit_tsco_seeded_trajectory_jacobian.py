#!/usr/bin/env python3
"""Seeded source-parameter trajectory audit and 3N Jacobian finite-difference check."""
import math
import numpy as np
import networkx as nx
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh


def build_case():
    n, T, dt = 120, 300, 0.005
    rng = np.random.default_rng(20261130)
    graph = nx.watts_strogatz_graph(n, 6, 0.05, seed=42)
    adjacency = nx.to_numpy_array(graph)
    lap = np.diag(adjacency.sum(axis=1)) - adjacency
    metric_resolvent = np.linalg.inv(np.eye(n) + dt * 0.2 * lap)
    distances = nx.floyd_warshall_numpy(graph)
    weights = np.exp(-distances / 3.0) * (1.0 + 0.2 * np.cos(0.3 * distances))
    kernel = weights / weights.sum(axis=1, keepdims=True)
    metric = np.linalg.solve(np.eye(n) + 0.1 * lap,
                             np.ones(n) + 0.05 * rng.standard_normal(n))
    metric = np.clip(metric, 0.7, 1.3)
    _, vectors = eigsh(sp.csr_matrix(lap), k=3, which="SM",
                       v0=np.random.default_rng(31415).standard_normal(n))
    psi0 = np.zeros(n)
    for i in range(3):
        psi0 += 0.3 * vectors[:, i] * (1.0 + 0.1 * rng.standard_normal())
    return n, T, dt, metric_resolvent, kernel, np.clip(psi0, -1.0, 1.0), metric


def one_step(state, psi0, resolvent, kernel, r, dt, fixed_m=15):
    n = len(psi0)
    psi_prev, memory, metric = state[:n], state[n:2*n], state[2*n:]
    b = psi0 + 0.3 * memory
    x = psi_prev.copy()
    for _ in range(fixed_m):
        x = 0.9 * x + 0.1 * (b + 0.05 * dt * metric * x)
    psi = np.tanh(x)
    psi_safe = np.clip(np.abs(psi), 1e-8, 10.0) * np.sign(psi)
    nonlinear = 0.9 * psi_safe - 0.05 * psi_safe**3
    memory_new = r * memory + dt * r * (kernel @ psi + nonlinear)
    raw_metric = resolvent @ (
        metric - dt * (0.05 * psi**2 + 0.8 * metric + 0.1 * metric**3)
    )
    metric_new = np.clip(raw_metric, 0.5, 2.0)
    return np.concatenate([psi, memory_new, metric_new])


def analytic_jacobian(psi_prev, memory, metric, psi0, resolvent,
                      kernel, r, dt, m=15):
    n = len(psi0)
    b = psi0 + 0.3 * memory
    a = 0.9 + 0.1 * 0.05 * dt * metric
    c = a**m
    cg = m * a**(m-1) * (0.1 * 0.05 * dt)
    binv = 1.0 / (1.0 - 0.05 * dt * metric)
    bg = 0.05 * dt * binv**2
    h = (1.0 - c) * binv
    hg = -cg * binv + (1.0 - c) * bg
    eg = cg * psi_prev + hg * b
    x = c * psi_prev + h * b
    psi = np.tanh(x)
    deriv_tanh = 1.0 - psi**2
    deriv_f = np.where(np.abs(psi) > 1e-8, 0.9 - 0.15 * psi**2, 0.0)
    q = kernel + np.diag(deriv_f)

    C, H, E, D = map(np.diag, (c, h, eg, deriv_tanh))
    j_psi = np.hstack([D @ C, D @ (0.3 * H), D @ E])
    j_memory = np.hstack([
        dt * r * q @ D @ C,
        r * np.eye(n) + dt * r * 0.3 * q @ D @ H,
        dt * r * q @ D @ E,
    ])
    S = -2.0 * dt * 0.05 * np.diag(psi)
    R = np.diag(1.0 - dt * (0.8 + 0.3 * metric**2))
    raw_metric = resolvent @ (
        metric - dt * (0.05 * psi**2 + 0.8 * metric + 0.1 * metric**3)
    )
    projection_derivative = np.diag(((raw_metric > 0.5) & (raw_metric < 2.0)).astype(float))
    j_metric = projection_derivative @ resolvent @ np.hstack([
        S @ D @ C, S @ D @ (0.3 * H), R + S @ D @ E
    ])
    return np.vstack([j_psi, j_memory, j_metric]), psi, raw_metric


def main():
    n, T, dt, resolvent, kernel, psi0, metric = build_case()
    h = T * dt / (T - 1)
    r = math.exp(-h / 2.0)
    psi = psi0.copy()
    memory = np.zeros(n)
    vectors = np.random.default_rng(1234).standard_normal((3*n, 4))
    vectors /= np.linalg.norm(vectors, axis=0)
    log_growth = np.zeros(4)
    counts = {}
    min_abs, max_abs = 1.0, 0.0
    metric_min, metric_max = 10.0, 0.0
    sample = None

    for t in range(1, T):
        old_state = np.concatenate([psi.copy(), memory.copy(), metric.copy()])
        b = psi0 + 0.3 * memory
        x = psi.copy()
        for m in range(1, 16):
            x_new = 0.9*x + 0.1*(b + 0.05*dt*metric*x)
            residual = np.linalg.norm(x_new-x)
            x = x_new
            if residual < 1e-6:
                break
        counts[m] = counts.get(m, 0) + 1
        psi_new = np.tanh(x)
        J, psi_check, raw_metric = analytic_jacobian(
            psi, memory, metric, psi0, resolvent, kernel, r, dt, m
        )
        assert np.max(np.abs(psi_new-psi_check)) < 1e-12
        vectors = J @ vectors
        norms = np.linalg.norm(vectors, axis=0)
        log_growth += np.log(norms)
        vectors /= norms

        if t == 150:
            sample = (old_state, J.copy(), residual, raw_metric.copy())

        psi_safe = np.clip(np.abs(psi_new), 1e-8, 10.0) * np.sign(psi_new)
        nonlinear = 0.9*psi_safe - 0.05*psi_safe**3
        memory = r*memory + dt*r*(kernel@psi_new + nonlinear)
        metric = np.clip(raw_metric, 0.5, 2.0)
        psi = psi_new
        min_abs = min(min_abs, float(np.min(np.abs(psi))))
        max_abs = max(max_abs, float(np.max(np.abs(psi))))
        metric_min = min(metric_min, float(metric.min()))
        metric_max = max(metric_max, float(metric.max()))

    # Central directional finite difference at t=150.
    old_state, J, residual, raw_metric = sample
    direction = np.random.default_rng(991).standard_normal(3*n)
    direction /= np.linalg.norm(direction)
    eps = 1e-5
    fd = (one_step(old_state+eps*direction, psi0, resolvent, kernel, r, dt)
          - one_step(old_state-eps*direction, psi0, resolvent, kernel, r, dt))/(2*eps)
    jv = J @ direction
    relative_error = np.linalg.norm(fd-jv) / np.linalg.norm(jv)
    rates = log_growth/(T-1)

    assert counts == {15: 299}, counts
    assert relative_error < 1e-7, relative_error
    assert np.max(rates) < 0.0, rates
    assert min_abs > 1e-8, min_abs
    print("inner_iteration_counts:", counts)
    print("field_abs_range:", min_abs, max_abs)
    print("metric_range:", metric_min, metric_max)
    print("four_direction_growth_rates:", rates.tolist())
    print("finite_difference_relative_error:", relative_error)
    print("sample_inner_residual:", residual)
    print("PASS: seeded trajectory and full 3N Jacobian finite-difference regression")


if __name__ == "__main__":
    main()
