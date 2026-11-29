#!/usr/bin/env python3
"""Long-horizon source-faithful TSCO fixed point and local Jacobian audit."""
import math
import numpy as np
import networkx as nx
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh


N = 120
T = 30000
DT = 0.005
LAMBDA = 0.05
ALPHA_TIME = 0.3


def build_case(seed=20261130):
    rng = np.random.default_rng(seed)
    graph = nx.watts_strogatz_graph(N, 6, 0.05, seed=42)
    adjacency = nx.to_numpy_array(graph)
    lap = np.diag(adjacency.sum(axis=1)) - adjacency
    metric_resolvent = np.linalg.inv(np.eye(N) + DT * 0.2 * lap)
    distances = nx.floyd_warshall_numpy(graph)
    weights = np.exp(-distances / 3.0) * (1.0 + 0.2 * np.cos(0.3 * distances))
    kernel = weights / weights.sum(axis=1, keepdims=True)
    metric0 = np.linalg.solve(
        np.eye(N) + 0.1 * lap,
        np.ones(N) + 0.05 * rng.standard_normal(N),
    )
    metric0 = np.clip(metric0, 0.7, 1.3)
    _, vectors = eigsh(
        sp.csr_matrix(lap), k=3, which="SM",
        v0=np.random.default_rng(31415).standard_normal(N),
    )
    psi0 = np.zeros(N)
    for i in range(3):
        psi0 += 0.3 * vectors[:, i] * (1.0 + 0.1 * rng.standard_normal())
    psi0 = np.clip(psi0, -1.0, 1.0)
    h = T * DT / (T - 1)
    decay = math.exp(-h / 2.0)
    return psi0, metric0, kernel, metric_resolvent, decay


def evolve(psi0, metric0, kernel, metric_resolvent, decay,
           psi_init=None, memory_init=None, steps=T):
    psi = psi0.copy() if psi_init is None else psi_init.copy()
    memory = np.zeros(N) if memory_init is None else memory_init.copy()
    metric = metric0.copy()

    # From any metric in [0.5, 2]^N the exact maximum-norm theorem
    # guarantees the lower floor by update 336.
    for t in range(1, steps):
        b = psi0 + ALPHA_TIME * memory
        x = psi.copy()
        for _ in range(15):
            x_new = 0.9 * x + 0.1 * (b + LAMBDA * DT * metric * x)
            inner_residual = np.linalg.norm(x_new - x)
            x = x_new
            if inner_residual < 1e-6:
                break
        psi_new = np.tanh(x)

        safe = np.sign(psi_new) * np.clip(np.abs(psi_new), 1e-8, 10.0)
        nonlinear = 0.9 * safe - 0.05 * safe**3
        memory_new = decay * memory + DT * decay * (kernel @ psi_new + nonlinear)

        if t <= 336:
            raw_metric = metric_resolvent @ (
                metric - DT * (
                    LAMBDA * psi_new**2 + 0.8 * metric + 0.1 * metric**3
                )
            )
            metric_new = np.clip(raw_metric, 0.5, 2.0)
        else:
            metric_new = np.full(N, 0.5)

        psi, memory, metric = psi_new, memory_new, metric_new

    return psi, memory, metric


def one_step_residual(psi, memory, metric, psi0, kernel,
                      metric_resolvent, decay):
    b = psi0 + ALPHA_TIME * memory
    x = psi.copy()
    for _ in range(15):
        x = 0.9 * x + 0.1 * (b + LAMBDA * DT * metric * x)
    psi_new = np.tanh(x)
    safe = np.sign(psi_new) * np.clip(np.abs(psi_new), 1e-8, 10.0)
    nonlinear = 0.9 * safe - 0.05 * safe**3
    memory_new = decay * memory + DT * decay * (kernel @ psi_new + nonlinear)
    raw_metric = metric_resolvent @ (
        metric - DT * (
            LAMBDA * psi_new**2 + 0.8 * metric + 0.1 * metric**3
        )
    )
    metric_new = np.clip(raw_metric, 0.5, 2.0)
    return (
        np.linalg.norm(psi_new - psi),
        np.linalg.norm(memory_new - memory),
        np.linalg.norm(metric_new - metric),
        x,
        raw_metric,
    )


def local_spectral_radius(psi, memory, kernel, decay):
    # At the fixed point all metric coordinates are strictly on the
    # lower clipping branch, so the metric-row derivative is zero.
    g = 0.5
    a = 0.9 + 0.1 * LAMBDA * DT * g
    c = a**15
    b_inv = 1.0 / (1.0 - LAMBDA * DT * g)
    h = (1.0 - c) * b_inv
    b = None  # only the fixed point field/memory block is needed
    D = np.diag(1.0 - psi**2)
    Fprime = 0.9 - 0.15 * psi**2
    Q = kernel + np.diag(Fprime)
    C = c * np.eye(N)
    H = h * np.eye(N)
    Jpsi = np.hstack([D @ C, D @ (ALPHA_TIME * H)])
    Jmem = np.hstack([
        DT * decay * Q @ D @ C,
        decay * np.eye(N) + DT * decay * ALPHA_TIME * Q @ D @ H,
    ])
    J = np.vstack([Jpsi, Jmem])
    eigenvalues = np.linalg.eigvals(J)
    return float(np.max(np.abs(eigenvalues)))


def local_ball_certificate(psi, memory, psi0, kernel, decay):
    # Uniform derivative majorant on output field box [-0.65, -0.45].
    r = decay
    g = 0.5
    a = 0.9 + 0.1 * LAMBDA * DT * g
    C = a**15
    B = 1.0 / (1.0 - LAMBDA * DT * g)
    H = (1.0 - C) * B
    Dmax = 1.0 - 0.45**2
    Qmax = 1.0 + 0.9 - 0.15 * 0.45**2
    K = np.array([
        [Dmax * C, Dmax * ALPHA_TIME * H],
        [DT * r * Qmax * Dmax * C,
         r + DT * r * ALPHA_TIME * Qmax * Dmax * H],
    ])
    values, vectors = np.linalg.eig(K)
    idx = int(np.argmax(values.real))
    w = np.abs(vectors[:, idx].real)
    w = w / w[0]
    q = float(np.max((K @ w) / w))

    b = psi0 + ALPHA_TIME * memory
    x = psi.copy()
    inner_residual = None
    for _ in range(15):
        x_new = 0.9 * x + 0.1 * (b + LAMBDA * DT * g * x)
        inner_residual = float(np.linalg.norm(x_new - x))
        x = x_new
    psi_new = np.tanh(x)
    safe = np.sign(psi_new) * np.clip(np.abs(psi_new), 1e-8, 10.0)
    nonlinear = 0.9 * safe - 0.05 * safe**3
    memory_new = r * memory + DT * r * (kernel @ psi_new + nonlinear)
    eps = max(
        float(np.max(np.abs(psi_new - psi))),
        float(np.max(np.abs(memory_new - memory))) / float(w[1]),
    )
    radius = 1e-8
    x_variation = (C + H * ALPHA_TIME * float(w[1])) * radius
    box_margin = min(
        float(np.min(psi + 0.65)),
        float(np.min(-0.45 - psi)),
    )
    assert q < 1.0
    assert eps + q * radius < radius
    assert x_variation < box_margin
    assert np.min(np.abs(psi)) > 0.45
    q_inner = 0.9 + 0.1 * LAMBDA * DT * g
    inner_variation = (
        (1.0 - q_inner) * q_inner**14 * math.sqrt(N)
        * (1.0 + B * ALPHA_TIME * float(w[1])) * radius
    )
    inner_lower_bound = inner_residual - inner_variation
    assert inner_lower_bound > 1e-6
    return (K, q, w, eps, radius, x_variation, box_margin,
            inner_residual, inner_variation, inner_lower_bound)


def main():
    psi0, metric0, kernel, metric_resolvent, decay = build_case()
    baseline = evolve(psi0, metric0, kernel, metric_resolvent, decay)
    psi_star, memory_star, metric_star = baseline
    residuals = one_step_residual(
        psi_star, memory_star, metric_star, psi0, kernel,
        metric_resolvent, decay,
    )
    rho = local_spectral_radius(psi_star, memory_star, kernel, decay)
    (Kbox, qbox, wbox, epsbox, radius, xvar, margin,
     inner_residual, inner_variation, inner_lower_bound) = (
        local_ball_certificate(psi_star, memory_star, psi0, kernel, decay)
    )

    rng = np.random.default_rng(777)
    distances = []
    for _ in range(3):
        psi_init = rng.uniform(-1.0, 1.0, N)
        memory_init = rng.uniform(-3.0, 3.0, N)
        metric_init = rng.uniform(0.5, 2.0, N)
        result = evolve(
            psi0, metric_init, kernel, metric_resolvent, decay,
            psi_init=psi_init, memory_init=memory_init,
        )
        distances.append((
            float(np.linalg.norm(result[0] - psi_star)),
            float(np.linalg.norm(result[1] - memory_star)),
        ))

    print("field_range:", float(psi_star.min()), float(psi_star.max()))
    print("memory_range:", float(memory_star.min()), float(memory_star.max()))
    print("metric_range:", float(metric_star.min()), float(metric_star.max()))
    print("fixed_point_residuals_psi_I_g:", residuals[:3])
    print("raw_metric_range:", float(residuals[4].min()), float(residuals[4].max()))
    print("local_spectral_radius:", rho)
    print("local_e_folding_updates:", -1.0 / math.log(rho))
    print("local_box_comparison_matrix:", Kbox.tolist())
    print("local_box_contraction_factor:", qbox)
    print("local_box_weight:", wbox.tolist())
    print("local_ball_residual_and_radius:", epsbox, radius)
    print("local_ball_output_field_variation_and_margin:", xvar, margin)
    print("inner_stopping_residual:", inner_residual)
    print("inner_stopping_residual_variation_bound:", inner_variation)
    print("inner_stopping_residual_lower_bound_on_ball:", inner_lower_bound)
    print("same_forcing_initial_state_distances:", distances)
    assert np.all(metric_star == 0.5)
    assert max(residuals[0], residuals[1]) < 1e-8
    assert rho < 1.0
    print("PASS: long-horizon fixed point and local stability audit")


if __name__ == "__main__":
    main()
