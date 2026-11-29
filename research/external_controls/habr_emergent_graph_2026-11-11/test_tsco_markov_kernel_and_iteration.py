#!/usr/bin/env python3
"""Regression for the TSCO positive Markov kernel and affine inner solver."""

import math


def path_distances(n):
    return [[abs(i - j) for j in range(n)] for i in range(n)]


def build_kernel(distances):
    n = len(distances)
    weights = [
        [
            math.exp(-distances[i][j] / 3.0)
            * (1.0 + 0.2 * math.cos(0.3 * distances[i][j]))
            for j in range(n)
        ]
        for i in range(n)
    ]
    rows = [sum(row) for row in weights]
    transition = [
        [weights[i][j] / rows[i] for j in range(n)]
        for i in range(n)
    ]
    return weights, rows, transition


def main():
    # Positive symmetric W on a connected but irregular path graph.
    distances = path_distances(5)
    weights, rows, p = build_kernel(distances)
    n = len(p)

    assert all(weights[i][j] > 0 for i in range(n) for j in range(n))
    assert all(
        abs(weights[i][j] - weights[j][i]) < 1e-14
        for i in range(n) for j in range(n)
    )
    assert all(
        abs(sum(p[i]) - 1.0) < 1e-14
        for i in range(n)
    )
    assert all(value > 0.0 for row in p for value in row)

    # Reversibility: r_i P_ij = W_ij = r_j P_ji.
    assert all(
        abs(rows[i] * p[i][j] - rows[j] * p[j][i]) < 1e-13
        for i in range(n) for j in range(n)
    )

    # It is not a Euclidean unitary matrix: columns are not orthonormal.
    gram = [
        [
            sum(p[k][i] * p[k][j] for k in range(n))
            for j in range(n)
        ]
        for i in range(n)
    ]
    deviation = max(
        abs(gram[i][j] - (1.0 if i == j else 0.0))
        for i in range(n) for j in range(n)
    )
    assert deviation > 1e-3

    # Exact source-default contraction envelope for the affine inner loop.
    d = 0.1
    lam = 0.05
    dt = 0.005
    q_min = 1 - d + d * lam * dt * 0.7
    q_max = 1 - d + d * lam * dt * 1.3
    q15 = q_max ** 15
    steps = math.ceil(math.log(1e-6) / math.log(q_max))
    assert abs(q_min - 0.9000175) < 1e-15
    assert abs(q_max - 0.9000325) < 1e-15
    assert q15 > 0.20
    assert steps == 132

    # The source's linspace(0, T*dt, T) has T*dt/(T-1) spacing.
    T = 300
    declared_dt = 0.005
    actual_h = T * declared_dt / (T - 1)
    assert actual_h > declared_dt
    assert abs(actual_h - 0.005016722408026756) < 1e-15

    print("PASS")
    print(f"positive_stochastic_kernel=PASS; reversibility=PASS")
    print(f"euclidean_unitarity=FALSE; max_gram_deviation={deviation:.12g}")
    print(f"q_range=[{q_min:.7f},{q_max:.7f}]")
    print(f"q_max^15={q15:.12f}; iterations_for_1e-6={steps}")
    print(f"linspace_spacing={actual_h:.15f}; declared_dt={declared_dt}")


if __name__ == "__main__":
    main()
