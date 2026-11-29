#!/usr/bin/env python3
"""Regression checks for TSCO on irregular reversible weighted graphs."""
import numpy as np


def make_graph(n, seed):
    rng = np.random.default_rng(seed)
    mass = np.exp(rng.normal(0.0, 1.0, n))
    mass /= mass.sum()

    conductance = rng.uniform(0.0, 1.0, (n, n))
    conductance = 0.5 * (conductance + conductance.T)
    mask = np.triu(rng.random((n, n)) < 0.18, 1)
    mask = mask + mask.T
    conductance *= mask

    # A positive weighted cycle backbone guarantees connectivity.
    for i in range(n):
        j = (i + 1) % n
        conductance[i, j] += 0.5
        conductance[j, i] += 0.5

    degree = conductance.sum(axis=1)
    laplacian = np.diag(1.0 / mass) @ (np.diag(degree) - conductance)
    return mass, laplacian


def solve_operators(laplacian):
    n = laplacian.shape[0]
    eye = np.eye(n)
    P = np.linalg.solve(eye + 0.3 * laplacian, eye)
    R = np.linalg.solve(eye + 0.1 * (0.2 * laplacian + 1.2 * eye), eye)
    return P, R


def update(state, forcing, P, R):
    psi, memory, metric = state
    psi_next = np.tanh(0.2 * (P @ psi) + 0.05 * memory
                       + 0.02 * (metric - 1.0) + forcing)
    memory_next = 0.8 * memory + 0.2 * (P @ psi + 0.1 * np.tanh(psi))
    metric_next = (R @ metric
                   + 0.1 * 1.2 * (R @ (1.0 + (0.2 * 0.1 / 1.2) * psi**2)))
    return psi_next, memory_next, metric_next


def weighted_norm(x, mass):
    return float(np.sqrt(np.dot(mass, x * x)))


def block_norm(state, mass):
    return max(weighted_norm(state[0], mass),
               weighted_norm(state[1], mass) / 2.3661,
               weighted_norm(state[2], mass) / 28.7339)


def check_graph(n, seed):
    rng = np.random.default_rng(seed + 1000)
    mass, L = make_graph(n, seed)
    P, R = solve_operators(L)

    # Reversibility/self-adjointness and Markov-resolvent checks.
    sqrt_mass = np.sqrt(mass)
    symmetric_L = sqrt_mass[:, None] * L / sqrt_mass[None, :]
    assert np.max(np.abs(symmetric_L - symmetric_L.T)) < 1e-9
    assert np.linalg.eigvalsh(symmetric_L).min() > -1e-8
    assert P.min() > -1e-9 and R.min() > -1e-9
    assert np.max(np.abs(P.sum(axis=1) - 1.0)) < 1e-8
    assert np.max(np.abs(R.sum(axis=1) - 1.0 / 1.12)) < 1e-8

    forcing = rng.normal(0.0, 0.15, n)
    X = (rng.uniform(-1, 1, n),
         rng.uniform(-1.1, 1.1, n),
         rng.uniform(0.8, 1.2, n))
    Y = (rng.uniform(-1, 1, n),
         rng.uniform(-1.1, 1.1, n),
         rng.uniform(0.8, 1.2, n))

    TX = update(X, forcing, P, R)
    TY = update(Y, forcing, P, R)
    difference = tuple(a - b for a, b in zip(TX, TY))
    initial_difference = tuple(a - b for a, b in zip(X, Y))
    ratio = block_norm(difference, mass) / block_norm(initial_difference, mass)
    assert ratio <= 0.893 + 1e-10

    assert np.max(np.abs(TX[0])) <= 1.0
    assert np.max(np.abs(TX[1])) <= 1.1 + 1e-10
    assert np.min(TX[2]) >= 0.8 - 1e-10
    assert np.max(TX[2]) <= 1.2 + 1e-10

    # Two independent starts converge to the same numerical fixed point.
    state_a = X
    state_b = Y
    for _ in range(700):
        state_a = update(state_a, forcing, P, R)
        state_b = update(state_b, forcing, P, R)
    separation = block_norm(tuple(a - b for a, b in zip(state_a, state_b)), mass)
    assert separation < 1e-12
    return ratio, separation


def main():
    results = []
    for n, seed in ((12, 11), (25, 12), (50, 13), (100, 14)):
        results.append((n, *check_graph(n, seed)))
    print("n, observed_one_step_ratio, final_two_start_separation")
    for row in results:
        print(*row)
    print("PASS: irregular reversible weighted graph checks")


if __name__ == "__main__":
    main()
