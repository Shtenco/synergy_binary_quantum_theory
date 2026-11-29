#!/usr/bin/env python3
"""Explore a strongly nonuniform coupled fixed point and its local Jacobian.

This is a numerical diagnostic, not a computer-assisted proof.
"""
import numpy as np

from coupled_metric_core import coupled_step, joint_distance, select_separable_metric


def pack(state):
    psi, memory, metric_field, lengths = state
    logits = np.log(lengths[:-1] / lengths[-1])
    return np.concatenate((psi, memory, metric_field, logits))


def unpack(vector, n):
    psi = vector[:n]
    memory = vector[n:2*n]
    metric_field = vector[2*n:3*n]
    logits = np.concatenate((vector[3*n:], [0.0]))
    logits -= np.max(logits)
    lengths = np.exp(logits)
    lengths /= lengths.sum()
    return psi, memory, metric_field, lengths


def map_coordinates(vector, forcing, q0, chi, theta=0.05):
    n = forcing.size
    state = unpack(vector, n)
    next_state = coupled_step(
        *state, forcing, q0=q0, chi=chi, theta=theta
    )
    return pack(next_state)


def centered_jacobian(vector, forcing, q0, chi, step_size=1e-6):
    dimension = vector.size
    jacobian = np.empty((dimension, dimension))
    for column in range(dimension):
        h = step_size * max(1.0, abs(vector[column]))
        plus = vector.copy()
        minus = vector.copy()
        plus[column] += h
        minus[column] -= h
        jacobian[:, column] = (
            map_coordinates(plus, forcing, q0, chi)
            - map_coordinates(minus, forcing, q0, chi)
        ) / (2.0 * h)
    return jacobian


def iterate(state, forcing, q0, chi, count):
    for _ in range(count):
        state = coupled_step(*state, forcing, q0=q0, chi=chi)
    return state


def main():
    n = 16
    q0, chi, theta = 0.01, 10.0, 0.05
    grid = np.arange(n) / n
    forcing = 4.0 * np.sin(2.0 * np.pi * grid)

    initial = (
        np.zeros(n),
        np.zeros(n),
        np.ones(n),
        np.full(n, 1.0 / n),
    )
    fixed = iterate(initial, forcing, q0, chi, 300)
    fixed_vector = pack(fixed)
    residual = np.max(np.abs(
        map_coordinates(fixed_vector, forcing, q0, chi) - fixed_vector
    ))

    print("metric_contrast:", float(fixed[3].max() / fixed[3].min()))
    print("fixed_point_residual:", float(residual))

    # Multiple independent initial states: empirical basin check only.
    rng = np.random.default_rng(20261130)
    for seed in range(4):
        psi = rng.uniform(-1.0, 1.0, n)
        memory = rng.uniform(-1.1, 1.1, n)
        metric_field = rng.uniform(0.8, 1.2, n)
        lengths = rng.dirichlet(np.full(n, 0.5))
        candidate = iterate(
            (psi, memory, metric_field, lengths),
            forcing, q0, chi, 300
        )
        print(
            "initial_condition", seed,
            "distance:", joint_distance(candidate, fixed)
        )

    for h in (2e-5, 1e-5, 5e-6, 2e-6, 1e-6):
        jacobian = centered_jacobian(
            fixed_vector, forcing, q0, chi, step_size=h
        )
        radius = float(np.max(np.abs(np.linalg.eigvals(jacobian))))
        print("finite_difference_step:", h, "spectral_radius:", radius)


if __name__ == "__main__":
    main()
