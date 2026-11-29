#!/usr/bin/env python3
"""1-D periodic-grid verification of the O(h^2) continuum theorem."""
import numpy as np


def continuum_profile(x, sigma=0.3):
    s, amp = 0.25, 0.12
    k = 2.0*np.pi
    psi = s + amp*np.cos(k*x)
    ppsi = s + amp/(1.0 + sigma*k*k)*np.cos(k*x)
    memory = ppsi + 0.1*np.tanh(psi)

    # Fourier solution of (alpha*(-Delta)+m)(g-1)=lambda*kappa*psi^2.
    alpha, m, lam, kappa = 0.2, 1.2, 0.2, 0.1
    c0 = s*s + amp*amp/2.0
    c1 = 2.0*s*amp
    c2 = amp*amp/2.0
    metric = 1.0 + lam*kappa*(
        c0/m
        + c1/(alpha*k*k + m)*np.cos(k*x)
        + c2/(alpha*(2*k)**2 + m)*np.cos(2*k*x)
    )
    forcing = np.arctanh(psi) - 0.2*ppsi - 0.05*memory - 0.02*(metric-1.0)
    return psi, memory, metric, forcing


def solve_grid(n, iterations=1000, sigma=0.3):
    h = 1.0/n
    L = np.zeros((n, n))
    for i in range(n):
        L[i, i] = 2.0/(h*h)
        L[i, (i-1) % n] -= 1.0/(h*h)
        L[i, (i+1) % n] -= 1.0/(h*h)
    eye = np.eye(n)
    P = np.linalg.solve(eye + sigma*L, eye)
    R = np.linalg.solve(eye + 0.1*(0.2*L + 1.2*eye), eye)

    x = np.arange(n)/n
    psi_ref, memory_ref, metric_ref, forcing = continuum_profile(x, sigma)
    psi = np.zeros(n)
    memory = np.zeros(n)
    metric = np.ones(n)

    for _ in range(iterations):
        psi_new = np.tanh(0.2*(P@psi) + 0.05*memory
                          + 0.02*(metric-1.0) + forcing)
        memory_new = 0.8*memory + 0.2*(P@psi + 0.1*np.tanh(psi))
        metric_new = R@metric + 0.1*1.2*(R@(1.0 + (0.2*0.1/1.2)*psi**2))
        psi, memory, metric = psi_new, memory_new, metric_new

    err = max(
        np.max(np.abs(psi-psi_ref)),
        np.max(np.abs(memory-memory_ref))/2.3661,
        np.max(np.abs(metric-metric_ref))/28.7339,
    )
    return float(err)


def main():
    errors = {n: solve_grid(n) for n in (16, 32, 64, 128)}
    ratios = [errors[n]/errors[2*n] for n in (16, 32, 64)]
    # The asymptotic second-order regime should give a ratio near four.
    assert all(3.8 < ratio < 4.2 for ratio in ratios), (errors, ratios)
    print("grid_errors:", errors)
    print("successive_error_ratios:", ratios)
    print("PASS: observed second-order convergence on periodic 1-D grids")


if __name__ == "__main__":
    main()
