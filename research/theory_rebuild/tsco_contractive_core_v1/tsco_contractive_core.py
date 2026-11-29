#!/usr/bin/env python3
"""Reference implementation of the contractive finite-graph TSCO core."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Parameters:
    a: float = 0.2
    b: float = 0.05
    c: float = 0.02
    r: float = 0.8
    delta: float = 0.1
    eta: float = 0.1
    alpha: float = 0.2
    mu: float = 1.0
    lam: float = 0.2
    kappa: float = 0.1


WEIGHTS = np.array([1.0, 2.3661, 28.7339])
Q_CERTIFIED = 0.893


class ContractiveTSCO:
    def __init__(self, P, L, forcing):
        self.P = np.asarray(P, dtype=float)
        self.L = np.asarray(L, dtype=float)
        self.u = np.asarray(forcing, dtype=float)
        self.p = Parameters()
        params = self.p
        self.n = self.u.size
        if self.P.shape != (self.n, self.n) or self.L.shape != (self.n, self.n):
            raise ValueError("P, L and forcing dimensions do not match")
        if np.min(self.P) < -1e-13:
            raise ValueError("P must be nonnegative")
        if not np.allclose(self.P.sum(axis=1), 1.0, atol=1e-12):
            raise ValueError("P must be row-stochastic")
        if not np.allclose(self.L, self.L.T, atol=1e-12):
            raise ValueError("L must be symmetric")
        if not np.allclose(self.L @ np.ones(self.n), 0.0, atol=1e-11):
            raise ValueError("L must annihilate constants")
        offdiag = self.L - np.diag(np.diag(self.L))
        if np.max(offdiag) > 1e-12 or np.min(np.diag(self.L)) < -1e-12:
            raise ValueError("L must be a weighted graph Laplacian with nonnegative edge weights")
        m = params.mu + params.lam
        self.metric_matrix = (
            np.eye(self.n)
            + params.eta * (params.alpha * self.L + m * np.eye(self.n))
        )
        self.K = np.array([
            [params.a, params.b, params.c],
            [(1-params.r)*(1+params.delta), params.r, 0.0],
            [2*params.eta*params.lam*params.kappa/(1+params.eta*m),
             0.0, 1/(1+params.eta*m)]
        ])
        ratios = (self.K @ WEIGHTS) / WEIGHTS
        if np.max(ratios) >= Q_CERTIFIED:
            raise ValueError("parameter set does not satisfy the stored contraction certificate")

    def step(self, psi, memory, metric):
        p = self.p
        psi = np.asarray(psi, dtype=float)
        memory = np.asarray(memory, dtype=float)
        metric = np.asarray(metric, dtype=float)
        if any(x.shape != (self.n,) for x in (psi, memory, metric)):
            raise ValueError("state vector dimension mismatch")
        psi_next = np.tanh(p.a*(self.P @ psi) + p.b*memory
                           + p.c*(metric-1.0) + self.u)
        memory_next = p.r*memory + (1-p.r)*(self.P @ psi + p.delta*np.tanh(psi))
        rhs = metric + p.eta*(p.mu*np.ones(self.n)
              + p.lam*(np.ones(self.n) + p.kappa*psi**2))
        metric_next = np.linalg.solve(self.metric_matrix, rhs)
        return psi_next, memory_next, metric_next

    @staticmethod
    def in_domain(psi, memory, metric, atol=1e-12):
        return (
            np.max(np.abs(psi)) <= 1.0 + atol
            and np.max(np.abs(memory)) <= 1.1 + atol
            and np.min(metric) >= 0.8 - atol
            and np.max(metric) <= 1.2 + atol
        )

    @staticmethod
    def weighted_distance(x, y):
        return max(
            np.max(np.abs(x[0]-y[0])),
            np.max(np.abs(x[1]-y[1])) / WEIGHTS[1],
            np.max(np.abs(x[2]-y[2])) / WEIGHTS[2],
        )

    def iterate(self, state, steps):
        psi, memory, metric = (np.array(x, dtype=float, copy=True) for x in state)
        for _ in range(steps):
            psi, memory, metric = self.step(psi, memory, metric)
        return psi, memory, metric
