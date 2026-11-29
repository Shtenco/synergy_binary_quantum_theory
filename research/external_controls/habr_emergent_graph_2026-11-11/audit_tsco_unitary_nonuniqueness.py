#!/usr/bin/env python3
"""Regression: a norm-preserving K=6 graph update need not have a unique fixed state.

Uses only the Python standard library.
"""
from __future__ import annotations

import cmath

N = 10


def update(state):
    assert len(state) == N
    return [state[(v + 1) % N] for v in range(N)]


def norm2(state):
    return sum(abs(a) ** 2 + abs(b) ** 2 for a, b in state)


def main():
    e1 = [(1.0 + 0j, 0j) for _ in range(N)]
    e2 = [(0j, 1.0 + 0j) for _ in range(N)]
    assert update(e1) == e1
    assert update(e2) == e2

    probe = [
        (complex(v + 1, 2 * v - 3), complex(3 - v, v * v))
        for v in range(N)
    ]
    moved = update(probe)
    assert norm2(probe) == norm2(moved)

    phase = cmath.exp(0.371j)
    phased = [(phase * a, phase * b) for a, b in e1]
    assert update(phased) == phased

    neighbours = {
        v: {(v + d) % N for d in (-3, -2, -1, 1, 2, 3)}
        for v in range(N)
    }
    assert all(len(ns) == 6 for ns in neighbours.values())
    assert all((v + 1) % N in neighbours[v] for v in range(N))

    print("PASS: K=6 local graph; cyclic update is unitary.")
    print("PASS: two linearly independent nonzero fixed spinors.")
    print("PASS: continuous global-phase family of fixed states.")
    print(f"PASS: norm^2 preserved exactly ({norm2(probe):.1f}).")
    print("Conclusion: norm preservation alone does not imply unique TSCO state.")


if __name__ == "__main__":
    main()
