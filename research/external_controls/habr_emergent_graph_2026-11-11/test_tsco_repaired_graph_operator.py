#!/usr/bin/env python3
"""Finite K=6 spinor graph + shortcut + one-step memory proximal TSCO test.

Dependency-free numerical regression for the hypotheses in
TSCO_REPAIRED_EXISTENCE_UNIQUENESS_THEOREM.md. The graph is a concrete
finite weighted test fixture, not a claim to reproduce the article's
unspecified random small-world ensemble.
"""
from __future__ import annotations

import math

N = 10
ALPHA = 0.25
P_SHORTCUT = 1.0 / (6.0 * N ** (1.0 / 3.0))
KAPPA = 0.15
DELTA = 0.10
GAMMA = 0.5
MU = 1.0
DENOM = 1.0 + GAMMA * MU
DIM0 = 2 * N
DIM = 2 * DIM0


def norm2(x):
    return sum(abs(z) ** 2 for z in x)


def norm(x):
    return math.sqrt(norm2(x))


def c_operator(x):
    """C(psi,h)=(alpha*A6*psi + p*Q*psi + kappa*h, delta*psi)."""
    assert len(x) == DIM
    psi, history = x[:DIM0], x[DIM0:]
    out_psi = [0j] * DIM0
    out_history = [0j] * DIM0
    for v in range(N):
        for spin in range(2):
            idx = 2 * v + spin
            local = sum(
                psi[2 * ((v + shift) % N) + spin]
                for shift in (-3, -2, -1, 1, 2, 3)
            ) / 6.0
            shortcut = psi[2 * ((v + 5) % N) + spin]
            out_psi[idx] = (
                ALPHA * local
                + P_SHORTCUT * shortcut
                + KAPPA * history[idx]
            )
            out_history[idx] = DELTA * psi[idx]
    return out_psi + out_history


def proximal(z):
    # Phi(X)=MU/2 * ||X||^2, so prox_{GAMMA Phi}(z)=z/(1+GAMMA*MU).
    return [value / DENOM for value in z]


SOURCE = [
    complex(math.sin(i + 1), math.cos(2 * i + 1)) * 0.01
    for i in range(DIM)
]


def tsco(x):
    return proximal([a + b for a, b in zip(c_operator(x), SOURCE)])


def frobenius_bound():
    # ||C||_2 <= ||C||_F. There are DIM0*6 local entries of size 1/6,
    # DIM0 shortcut entries of size p, and two DIM0 identity blocks.
    local_frob2 = DIM0 * 6.0 / 36.0
    return math.sqrt(
        ALPHA**2 * local_frob2
        + DIM0 * P_SHORTCUT**2
        + DIM0 * KAPPA**2
        + DIM0 * DELTA**2
    )


def unitary_physical_shift(psi):
    """Separate norm-preserving cyclic shift on the physical spinor field."""
    return [
        psi[2 * ((v + 1) % N) + spin]
        for v in range(N)
        for spin in range(2)
    ]


def main():
    q = frobenius_bound() / DENOM
    assert q < 1.0

    # Check the graph really is 6-regular, with a distinct antipodal shortcut.
    for v in range(N):
        local = {(v + d) % N for d in (-3, -2, -1, 1, 2, 3)}
        assert len(local) == 6
        assert (v + 5) % N not in local

    # Empirical Lipschitz check against the analytic Frobenius certificate.
    x = [complex(math.sin(i), math.cos(3 * i)) for i in range(DIM)]
    y = [complex(math.cos(2 * i), math.sin(5 * i)) for i in range(DIM)]
    tx, ty = tsco(x), tsco(y)
    ratio = norm([a - b for a, b in zip(tx, ty)]) / norm(
        [a - b for a, b in zip(x, y)]
    )
    assert ratio <= q + 1e-12

    # Picard iteration from zero; the source gives a nontrivial equilibrium.
    state = [0j] * DIM
    deltas = []
    for _ in range(250):
        nxt = tsco(state)
        step = norm([a - b for a, b in zip(nxt, state)])
        deltas.append(step)
        state = nxt
        if step < 1e-13:
            break
    assert deltas[-1] < 1e-13
    assert all(
        deltas[i + 1] <= q * deltas[i] + 1e-12
        for i in range(len(deltas) - 1)
    )
    residual = norm([a - b for a, b in zip(tsco(state), state)])
    assert residual < 1e-12

    # The physical shift is unitary but not a strict contraction.
    psi = x[:DIM0]
    shifted = unitary_physical_shift(psi)
    assert math.isclose(norm2(psi), norm2(shifted), rel_tol=0.0, abs_tol=1e-10)
    constant = [1.0 + 0j, 0.0 + 0j] * N
    assert unitary_physical_shift(constant) == constant

    print("PASS: K=6 graph plus distinct antipodal shortcut.")
    print(f"PASS: ||C||_F upper bound={frobenius_bound():.12f}")
    print(f"PASS: proximal contraction certificate q={q:.12f}")
    print(f"PASS: observed Lipschitz ratio={ratio:.12f}")
    print(f"PASS: Picard steps={len(deltas)}, final step={deltas[-1]:.3e}")
    print(f"PASS: fixed-point residual={residual:.3e}")
    print("PASS: separate physical cyclic shift preserves norm and has fixed states.")


if __name__ == "__main__":
    main()
