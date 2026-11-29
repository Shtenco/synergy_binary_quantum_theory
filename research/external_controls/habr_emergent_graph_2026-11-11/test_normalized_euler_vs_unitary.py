#!/usr/bin/env python3
"""Check normalized Euler is not the exact unitary exponential on superpositions."""

import cmath
import math


def main():
    dt = 0.01
    energies = (0.0, 10.0)

    # Initial normalized equal superposition in two energy eigenspaces.
    psi = (1 / math.sqrt(2), 1 / math.sqrt(2))

    # Exact exponential: relative phase is -(E1-E0)dt.
    exact_relative_phase = -(energies[1] - energies[0]) * dt

    # Euler followed by global norm normalization. Both components acquire
    # factors 1 - i E_j dt; normalization does not change their relative phase.
    factors = [1 - 1j * e * dt for e in energies]
    euler_relative_phase = cmath.phase(factors[1]) - cmath.phase(factors[0])

    discrepancy = abs(exact_relative_phase - euler_relative_phase)
    expected = 0.1 - math.atan(0.1)
    assert abs(discrepancy - expected) < 1e-14
    assert discrepancy > 3.3e-4

    # The pre-normalization Euler Gram factor is I + dt^2 H^2,
    # not I for a nonzero energy.
    norm_factor_high = abs(factors[1]) ** 2
    assert abs(norm_factor_high - (1 + (10 * dt) ** 2)) < 1e-14
    assert norm_factor_high > 1.0

    # Over 100 repeated steps the relative phase discrepancy accumulates.
    accumulated = 100 * discrepancy
    assert 0.033 < accumulated < 0.034

    print("PASS")
    print(f"one_step_relative_phase_error={discrepancy:.12f} rad")
    print(f"100_step_relative_phase_error={accumulated:.12f} rad")
    print(f"high_energy_Euler_norm_squared_factor={norm_factor_high:.8f}")
    print("normalized_Euler_is_exact_unitary=FALSE")


if __name__ == "__main__":
    main()
