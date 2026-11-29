#!/usr/bin/env python3
"""Decompose the dominant local mode of the strong-coupling Jacobian."""
import numpy as np

from analytic_coupled_jacobian import analytic_jacobian, iterate_fixed_point


def dominant_mode_report():
    n = 16
    forcing = 4.0*np.sin(2.0*np.pi*np.arange(n)/n)
    state = iterate_fixed_point(forcing)
    J = analytic_jacobian(state, forcing)
    values, vectors = np.linalg.eig(J)
    index = int(np.argmax(np.abs(values)))
    value = values[index]
    vector = vectors[:, index]
    norm = np.linalg.norm(vector)
    components = {
        "field_psi_fraction": float(np.linalg.norm(vector[:n])/norm),
        "memory_fraction": float(np.linalg.norm(vector[n:2*n])/norm),
        "metric_field_fraction": float(np.linalg.norm(vector[2*n:3*n])/norm),
        "log_metric_fraction": float(np.linalg.norm(vector[3*n:])/norm),
    }
    g = vector[2*n:3*n]
    constant = np.ones(n, dtype=complex)/np.sqrt(n)
    components["metric_field_constant_mode_fraction"] = float(
        abs(np.vdot(constant, g))/np.linalg.norm(g)
    )
    rho0 = 1.0/(1.0+0.1*(1.0+0.2))
    return {
        "dominant_eigenvalue": [float(value.real), float(value.imag)],
        "dominant_modulus": float(abs(value)),
        "uncoupled_uniform_metric_relaxation": rho0,
        "eigenvalue_shift_from_uniform_relaxation": float(value.real-rho0),
        **components,
    }


if __name__ == "__main__":
    for key, value in dominant_mode_report().items():
        print(f"{key}: {value}")
