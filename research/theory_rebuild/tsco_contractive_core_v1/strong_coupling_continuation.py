#!/usr/bin/env python3
"""Numerical continuation and positive weighted-norm diagnostics.

This is exploratory floating-point evidence. It is not an interval proof.
"""
import numpy as np
from coupled_metric_core import coupled_step
from analytic_coupled_jacobian import analytic_jacobian, pack_state

def continue_branch(forcing, q0, chi_values, theta=0.05,
                    max_iterations=2000, tolerance=2e-13):
    n = forcing.size
    state = (np.zeros(n), np.zeros(n), np.ones(n), np.full(n, 1.0/n))
    rows = []
    for chi in chi_values:
        for iteration in range(1, max_iterations + 1):
            nxt = coupled_step(*state, forcing, q0=q0, chi=float(chi), theta=theta)
            residual = float(np.max(np.abs(pack_state(nxt)-pack_state(state))))
            state = nxt
            if residual <= tolerance:
                break
        J = analytic_jacobian(state, forcing, q0=q0, chi=float(chi), theta=theta)
        rho = float(np.max(np.abs(np.linalg.eigvals(J))))
        A = np.abs(J)
        eig_A, vec_A = np.linalg.eig(A)
        idx = int(np.argmax(eig_A.real))
        w = np.abs(vec_A[:, idx].real)
        w /= np.max(w)
        ratios = (A @ w) / w
        rows.append({
            "chi": float(chi), "iterations": iteration,
            "fixed_point_residual_inf": residual,
            "metric_contrast": float(state[3].max()/state[3].min()),
            "jacobian_spectral_radius": rho,
            "absolute_jacobian_perron_radius": float(eig_A[idx].real),
            "perron_weighted_inf_bound": float(ratios.max()),
            "perron_weight_min": float(w.min()),
            "perron_weight_max": float(w.max()),
            "perron_weights": w, "state": state, "jacobian": J,
        })
    return rows

def dominant_mode_summary(row, n):
    vals, vecs = np.linalg.eig(row["jacobian"])
    idx = int(np.argmax(np.abs(vals)))
    v = vecs[:, idx]
    blocks = (np.linalg.norm(v[:n]), np.linalg.norm(v[n:2*n]),
              np.linalg.norm(v[2*n:3*n]), np.linalg.norm(v[3*n:]))
    g = v[2*n:3*n]
    alignment = abs(np.vdot(np.ones(n)/np.sqrt(n), g))/np.linalg.norm(g)
    return {"dominant_eigenvalue": vals[idx],
            "block_norms_psi_memory_metric_loglength": blocks,
            "metric_constant_mode_alignment": float(alignment)}

def main():
    n = 16
    forcing = 4.0*np.sin(2.0*np.pi*np.arange(n)/n)
    values = (0.0, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0,
              30.0, 100.0, 300.0, 1000.0)
    rows = continue_branch(forcing, q0=0.01, chi_values=values)
    for x in rows:
        print(x["chi"], x["iterations"], x["fixed_point_residual_inf"],
              x["metric_contrast"], x["jacobian_spectral_radius"],
              x["absolute_jacobian_perron_radius"],
              x["perron_weighted_inf_bound"])
    print("chi=10 dominant mode:", dominant_mode_summary(rows[7], n))

if __name__ == "__main__":
    main()
