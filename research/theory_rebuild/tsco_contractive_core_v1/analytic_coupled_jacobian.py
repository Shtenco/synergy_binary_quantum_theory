#!/usr/bin/env python3
"""Analytic Jacobian and numerical Lyapunov diagnostic for the coupled metric map.

The derivative is analytic; the fixed point, matrix arithmetic, and Lyapunov
solve use floating-point arithmetic. This is not an interval proof.
"""
import numpy as np
from scipy.linalg import solve_discrete_lyapunov


def pack_state(state):
    psi, memory, metric_field, lengths = state
    return np.concatenate((psi, memory, metric_field,
                           np.log(lengths[:-1] / lengths[-1])))


def unpack_state(vector, n):
    psi = vector[:n]
    memory = vector[n:2*n]
    metric_field = vector[2*n:3*n]
    logits = np.concatenate((vector[3*n:], [0.0]))
    logits -= np.max(logits)
    lengths = np.exp(logits)
    lengths /= lengths.sum()
    return psi, memory, metric_field, lengths


def iterate_fixed_point(forcing, q0=0.01, chi=10.0, theta=0.05,
                        iterations=300):
    from coupled_metric_core import coupled_step
    n = forcing.size
    state = (np.zeros(n), np.zeros(n), np.ones(n), np.full(n, 1.0/n))
    for _ in range(iterations):
        state = coupled_step(*state, forcing, q0=q0, chi=chi, theta=theta)
    return state


def _laplacian_data(lengths):
    n = lengths.size
    mass = 0.5 * (lengths + np.roll(lengths, 1))
    stiffness = np.zeros((n, n))
    incidence = []
    for i, length in enumerate(lengths):
        b = np.zeros(n)
        b[i] = 1.0
        b[(i + 1) % n] = -1.0
        incidence.append(b)
        stiffness += np.outer(b, b) / length
    laplacian = stiffness / mass[:, None]
    return laplacian, mass, incidence


def analytic_jacobian(state, forcing, q0=0.01, chi=10.0, theta=0.05,
                      sigma=0.3, eta=0.1, alpha=0.2,
                      mu=1.0, lam=0.2, kappa=0.1,
                      a=0.2, b=0.05, c=0.02, r=0.8, delta=0.1):
    """Exact derivative formula evaluated in (psi,I,g,log(length_i/length_n))."""
    psi, memory, metric_field, lengths = state
    n = psi.size
    dimension = 4*n - 1
    L, mass, incidence = _laplacian_data(lengths)
    eye = np.eye(n)
    P = np.linalg.solve(eye + sigma*L, eye)
    m = mu + lam
    R = np.linalg.solve(eye + eta*(alpha*L + m*eye), eye)
    hfield = 1.0 + (lam*kappa/m)*psi**2

    edge_gradient = np.roll(psi, -1) - psi
    loads = q0 + chi*edge_gradient**2
    A = loads/lengths**3 + theta/lengths**2

    J = np.zeros((dimension, dimension))
    preactivation = a*(P @ psi) + b*memory + c*(metric_field-1.0) + forcing
    field_slope = 1.0 - np.tanh(preactivation)**2
    memory_slope = 1.0 - np.tanh(psi)**2

    for column in range(dimension):
        dpsi = np.zeros(n)
        dmemory = np.zeros(n)
        dmetric = np.zeros(n)
        dlogits = np.zeros(n-1)
        if column < n:
            dpsi[column] = 1.0
        elif column < 2*n:
            dmemory[column-n] = 1.0
        elif column < 3*n:
            dmetric[column-2*n] = 1.0
        else:
            dlogits[column-3*n] = 1.0

        # Softmax differential: d ell_i = ell_i (dz_i - sum_j ell_j dz_j).
        dz_full = np.concatenate((dlogits, [0.0]))
        dlengths = lengths*(dz_full - np.dot(lengths, dz_full))
        dmass = 0.5*(dlengths + np.roll(dlengths, 1))

        # L = M_mass^{-1} K, with K=sum_i b_i b_i^T / ell_i.
        dstiffness = np.zeros((n, n))
        for i in range(n):
            dstiffness += (
                -dlengths[i]/lengths[i]**2
            ) * np.outer(incidence[i], incidence[i])
        dL = dstiffness/mass[:, None] - (dmass/mass)[:, None]*L

        dP = -P @ (sigma*dL) @ P
        dR = -R @ (eta*alpha*dL) @ R

        dpsi_next = field_slope * (
            a*(P @ dpsi + dP @ psi) + b*dmemory + c*dmetric
        )
        dmemory_next = r*dmemory + (1-r)*(
            P @ dpsi + dP @ psi + delta*memory_slope*dpsi
        )
        dhfield = (2*lam*kappa/m)*psi*dpsi
        dmetric_next = (
            dR @ metric_field + R @ dmetric
            + eta*m*(dR @ hfield + R @ dhfield)
        )

        # Differentiate the KKT equations:
        # Lambda = q_i/(2 ell_i^2) + theta/ell_i, sum_i ell_i=1.
        dedge_gradient = np.roll(dpsi, -1) - dpsi
        dloads = 2*chi*edge_gradient*dedge_gradient
        bload = dloads/(2*lengths**2)
        dLambda = np.sum(bload/A)/np.sum(1.0/A)
        dlengths_next = (bload - dLambda)/A
        dlogits_next = (
            dlengths_next[:-1]/lengths[:-1]
            - dlengths_next[-1]/lengths[-1]
        )

        J[:, column] = np.concatenate((
            dpsi_next, dmemory_next, dmetric_next, dlogits_next
        ))
    return J


def finite_difference_jacobian(state, forcing, q0=0.01, chi=10.0,
                               theta=0.05, step_size=2e-6):
    from coupled_metric_core import coupled_step
    y = pack_state(state)
    n = forcing.size

    def mapped(vector):
        x = unpack_state(vector, n)
        return pack_state(coupled_step(
            *x, forcing, q0=q0, chi=chi, theta=theta
        ))

    J = np.empty((y.size, y.size))
    for j in range(y.size):
        h = step_size*max(1.0, abs(y[j]))
        direction = np.zeros_like(y)
        direction[j] = h
        J[:, j] = (mapped(y+direction)-mapped(y-direction))/(2*h)
    return J


def lyapunov_diagnostic(jacobian):
    """Return H solving J.T H J - H = -I, in floating-point arithmetic."""
    H = solve_discrete_lyapunov(jacobian.T, np.eye(jacobian.shape[0]))
    H = 0.5*(H+H.T)
    residual = jacobian.T @ H @ jacobian - H + np.eye(H.shape[0])
    return {
        "H": H,
        "min_eigenvalue_H": float(np.linalg.eigvalsh(H)[0]),
        "max_eigenvalue_H": float(np.linalg.eigvalsh(H)[-1]),
        "lyapunov_residual_2norm": float(np.linalg.norm(residual, 2)),
        "condition_number_H": float(np.linalg.cond(H)),
    }


def main():
    n = 16
    forcing = 4.0*np.sin(2.0*np.pi*np.arange(n)/n)
    state = iterate_fixed_point(forcing)
    J = analytic_jacobian(state, forcing)
    Jfd = finite_difference_jacobian(state, forcing)
    eig_moduli = np.abs(np.linalg.eigvals(J))
    certificate = lyapunov_diagnostic(J)
    print("metric_contrast:", float(state[3].max()/state[3].min()))
    print("fixed_point_residual_inf:", float(np.max(np.abs(
        pack_state(__import__("coupled_metric_core").coupled_step(
            *state, forcing, q0=0.01, chi=10.0
        )) - pack_state(state)
    ))))
    print("analytic_spectral_radius:", float(eig_moduli.max()))
    print("analytic_vs_finite_difference_max_abs:",
          float(np.max(np.abs(J-Jfd))))
    print("analytic_vs_finite_difference_relative_frobenius:",
          float(np.linalg.norm(J-Jfd)/np.linalg.norm(J)))
    print("lyapunov_min_eigenvalue_H:", certificate["min_eigenvalue_H"])
    print("lyapunov_max_eigenvalue_H:", certificate["max_eigenvalue_H"])
    print("lyapunov_residual_2norm:", certificate["lyapunov_residual_2norm"])
    print("lyapunov_condition_number_H:", certificate["condition_number_H"])


if __name__ == "__main__":
    main()
