import numpy as np

from analytic_coupled_jacobian import (
    analytic_jacobian,
    finite_difference_jacobian,
    iterate_fixed_point,
    lyapunov_diagnostic,
    pack_state,
)
from coupled_metric_core import coupled_step


def _instance():
    n = 16
    forcing = 4.0*np.sin(2.0*np.pi*np.arange(n)/n)
    return forcing, iterate_fixed_point(forcing)


def test_analytic_jacobian_matches_complete_map_finite_difference():
    forcing, state = _instance()
    J = analytic_jacobian(state, forcing)
    J_fd = finite_difference_jacobian(state, forcing, step_size=2e-6)
    relative_error = np.linalg.norm(J-J_fd)/np.linalg.norm(J)
    assert relative_error < 2e-7
    assert np.max(np.abs(J-J_fd)) < 1e-6


def test_strongly_nonuniform_fixed_point_has_subunit_analytic_spectral_radius():
    forcing, state = _instance()
    residual = pack_state(coupled_step(
        *state, forcing, q0=0.01, chi=10.0
    )) - pack_state(state)
    assert np.max(np.abs(residual)) < 1e-10
    assert state[3].max()/state[3].min() > 20.0
    J = analytic_jacobian(state, forcing)
    radius = np.max(np.abs(np.linalg.eigvals(J)))
    assert radius < 0.9


def test_floating_point_discrete_lyapunov_witness_is_well_conditioned():
    forcing, state = _instance()
    J = analytic_jacobian(state, forcing)
    diagnostic = lyapunov_diagnostic(J)
    assert diagnostic["min_eigenvalue_H"] > 0.99
    assert diagnostic["lyapunov_residual_2norm"] < 1e-8
    assert diagnostic["condition_number_H"] < 400.0
