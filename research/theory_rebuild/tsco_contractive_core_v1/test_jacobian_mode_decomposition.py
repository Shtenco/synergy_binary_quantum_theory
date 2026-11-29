import numpy as np

from analytic_coupled_jacobian import analytic_jacobian, iterate_fixed_point
from jacobian_mode_decomposition import dominant_mode_report


def test_jacobian_has_exact_structural_zero_blocks():
    n = 16
    forcing = 4.0*np.sin(2.0*np.pi*np.arange(n)/n)
    state = iterate_fixed_point(forcing)
    J = analytic_jacobian(state, forcing)
    # Block order is (psi, memory, metric field, log metric).
    assert np.count_nonzero(J[n:2*n, 2*n:3*n]) == 0
    assert np.count_nonzero(J[2*n:3*n, n:2*n]) == 0
    assert np.count_nonzero(J[3*n:, n:3*n]) == 0
    assert np.count_nonzero(J[3*n:, 3*n:]) == 0


def test_dominant_mode_is_uniform_metric_relaxation_mode():
    report = dominant_mode_report()
    assert abs(report["dominant_modulus"] - 25.0/28.0) < 1e-7
    assert report["metric_field_fraction"] > 0.999
    assert report["metric_field_constant_mode_fraction"] > 0.999999
    assert abs(report["eigenvalue_shift_from_uniform_relaxation"]) < 1e-7
