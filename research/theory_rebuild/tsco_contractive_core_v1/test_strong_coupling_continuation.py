import numpy as np

from strong_coupling_continuation import continue_branch, dominant_mode_summary


def test_strong_branch_and_positive_majorant():
    n = 16
    forcing = 4.0*np.sin(2.0*np.pi*np.arange(n)/n)
    rows = continue_branch(forcing, q0=0.01, chi_values=(0.01, 1.0, 10.0))
    assert len(rows) == 3
    for row in rows:
        assert row["fixed_point_residual_inf"] < 1e-10
        assert row["jacobian_spectral_radius"] < 1.0
        assert row["absolute_jacobian_perron_radius"] < 1.0
        assert row["perron_weighted_inf_bound"] < 1.0
        assert row["perron_weight_min"] > 0.0
    assert rows[-1]["metric_contrast"] > 20.0


def test_dominant_mode_is_uniform_metric_response_at_reference_point():
    n = 16
    forcing = 4.0*np.sin(2.0*np.pi*np.arange(n)/n)
    row = continue_branch(forcing, q0=0.01, chi_values=(10.0,))[-1]
    summary = dominant_mode_summary(row, n)
    assert summary["metric_constant_mode_alignment"] > 0.99999
    assert summary["block_norms_psi_memory_metric_loglength"][2] > 0.99
