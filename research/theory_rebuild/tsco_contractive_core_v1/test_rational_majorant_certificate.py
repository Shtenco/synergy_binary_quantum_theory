from fractions import Fraction
import numpy as np
from rational_majorant_certificate import build_certificate, exact_weighted_row_ratios


def test_exact_rational_row_inequalities():
    A = np.array([[0.2, 0.1], [0.05, 0.3]], dtype=float)
    w = [Fraction(1, 1), Fraction(2, 1)]
    ratios = exact_weighted_row_ratios(A, w)
    assert ratios[0] == Fraction.from_float(0.2) + 2*Fraction.from_float(0.1)
    assert ratios[1] == Fraction.from_float(0.05)/2 + Fraction.from_float(0.3)


def test_strong_coupling_center_has_rational_margin():
    cert = build_certificate()
    assert cert["dimension"] == 63
    assert cert["rational_center_bound_decimal"] < 0.95
    assert cert["minimum_row_uncertainty_budget_decimal"] > 0.0
    assert float(Fraction(cert["minimum_weight"])) > 0.0
