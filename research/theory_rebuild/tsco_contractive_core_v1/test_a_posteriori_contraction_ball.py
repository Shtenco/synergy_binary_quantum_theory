from fractions import Fraction
import pytest

from a_posteriori_contraction_ball import (
    verify_ball_certificate,
    verify_weighted_jacobian_bound,
)


def test_exact_weighted_jacobian_bound():
    w = [Fraction(1), Fraction(2)]
    A = [[Fraction(1, 5), Fraction(1, 20)],
         [Fraction(1, 10), Fraction(1, 4)]]
    assert verify_weighted_jacobian_bound(w, A, Fraction(1, 2)) < Fraction(1, 2)


def test_exact_contraction_ball_invariance():
    w = [Fraction(1), Fraction(2)]
    C = [[Fraction(1, 5), Fraction(1, 20)],
         [Fraction(1, 10), Fraction(1, 4)]]
    E = [[Fraction(1, 100), Fraction(0)],
         [Fraction(0), Fraction(1, 100)]]
    residual = [Fraction(1, 1000), Fraction(1, 1000)]
    result = verify_ball_certificate(
        w, residual, C, E, Fraction(1, 10), Fraction(1, 2)
    )
    assert result["q_box"] < Fraction(1, 2)
    assert result["self_map_margin"] > 0


def test_ball_rejects_failed_self_mapping():
    w = [Fraction(1)]
    C = [[Fraction(1, 2)]]
    E = [[Fraction(0)]]
    with pytest.raises(ArithmeticError):
        verify_ball_certificate(
            w, [Fraction(1, 1)], C, E,
            Fraction(1, 10), Fraction(3, 4)
        )
