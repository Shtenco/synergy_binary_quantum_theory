from fractions import Fraction
import pytest
from rational_interval_arithmetic import (
    RI, interval_matmul, matrix_inf_norm_upper,
    verify_inverse_neumann, interval_matvec
)


def test_exact_outward_arithmetic_and_square():
    x = RI(Fraction(-1, 3), Fraction(1, 2))
    assert x.square() == RI(0, Fraction(1, 4))
    assert (x + RI(1, 3, )).lo == 0
    assert (x * RI(-2, 3)).lo == Fraction(-1, 3)


def test_matrix_product_contains_all_endpoint_products():
    A = [[RI(1, 2), RI(-1, 1)]]
    B = [[RI(2, 3)], [RI(4, 5)]]
    out = interval_matmul(A, B)[0][0]
    assert out.lo <= Fraction(1, 1) + Fraction(-4, 1)
    assert out.hi >= Fraction(1, 1) + Fraction(5, 1)


def test_neumann_inverse_certificate_for_near_identity_family():
    A = [[RI(Fraction(99, 100), Fraction(101, 100)), RI(0)],
         [RI(0), RI(Fraction(199, 200), Fraction(201, 200))]]
    R = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    result = verify_inverse_neumann(R, A)
    assert result["eta"] == Fraction(1, 100)
    assert result["inverse_neumann_factor"] == Fraction(100, 99)


def test_neumann_rejects_unverified_inverse():
    with pytest.raises(ArithmeticError):
        verify_inverse_neumann([[1]], [[RI(-1, 1)]])


def test_interval_matvec():
    got = interval_matvec([[RI(1, 2), RI(2, 3)]],
                          [RI(3, 4), RI(-1, 1)])[0]
    assert got.lo == Fraction(-5, 4)
    assert got.hi == Fraction(7, 4)
