from fractions import Fraction
import pytest
from rational_interval_arithmetic import (
    RI, interval_matmul, verify_inverse_neumann, interval_matvec
)


def test_exact_outward_arithmetic_and_square():
    x = RI(Fraction(-1, 3), Fraction(1, 2))
    assert x.square() == RI(0, Fraction(1, 4))
    assert (x + RI(Fraction(1, 3))).lo == 0
    assert (x * RI(Fraction(-2, 3))) == RI(Fraction(-1, 3), Fraction(2, 9))


def test_matrix_product_contains_all_endpoint_products():
    A = [[RI(1, 2), RI(-1, 1)]]
    B = [[RI(2, 3)], [RI(4, 5)]]
    out = interval_matmul(A, B)[0][0]
    assert out == RI(-3, 11)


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
    assert got == RI(0, 11)


def test_sqrt_fraction_bounds_enclose_exact_roots():
    from rational_interval_arithmetic import sqrt_fraction_bounds
    x = sqrt_fraction_bounds(Fraction(2), bits=80)
    assert x.lo*x.lo <= 2 <= x.hi*x.hi
    assert x.hi-x.lo == Fraction(1, 1 << 80)


def test_exact_forcing_enclosures_have_symmetry_and_special_values():
    from rational_interval_arithmetic import forcing_n16_enclosures
    values = forcing_n16_enclosures(bits=80)
    assert len(values) == 16
    assert values[0] == RI.point(0)
    assert values[4] == RI.point(4)
    assert values[8] == RI.point(0)
    assert values[12] == RI.point(-4)
    for i in range(8):
        assert values[i+8].lo == -values[i].hi
        assert values[i+8].hi == -values[i].lo


def test_interval_inverse_encloses_every_diagonal_member():
    from rational_interval_arithmetic import enclose_interval_matrix_inverse
    A = [[RI(Fraction(99, 100), Fraction(101, 100)), RI(0)],
         [RI(0), RI(Fraction(199, 200), Fraction(201, 200))]]
    result = enclose_interval_matrix_inverse(
        A, [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    )
    inv = result["inverse"]
    assert inv[0][0].contains(Fraction(100, 99))
    assert inv[0][0].contains(Fraction(100, 101))
    assert inv[1][1].contains(Fraction(200, 199))
    assert inv[1][1].contains(Fraction(200, 201))
    assert inv[0][1] == RI.point(0)


def test_interval_inverse_handles_small_off_diagonal_uncertainty():
    from rational_interval_arithmetic import enclose_interval_matrix_inverse
    A = [[RI(Fraction(99, 100), Fraction(101, 100)), RI(-1, 100)],
         [RI(-1, 100), RI(Fraction(99, 100), Fraction(101, 100))]]
    result = enclose_interval_matrix_inverse(
        A, [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    )
    assert result["inverse"][0][0].contains(Fraction(1))
    assert result["inverse"][0][1].contains(Fraction(0))
    assert all(x.lo <= x.hi for row in result["inverse"] for x in row)


def test_interval_inverse_rejects_large_defect():
    from rational_interval_arithmetic import enclose_interval_matrix_inverse
    with pytest.raises(ArithmeticError):
        enclose_interval_matrix_inverse([[RI(2, 3)]], [[Fraction(1)]])


def test_cycle_interval_laplacian_and_resolvents_at_uniform_metric():
    from rational_interval_arithmetic import (
        cycle_laplacian_interval, cycle_resolvent_interval_enclosures
    )
    n = 4
    lengths = [RI(Fraction(1, n), Fraction(1, n)) for _ in range(n)]
    L, mass, stiffness = cycle_laplacian_interval(lengths)
    assert all(m == RI(Fraction(1, n), Fraction(1, n)) for m in mass)
    assert all(sum((row[j] for row in L), RI.point(0)).contains(0)
               for j in range(n))
    # For a four-cycle, L has eigenvalues 0, 8, 8, 16. The exact
    # rational inverses below are convenient preconditioners.
    AP = [[RI.point(int(i == j)) + Fraction(3, 10)*L[i][j]
           for j in range(n)] for i in range(n)]
    AR = [[RI.point(int(i == j)) + Fraction(1, 10)*(
              Fraction(1, 5)*L[i][j] + (Fraction(6, 5) if i == j else 0))
           for j in range(n)] for i in range(n)]
    from rational_interval_arithmetic import rational_matrix_inverse
    P0 = rational_matrix_inverse([[x.lo for x in row] for row in AP])
    R0 = rational_matrix_inverse([[x.lo for x in row] for row in AR])
    out = cycle_resolvent_interval_enclosures(
        lengths, P0, R0
    )
    assert all(x.lo <= x.hi for row in out["P"]["inverse"] for x in row)
    assert all(x.lo <= x.hi for row in out["R"]["inverse"] for x in row)
    assert out["P"]["absolute_defect"] == [[Fraction(0)]*n for _ in range(n)]
    assert out["R"]["absolute_defect"] == [[Fraction(0)]*n for _ in range(n)]
