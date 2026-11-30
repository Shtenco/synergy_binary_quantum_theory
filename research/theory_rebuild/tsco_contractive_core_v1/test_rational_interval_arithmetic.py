from fractions import Fraction
import pytest
from rational_interval_arithmetic import (
    RI, interval_matmul, verify_inverse_neumann, interval_matvec
)


def test_exact_outward_arithmetic_and_square():
    x = RI(Fraction(-1, 3), Fraction(1, 2))
    assert x.square() == RI(0, Fraction(1, 4))
    assert (x + RI.point(Fraction(1, 3))).lo == 0
    assert (x * RI.point(Fraction(-2, 3))) == RI(Fraction(-1, 3), Fraction(2, 9))


def test_point_interval_multiplication_fast_path_exact():
    x = RI(Fraction(-2), Fraction(3))
    assert RI.point(Fraction(4))*x == RI(Fraction(-8), Fraction(12))
    assert x*RI.point(Fraction(-2)) == RI(Fraction(-6), Fraction(4))
    assert RI.point(0)*x == RI.point(0)
    assert RI.point(Fraction(-3, 2))*RI(Fraction(-2), Fraction(5)) == RI(Fraction(-15, 2), Fraction(3))


def test_matrix_product_contains_all_endpoint_products():
    A = [[RI(1, 2), RI(-1, 1)]]
    B = [[RI(2, 3)], [RI(4, 5)]]
    out = interval_matmul(A, B)[0][0]
    assert out == RI(-3, 11)


def test_neumann_inverse_certificate_for_near_identity_family():
    A = [[RI(Fraction(99, 100), Fraction(101, 100)), RI.point(0)],
         [RI.point(0), RI(Fraction(199, 200), Fraction(201, 200))]]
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
    A = [[RI(Fraction(99, 100), Fraction(101, 100)), RI.point(0)],
         [RI.point(0), RI(Fraction(199, 200), Fraction(201, 200))]]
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
    A = [[RI(Fraction(99, 100), Fraction(101, 100)), RI(Fraction(-1, 100), Fraction(1, 100))],
         [RI(Fraction(-1, 100), Fraction(1, 100)), RI(Fraction(99, 100), Fraction(101, 100))]]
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


def test_exp_rational_enclosures_contain_known_values():
    from rational_interval_arithmetic import exp_fraction_bounds
    # exp(0)=1 exactly and exp(1) is enclosed by a narrow rational interval.
    assert exp_fraction_bounds(Fraction(0)) == RI.point(1)
    e = exp_fraction_bounds(Fraction(1), bits=100)
    assert Fraction(2718281828459045, 10**15) < e.lo < e.hi < Fraction(2718281828459046, 10**15)
    assert e.hi-e.lo < Fraction(1, 10**25)


def test_exp_and_tanh_interval_monotonicity():
    from rational_interval_arithmetic import exp_interval, tanh_interval
    x = RI(Fraction(-1, 3), Fraction(2, 5))
    e = exp_interval(x, bits=80)
    t = tanh_interval(x, bits=80)
    assert e.lo > 0
    assert e.lo < 1 < e.hi
    assert t.lo < 0 < t.hi
    assert t.lo > -1 and t.hi < 1


def test_softmax_logit_intervals_positive_and_contain_center():
    from rational_interval_arithmetic import (
        softmax_logit_intervals, exp_fraction_bounds
    )
    z = [RI(Fraction(-1, 100), Fraction(1, 100)),
         RI(Fraction(2, 5)-Fraction(1, 100),
            Fraction(2, 5)+Fraction(1, 100))]
    box = softmax_logit_intervals(z, bits=80)
    center = [Fraction(-1, 200), Fraction(2, 5), Fraction(0)]
    exps = [exp_fraction_bounds(x, bits=100) for x in center]
    den = sum((x.lo for x in exps), Fraction(0))
    center_lengths = [x.lo/den for x in exps]
    assert len(box) == 3
    assert all(x.lo > 0 for x in box)
    assert all(box[i].contains(center_lengths[i]) for i in range(3))
    assert sum((x.lo for x in box), Fraction(0)) <= 1
    assert sum((x.hi for x in box), Fraction(0)) >= 1


def test_softmax_cycle_laplacian_interval_bridge():
    from rational_interval_arithmetic import interval_cycle_matrices_from_logits
    logits = [RI(Fraction(-1, 1000), Fraction(1, 1000)) for _ in range(3)]
    out = interval_cycle_matrices_from_logits(logits, bits=80)
    assert len(out["lengths"]) == 4
    assert all(x.lo > 0 for x in out["lengths"])
    assert all(x.lo <= x.hi for row in out["laplacian"] for x in row)


def test_strong_n16_candidate_geometry_has_certified_resolvent_enclosures():
    from rational_interval_arithmetic import (
        strong_n16_candidate_resolvent_enclosures
    )
    z = [
        Fraction("-0.000285576060"),
        Fraction("-2.367343047620"),
        Fraction("-3.315742855623"),
        Fraction("-3.329664639661"),
        Fraction("-3.329664639661"),
        Fraction("-3.315742855623"),
        Fraction("-2.367343047620"),
        Fraction("-0.000285576060"),
        Fraction("0.000000000000"),
        Fraction("-2.366779458306"),
        Fraction("-3.315723599309"),
        Fraction("-3.329664448516"),
        Fraction("-3.329664448516"),
        Fraction("-3.315723599309"),
        Fraction("-2.366779458306"),
    ]
    out = strong_n16_candidate_resolvent_enclosures(
        z, radius=Fraction(1, 10**12), bits=80,
        exp_bits=80, preconditioner_digits=12
    )
    assert len(out["lengths"]) == 16
    assert all(x.lo > 0 for x in out["lengths"])
    assert out["P"]["beta"] < Fraction(1, 10**7)
    assert out["R"]["beta"] < Fraction(1, 10**8)
    assert out["P"]["entry_error_bound"] < Fraction(1, 10**7)
    assert out["R"]["entry_error_bound"] < Fraction(1, 10**8)
    assert all(x.lo <= x.hi for row in out["P"]["inverse"] for x in row)
    assert all(x.lo <= x.hi for row in out["R"]["inverse"] for x in row)


def test_strong_n16_interval_resolvent_logit_derivatives_have_full_shapes():
    from rational_interval_arithmetic import (
        strong_n16_candidate_resolvent_enclosures,
        strong_n16_resolvent_logit_derivatives
    )
    z = [
        Fraction("-0.000285576060"),
        Fraction("-2.367343047620"),
        Fraction("-3.315742855623"),
        Fraction("-3.329664639661"),
        Fraction("-3.329664639661"),
        Fraction("-3.315742855623"),
        Fraction("-2.367343047620"),
        Fraction("-0.000285576060"),
        Fraction("0.000000000000"),
        Fraction("-2.366779458306"),
        Fraction("-3.315723599309"),
        Fraction("-3.329664448516"),
        Fraction("-3.329664448516"),
        Fraction("-3.315723599309"),
        Fraction("-2.366779458306"),
    ]
    data = strong_n16_candidate_resolvent_enclosures(z)
    deriv = strong_n16_resolvent_logit_derivatives(data)
    assert len(deriv["dL_dz"]) == 15
    assert len(deriv["dP_dz"]) == 15
    assert len(deriv["dR_dz"]) == 15
    for family in ("dL_dz", "dP_dz", "dR_dz"):
        for matrix in deriv[family]:
            assert len(matrix) == 16
            assert all(len(row) == 16 for row in matrix)
            assert all(x.lo <= x.hi for row in matrix for x in row)



def test_strong_n16_metric_optimizer_interval_derivative_shapes_and_constraint():
    from rational_interval_arithmetic import (
        strong_n16_metric_optimizer_field_derivative
    )
    n = 16
    lengths = [RI(Fraction(1, n), Fraction(1, n)) for _ in range(n)]
    psi = [RI(Fraction(i-8, 20), Fraction(i-8, 20))
           for i in range(n)]
    out = strong_n16_metric_optimizer_field_derivative(psi, lengths)
    J = out["dlogits_dpsi"]
    assert len(J) == 15
    assert all(len(row) == 16 for row in J)
    assert all(x.lo <= x.hi for row in J for x in row)
    assert any(x.abs_upper() > 0 for row in J for x in row)
    assert all(x.lo > 0 for x in out["kkt_curvature"])


def test_strong_n16_metric_optimizer_derivative_vanishes_at_constant_field():
    from rational_interval_arithmetic import (
        strong_n16_metric_optimizer_field_derivative
    )
    n = 16
    lengths = [RI(Fraction(1, n), Fraction(1, n)) for _ in range(n)]
    psi = [RI.point(Fraction(2, 5)) for _ in range(n)]
    out = strong_n16_metric_optimizer_field_derivative(psi, lengths)
    assert all(x == RI.point(0)
               for row in out["dlogits_dpsi"] for x in row)



def test_strong_n16_full_interval_jacobian_has_63x63_shape_and_sparsity():
    from rational_interval_arithmetic import (
        strong_n16_candidate_resolvent_enclosures,
        strong_n16_metric_optimizer_field_derivative,
        strong_n16_full_interval_jacobian
    )
    z = [
        Fraction("-0.000285576060"), Fraction("-2.367343047620"),
        Fraction("-3.315742855623"), Fraction("-3.329664639661"),
        Fraction("-3.329664639661"), Fraction("-3.315742855623"),
        Fraction("-2.367343047620"), Fraction("-0.000285576060"),
        Fraction("0.000000000000"), Fraction("-2.366779458306"),
        Fraction("-3.315723599309"), Fraction("-3.329664448516"),
        Fraction("-3.329664448516"), Fraction("-3.315723599309"),
        Fraction("-2.366779458306")
    ]
    data = strong_n16_candidate_resolvent_enclosures(z)
    psi = [RI.point(Fraction(i-8, 100)) for i in range(16)]
    memory = [RI.point(0) for _ in range(16)]
    metric = [RI.point(1) for _ in range(16)]
    forcing = [RI.point(0) for _ in range(16)]
    optimizer = strong_n16_metric_optimizer_field_derivative(
        psi, data["lengths"]
    )
    J = strong_n16_full_interval_jacobian(
        psi, memory, metric, forcing, data, optimizer
    )
    assert len(J) == 63
    assert all(len(row) == 63 for row in J)
    assert all(x.lo <= x.hi for row in J for x in row)
    # Memory update has no direct metric-field columns.
    assert all(J[16+i][32+j] == RI.point(0)
               for i in range(16) for j in range(16))
    # Metric update has no memory columns.
    assert all(J[32+i][16+j] == RI.point(0)
               for i in range(16) for j in range(16))
    # Geometry update has no direct memory, metric, or geometry columns.
    assert all(J[48+i][j] == RI.point(0)
               for i in range(15) for j in range(16, 63))



def test_fixed_point_equation_jacobian_subtracts_identity():
    from rational_interval_arithmetic import (
        RI, fixed_point_equation_jacobian,
    )
    map_jacobian = [
        [RI(Fraction(89, 100), Fraction(91, 100)), RI.point(Fraction(1, 10))],
        [RI.point(Fraction(-1, 5)), RI(Fraction(1, 4), Fraction(3, 10))],
    ]
    equation_jacobian = fixed_point_equation_jacobian(map_jacobian)
    assert equation_jacobian == [
        [RI(Fraction(-11, 100), Fraction(-9, 100)), RI.point(Fraction(1, 10))],
        [RI.point(Fraction(-1, 5)), RI(Fraction(-3, 4), Fraction(-7, 10))],
    ]


def test_krawczyk_inclusion_strict_and_unique_scalar():
    from rational_interval_arithmetic import krawczyk_inclusion
    out = krawczyk_inclusion(
        center=[Fraction(0)], radii=[Fraction(1, 10)],
        residual=[RI.point(Fraction(-1, 20))],
        jacobian=[[RI(Fraction(9, 10), Fraction(11, 10))]],
        preconditioner=[[Fraction(1)]]
    )
    assert out["contraction_bound"] == Fraction(1, 10)
    assert out["strict_inclusion"]
    assert out["unique_zero_certificate"]
    assert out["image"][0].lo == Fraction(4, 100)
    assert out["image"][0].hi == Fraction(6, 100)


def test_dyadic_integer_matmul_and_matvec_enclose_exact_products():
    from rational_interval_arithmetic import (
        RI, interval_matmul, interval_matvec,
        _dyadic_matmul, _dyadic_matvec,
    )
    A = [
        [RI(Fraction(-2, 3), Fraction(4, 5)),
         RI(Fraction(-1, 7), Fraction(2, 9))],
        [RI(Fraction(3, 11), Fraction(5, 8)),
         RI(Fraction(-4, 5), Fraction(-1, 6))],
    ]
    B = [
        [RI(Fraction(-3, 4), Fraction(7, 5)),
         RI(Fraction(2, 13), Fraction(5, 6))],
        [RI(Fraction(-5, 9), Fraction(1, 3)),
         RI(Fraction(-8, 7), Fraction(4, 11))],
    ]
    exact = interval_matmul(A, B)
    dyadic = _dyadic_matmul(A, B, bits=96)
    for i in range(2):
        for j in range(2):
            assert dyadic[i][j].lo <= exact[i][j].lo
            assert dyadic[i][j].hi >= exact[i][j].hi

    vector = [RI(Fraction(-2, 5), Fraction(3, 7)),
              RI(Fraction(-4, 9), Fraction(5, 6))]
    exact_vec = interval_matvec(A, vector)
    dyadic_vec = _dyadic_matvec(A, vector, bits=96)
    for i in range(2):
        assert dyadic_vec[i].lo <= exact_vec[i].lo
        assert dyadic_vec[i].hi >= exact_vec[i].hi


def test_krawczyk_dyadic_products_enclose_exact_path():
    from rational_interval_arithmetic import krawczyk_inclusion
    args = dict(
        center=[Fraction(0)], radii=[Fraction(1, 10)],
        residual=[RI.point(Fraction(-1, 20))],
        jacobian=[[RI(Fraction(9, 10), Fraction(11, 10))]],
        preconditioner=[[Fraction(1)]],
    )
    exact = krawczyk_inclusion(**args)
    dyadic = krawczyk_inclusion(**args, dyadic_bits=96)
    assert dyadic["image"][0].lo <= exact["image"][0].lo
    assert dyadic["image"][0].hi >= exact["image"][0].hi
    assert dyadic["contraction_bound"] >= exact["contraction_bound"]
    assert dyadic["strict_inclusion"]
    assert dyadic["unique_zero_certificate"]


def test_krawczyk_uses_symmetric_domain_and_rejects_failed_inclusion():
    from rational_interval_arithmetic import krawczyk_inclusion
    # Defect is one-sided [0, 1/10]. Multiplication by [-r,r] must
    # produce a symmetric spread [-r/10,r/10], not [0,r/10].
    out = krawczyk_inclusion(
        center=[Fraction(0)], radii=[Fraction(1, 10)],
        residual=[RI.point(Fraction(0))],
        jacobian=[[RI(Fraction(9, 10), Fraction(1))]],
        preconditioner=[[Fraction(1)]]
    )
    assert out["image"][0] == RI(Fraction(-1, 100), Fraction(1, 100))
    assert out["strict_inclusion"] and out["unique_zero_certificate"]

    failed = krawczyk_inclusion(
        center=[Fraction(0)], radii=[Fraction(1, 10)],
        residual=[RI.point(Fraction(1, 5))],
        jacobian=[[RI.point(1)]],
        preconditioner=[[Fraction(1)]]
    )
    assert not failed["strict_inclusion"]
    assert not failed["unique_zero_certificate"]



def test_krawczyk_weighted_infinity_bound():
    from rational_interval_arithmetic import krawczyk_inclusion
    # C=I and I-J has off-diagonal entries 1/5 and 1/100.
    # The weight vector (10,1) gives max weighted row ratio 1/10.
    J = [
        [RI.point(1), RI.point(Fraction(-1, 5))],
        [RI.point(Fraction(-1, 100)), RI.point(1)]
    ]
    out = krawczyk_inclusion(
        center=[Fraction(0), Fraction(0)],
        radii=[Fraction(1), Fraction(1)],
        residual=[RI.point(0), RI.point(0)],
        jacobian=J,
        preconditioner=[[Fraction(1), Fraction(0)],
                        [Fraction(0), Fraction(1)]],
        weights=[Fraction(10), Fraction(1)]
    )
    assert out["contraction_bound"] == Fraction(1, 10)
    assert out["strict_inclusion"]
    assert out["unique_zero_certificate"]



def test_krawczyk_singular_preconditioner_cannot_be_certified():
    from rational_interval_arithmetic import krawczyk_inclusion
    out = krawczyk_inclusion(
        center=[Fraction(0)], radii=[Fraction(1, 10)],
        residual=[RI.point(0)],
        jacobian=[[RI.point(1)]],
        preconditioner=[[Fraction(0)]],
    )
    assert out["contraction_bound"] == 1
    assert not out["preconditioner_nonsingularity_certified"]
    assert not out["unique_zero_certificate"]


def test_rational_krawczyk_preconditioner_inverts_midpoint_jacobian():
    from rational_interval_arithmetic import rational_krawczyk_preconditioner
    J = [
        [RI(Fraction(49, 100), Fraction(51, 100)), RI.point(0)],
        [RI.point(0), RI(Fraction(1, 4), Fraction(3, 10))]
    ]
    C = rational_krawczyk_preconditioner(J, decimal_digits=8)
    assert C == [
        [Fraction(2), Fraction(0)],
        [Fraction(0), Fraction(40, 11)]
    ]


def test_rational_log_enclosure_and_uniform_optimizer():
    from fractions import Fraction
    from rational_interval_arithmetic import (
        RI, log_fraction_bounds, log_interval,
        strong_n16_metric_optimizer_enclosure,
    )

    zero = log_fraction_bounds(Fraction(1), bits=96)
    assert zero.lo == 0 and zero.hi == 0
    log_two = log_fraction_bounds(Fraction(2), bits=96)
    assert log_two.lo > 0
    assert log_two.hi-log_two.lo < Fraction(1, 10**20)
    assert log_interval(RI.point(1), bits=96) == RI.point(0)

    result = strong_n16_metric_optimizer_enclosure(
        [RI.point(0) for _ in range(16)], bits=128, log_bits=96
    )
    assert len(result["lengths"]) == 16
    assert len(result["logits"]) == 15
    assert all(x.contains(Fraction(1, 16)) for x in result["lengths"])
    assert all(x.contains(0) for x in result["logits"])
    assert result["multiplier"].lo > 0


def test_strong_n16_interval_map_residual_shape_and_metric_term():
    from fractions import Fraction
    from rational_interval_arithmetic import (
        RI, strong_n16_interval_map_residual,
    )

    identity = [[RI.point(int(i == j)) for j in range(16)]
                for i in range(16)]
    resolvents = {
        "P": {"inverse": identity},
        "R": {"inverse": identity},
    }
    result = strong_n16_interval_map_residual(
        [RI.point(0) for _ in range(16)],
        [RI.point(0) for _ in range(16)],
        [RI.point(1) for _ in range(16)],
        [RI.point(0) for _ in range(15)],
        [RI.point(0) for _ in range(16)],
        resolvents,
    )
    assert len(result["residual"]) == 63
    # With P=R=I, psi=I=0, g=1 and h=1, g+ = 1 + eta*m = 1.12.
    for item in result["residual"][32:48]:
        assert item.contains(Fraction(3, 25))
    for item in result["residual"][48:]:
        assert item.contains(0)
