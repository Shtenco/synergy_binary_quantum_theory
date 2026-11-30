#!/usr/bin/env python3
"""Exact rational and outward-dyadic interval primitives for TSCO validation.

Endpoints are Fractions. Exact rational operations and fixed-grid outward
rounding are provided for n=16 geometry, resolvents, optimizer derivatives,
the complete 63-dimensional Jacobian, and the nonlinear map residual.
The routines are proof components; a full strong-coupling fixed-point
inclusion and invariant contraction ball are not yet certified.
"""
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt


def Q(x):
    return x if isinstance(x, Fraction) else Fraction(x)


@dataclass(frozen=True)
class RI:
    lo: Fraction
    hi: Fraction

    def __post_init__(self):
        object.__setattr__(self, "lo", Q(self.lo))
        object.__setattr__(self, "hi", Q(self.hi))
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    @classmethod
    def point(cls, x):
        x = Q(x)
        return cls(x, x)

    def __add__(self, other):
        other = as_interval(other)
        return RI(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return RI(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-as_interval(other))

    def __rsub__(self, other):
        return as_interval(other) - self

    def __mul__(self, other):
        other = as_interval(other)
        # Fast exact path for a point interval times an interval. This is
        # common in rational matrix-vector/matrix-matrix products (notably
        # C*J in Krawczyk), and avoids four products plus min/max while
        # preserving the exact outward interval.
        if self.lo == self.hi:
            c = self.lo
            if c >= 0:
                return RI(c*other.lo, c*other.hi)
            return RI(c*other.hi, c*other.lo)
        if other.lo == other.hi:
            c = other.lo
            if c >= 0:
                return RI(c*self.lo, c*self.hi)
            return RI(c*self.hi, c*self.lo)
        p = (self.lo*other.lo, self.lo*other.hi,
             self.hi*other.lo, self.hi*other.hi)
        return RI(min(p), max(p))

    __rmul__ = __mul__

    def reciprocal(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("interval contains zero")
        return RI(1/self.hi, 1/self.lo)

    def __truediv__(self, other):
        return self * as_interval(other).reciprocal()

    def square(self):
        if self.lo <= 0 <= self.hi:
            return RI(Fraction(0), max(self.lo*self.lo, self.hi*self.hi))
        p = (self.lo*self.lo, self.hi*self.hi)
        return RI(min(p), max(p))

    def abs_upper(self):
        return max(abs(self.lo), abs(self.hi))

    def contains(self, x):
        x = Q(x)
        return self.lo <= x <= self.hi


def as_interval(x):
    return x if isinstance(x, RI) else RI.point(x)


def interval_matmul(A, B):
    if not A or not B or len(A[0]) != len(B):
        raise ValueError("incompatible matrices")
    if any(len(row) != len(A[0]) for row in A):
        raise ValueError("ragged left matrix")
    if any(len(row) != len(B[0]) for row in B):
        raise ValueError("ragged right matrix")
    return [[sum((as_interval(A[i][k])*as_interval(B[k][j])
                  for k in range(len(B))), RI.point(0))
             for j in range(len(B[0]))] for i in range(len(A))]


def interval_identity_minus_product(R, A):
    """Return I-R*A with exact interval arithmetic."""
    product = interval_matmul(R, A)
    n = len(product)
    if n != len(product[0]):
        raise ValueError("R*A must be square")
    return [[RI.point(int(i == j))-product[i][j] for j in range(n)]
            for i in range(n)]


def matrix_inf_norm_upper(A):
    """Exact upper bound for the induced infinity norm."""
    return max((sum((x.abs_upper() for x in row), Fraction(0))
                for row in A), default=Fraction(0))


def verify_inverse_neumann(R, A):
    """Certify nonsingularity of every A in the interval matrix family.

    R must be a point rational matrix. If ||I-R A||_inf <= eta < 1
    uniformly, then every A is nonsingular and
    A^{-1} = (I-E)^{-1} R, E=I-R A, with the Neumann bound
    ||(I-E)^{-1}||_inf <= 1/(1-eta).
    """
    E = interval_identity_minus_product(R, A)
    eta = matrix_inf_norm_upper(E)
    if eta >= 1:
        raise ArithmeticError("Neumann inverse certificate failed")
    return {"defect": E, "eta": eta,
            "inverse_neumann_factor": 1/(1-eta)}


def interval_matvec(A, x):
    if any(len(row) != len(x) for row in A):
        raise ValueError("incompatible matrix/vector")
    return [sum((as_interval(a)*as_interval(v)
                 for a, v in zip(row, x)), RI.point(0)) for row in A]


def sqrt_fraction_bounds(value, bits=96):
    """Return dyadic rational bounds enclosing sqrt(value), value >= 0."""
    value = Q(value)
    if value < 0 or bits < 1:
        raise ValueError("require value >= 0 and bits >= 1")
    scale = 1 << bits
    scaled_floor = (value.numerator * scale * scale) // value.denominator
    k = isqrt(scaled_floor)
    lower = Fraction(k, scale)
    if lower * lower == value:
        return RI(lower, lower)
    return RI(lower, Fraction(k + 1, scale))


def sqrt_interval(value, bits=96):
    """Monotone outward enclosure of sqrt for a nonnegative interval."""
    value = as_interval(value)
    if value.lo < 0:
        raise ValueError("sqrt interval must be nonnegative")
    lower = sqrt_fraction_bounds(value.lo, bits).lo
    upper = sqrt_fraction_bounds(value.hi, bits).hi
    return RI(lower, upper)


def forcing_n16_enclosures(bits=96):
    """Exact rational enclosures of 4*sin(2*pi*i/16), i=0,...,15.

    Uses the algebraic identities for pi/8 and pi/4; no floating-point
    trigonometric evaluation or rounded decimal forcing enters the result.
    """
    root2 = sqrt_fraction_bounds(Fraction(2), bits)
    small = 2 * sqrt_interval(RI(Fraction(2)-root2.hi,
                               Fraction(2)-root2.lo), bits)
    large = 2 * sqrt_interval(RI(Fraction(2)+root2.lo,
                               Fraction(2)+root2.hi), bits)
    mid = 2 * root2
    positive = [RI.point(0), small, mid, large, RI.point(4),
                large, mid, small]
    return positive + [ -x for x in positive ]


def rational_matrix_inverse(A):
    """Exact Gauss-Jordan inverse of a nonsingular square rational matrix."""
    n = len(A)
    if n == 0 or any(len(row) != n for row in A):
        raise ValueError("matrix must be nonempty and square")
    aug = [[Q(x) for x in row] +
           [Fraction(int(i == j)) for j in range(n)]
           for i, row in enumerate(A)]
    for col in range(n):
        pivot = next((row for row in range(col, n)
                      if aug[row][col] != 0), None)
        if pivot is None:
            raise ArithmeticError("singular rational matrix")
        aug[col], aug[pivot] = aug[pivot], aug[col]
        scale = aug[col][col]
        aug[col] = [x/scale for x in aug[col]]
        for row in range(n):
            if row == col:
                continue
            factor = aug[row][col]
            if factor:
                aug[row] = [x-factor*y
                            for x, y in zip(aug[row], aug[col])]
    return [row[n:] for row in aug]


def _point_abs_matrix(A):
    return [[as_interval(x).abs_upper() for x in row] for row in A]


def enclose_interval_matrix_inverse(A, preconditioner):
    """Enclose A^{-1} for every A in an interval matrix family.

    The rational point matrix R=preconditioner is a candidate inverse.
    Let D=I-R A and B_ij=sup|D_ij|. If rho(B)<1 is certified by
    (I-B)^{-1} >= 0, then
        |A^{-1}-R| <= (I-B)^{-1} B |R|
    entrywise. All matrix operations and the final enclosure are exact.
    """
    n = len(A)
    if n == 0 or any(len(row) != n for row in A):
        raise ValueError("A must be nonempty and square")
    if len(preconditioner) != n or any(len(row) != n
                                       for row in preconditioner):
        raise ValueError("preconditioner must match A")
    R = [[Q(x) for x in row] for row in preconditioner]
    defect = interval_identity_minus_product(R, A)
    B = _point_abs_matrix(defect)
    M = [[Fraction(int(i == j))-B[i][j] for j in range(n)]
         for i in range(n)]
    try:
        M_inv = rational_matrix_inverse(M)
    except ArithmeticError as exc:
        raise ArithmeticError("Neumann majorant is not invertible") from exc
    if any(x < 0 for row in M_inv for x in row):
        raise ArithmeticError("I-|I-RA| inverse is not nonnegative")
    # This inverse positivity is the nonsingular M-matrix certificate.
    BR = [[sum((B[i][k]*abs(R[k][j]) for k in range(n)),
               Fraction(0)) for j in range(n)] for i in range(n)]
    delta = [[sum((M_inv[i][k]*BR[k][j] for k in range(n)),
                  Fraction(0)) for j in range(n)] for i in range(n)]
    enclosure = [[RI(R[i][j]-delta[i][j], R[i][j]+delta[i][j])
                  for j in range(n)] for i in range(n)]
    return {"inverse": enclosure, "defect": defect,
            "absolute_defect": B, "error_radius": delta,
            "neumann_majorant_inverse": M_inv}


def cycle_laplacian_interval(lengths):
    """Build the reversible cycle Laplacian from positive length intervals."""
    ell = [as_interval(x) for x in lengths]
    n = len(ell)
    if n < 3 or any(x.lo <= 0 for x in ell):
        raise ValueError("need at least three strictly positive edge intervals")
    total = sum(ell, RI.point(0))
    if not total.contains(1):
        raise ValueError("edge-length intervals do not certify sum(ell)=1")
    mass = [(ell[i-1]+ell[i])*Fraction(1, 2) for i in range(n)]
    stiffness = [[RI.point(0) for _ in range(n)] for _ in range(n)]
    for i, length in enumerate(ell):
        j = (i+1) % n
        conductance = length.reciprocal()
        stiffness[i][i] = stiffness[i][i] + conductance
        stiffness[j][j] = stiffness[j][j] + conductance
        stiffness[i][j] = stiffness[i][j] - conductance
        stiffness[j][i] = stiffness[j][i] - conductance
    laplacian = [[stiffness[i][j]/mass[i] for j in range(n)]
                 for i in range(n)]
    return laplacian, mass, stiffness


def cycle_resolvent_interval_enclosures(
        lengths, P_preconditioner, R_preconditioner,
        sigma=Fraction(3, 10), eta=Fraction(1, 10),
        alpha=Fraction(1, 5), mu=Fraction(1), lam=Fraction(1, 5)):
    """Enclose both cycle resolvents for a normalized positive length box.

    The two supplied rational preconditioners are typically rational
    approximations to midpoint inverses. The returned inverse intervals
    rigorously contain P(ell) and R(ell) for every admissible edge vector
    represented by the input intervals, provided both Neumann checks pass.
    """
    L, mass, stiffness = cycle_laplacian_interval(lengths)
    n = len(L)
    m = Q(mu)+Q(lam)
    A_P = [[(RI.point(int(i == j))+Q(sigma)*L[i][j])
            for j in range(n)] for i in range(n)]
    A_R = [[(RI.point(int(i == j))+Q(eta)*(
                Q(alpha)*L[i][j]+(m if i == j else 0)))
            for j in range(n)] for i in range(n)]
    p_result = enclose_interval_matrix_inverse(A_P, P_preconditioner)
    r_result = enclose_interval_matrix_inverse(A_R, R_preconditioner)
    return {"laplacian": L, "mass": mass, "stiffness": stiffness,
            "P_matrix": A_P, "R_matrix": A_R,
            "P": p_result, "R": r_result}


def exp_fraction_bounds(value, bits=96):
    """Exact dyadic enclosure of exp(value) for a rational scalar.

    Range reduction chooses y=value/2**s with |y|<=1/2. A Taylor
    polynomial through degree N is enclosed with a geometric bound on
    the absolute tail. The positive interval is then squared s times.
    """
    value = Q(value)
    if bits < 8:
        raise ValueError("bits must be >= 8")
    # Range reduction is exact.
    s = 0
    y = value
    while abs(y) > Fraction(1, 2):
        y /= 2
        s += 1
    # For |y|<=1/2, bound the tail after degree N by
    # |y|^(N+1)/(N+1)! / (1-|y|/(N+2)).
    N = max(24, bits)
    term = Fraction(1)
    total = term
    for k in range(1, N+1):
        term *= y / k
        total += term
    first_omitted = abs(term*y/Fraction(N+1))
    ratio = abs(y)/Fraction(N+2)
    tail = first_omitted/(1-ratio)
    enclosure = RI(max(Fraction(0), total-tail), total+tail)
    for _ in range(s):
        enclosure = enclosure.square()
    if enclosure.lo <= 0:
        raise ArithmeticError("exp enclosure lost positivity")
    return enclosure


def exp_interval(value, bits=96):
    """Monotone exact-rational enclosure of exp on an interval."""
    value = as_interval(value)
    lo = exp_fraction_bounds(value.lo, bits).lo
    hi = exp_fraction_bounds(value.hi, bits).hi
    return RI(lo, hi)


def tanh_fraction_bounds(value, bits=96):
    """Exact rational interval enclosure of tanh at a rational point."""
    e = exp_fraction_bounds(2*Q(value), bits)
    return (e-RI.point(1))/(e+RI.point(1))


def tanh_interval(value, bits=96):
    """Monotone exact-rational enclosure of tanh on an interval."""
    value = as_interval(value)
    lo = tanh_fraction_bounds(value.lo, bits).lo
    hi = tanh_fraction_bounds(value.hi, bits).hi
    return RI(lo, hi)


def softmax_logit_intervals(logits, bits=96):
    """Enclose normalized positive lengths from interval logits.

    The final logit is fixed at zero, matching the repository coordinates
    z_i=log(ell_i/ell_n). Each component is enclosed by monotonic interval
    arithmetic. The resulting boxes contain every softmax vector generated
    by any point in the input logit box; the exact sum-to-one relation is
    retained mathematically, though independent component intervals may
    overestimate it.
    """
    z = [as_interval(x) for x in logits]
    full = z + [RI.point(0)]
    exps = [exp_interval(x, bits) for x in full]
    denominator = sum(exps, RI.point(0))
    lengths = [x/denominator for x in exps]
    if any(x.lo <= 0 for x in lengths):
        raise ArithmeticError("softmax interval failed positivity")
    return lengths


def interval_cycle_matrices_from_logits(logits, bits=96):
    """Build interval lengths, L, P and R from a logit-coordinate box.

    This is a concrete bridge from the actual state coordinates to the
    interval resolvent machinery. Preconditioners are still supplied by
    the caller and must pass the exact M-matrix test.
    """
    lengths = softmax_logit_intervals(logits, bits)
    L, mass, stiffness = cycle_laplacian_interval(lengths)
    return {"lengths": lengths, "laplacian": L,
            "mass": mass, "stiffness": stiffness}


def _dyadic_round_interval(value, bits=80):
    """Outward-round an interval to a fixed dyadic grid."""
    from math import ceil, floor
    value = as_interval(value)
    scale = 1 << bits
    lo = Fraction(floor(value.lo*scale), scale)
    hi = Fraction(ceil(value.hi*scale), scale)
    return RI(lo, hi)


def _dyadic_add(x, y, bits=80):
    return _dyadic_round_interval(as_interval(x)+as_interval(y), bits)


def _dyadic_mul(x, y, bits=80):
    return _dyadic_round_interval(as_interval(x)*as_interval(y), bits)


def _dyadic_div(x, y, bits=80):
    return _dyadic_round_interval(as_interval(x)/as_interval(y), bits)


def _scaled_floor(value, scale):
    """Exact floor(value*scale) using integer arithmetic only."""
    value = Q(value)
    return (value.numerator*scale)//value.denominator


def _scaled_ceil(value, scale):
    """Exact ceil(value*scale) using integer arithmetic only."""
    value = Q(value)
    numerator = value.numerator*scale
    return -((-numerator)//value.denominator)


def _dyadic_integer_interval(value, scale):
    """Outward-enclose a rational interval as integer endpoints / scale."""
    value = as_interval(value)
    return (_scaled_floor(value.lo, scale),
            _scaled_ceil(value.hi, scale))


def _dyadic_integer_dot(left, right, scale):
    """Enclose a dot product of dyadic endpoint pairs at scale 1/scale.

    Inputs are pairs (lo, hi) of integers representing intervals divided by
    scale. Products therefore have denominator scale**2. Accumulation is
    entirely integer; one final floor/ceil returns an outward enclosure on
    the original dyadic grid.
    """
    lower = 0
    upper = 0
    for (alo, ahi), (blo, bhi) in zip(left, right):
        products = (alo*blo, alo*bhi, ahi*blo, ahi*bhi)
        lower += min(products)
        upper += max(products)
    return RI(Fraction(lower//scale, scale),
              Fraction(-((-upper)//scale), scale))


def _dyadic_matmul(A, B, bits=80):
    """Outward-dyadic matrix product with integer accumulation.

    Each input interval is first enclosed on a 2**-bits grid. Corner products
    are accumulated as integers at the squared scale, then rounded outward
    once per output entry. No floating-point arithmetic is used.
    """
    if not A or not B or len(A[0]) != len(B):
        raise ValueError("incompatible matrices")
    if any(len(row) != len(A[0]) for row in A):
        raise ValueError("ragged left matrix")
    if any(len(row) != len(B[0]) for row in B):
        raise ValueError("ragged right matrix")
    if bits < 1:
        raise ValueError("bits must be positive")
    scale = 1 << bits
    left = [[_dyadic_integer_interval(x, scale) for x in row] for row in A]
    right = [[_dyadic_integer_interval(x, scale) for x in row] for row in B]
    out = []
    for i in range(len(left)):
        row = []
        for j in range(len(right[0])):
            row.append(_dyadic_integer_dot(
                left[i], [right[k][j] for k in range(len(right))], scale
            ))
        out.append(row)
    return out


def _dyadic_matvec(A, x, bits=80):
    """Outward-dyadic matrix-vector product with integer accumulation."""
    if not A or any(len(row) != len(x) for row in A):
        raise ValueError("incompatible matrix/vector")
    if bits < 1:
        raise ValueError("bits must be positive")
    scale = 1 << bits
    vector = [_dyadic_integer_interval(value, scale) for value in x]
    out = []
    for row in A:
        left = [_dyadic_integer_interval(value, scale) for value in row]
        out.append(_dyadic_integer_dot(left, vector, scale))
    return out



def _dyadic_softmax(logits, radius, bits=80, exp_bits=80):
    z = [as_interval(x) for x in logits]
    radius = Q(radius)
    if radius < 0:
        raise ValueError("logit radius must be nonnegative")
    exponentials = []
    for x in z:
        lo = exp_fraction_bounds(x.lo-radius, exp_bits).lo
        hi = exp_fraction_bounds(x.hi+radius, exp_bits).hi
        exponentials.append(_dyadic_round_interval(RI(lo, hi), bits))
    exponentials.append(RI.point(1))
    denominator = RI.point(0)
    for item in exponentials:
        denominator = _dyadic_add(denominator, item, bits)
    lengths = [_dyadic_div(item, denominator, bits)
               for item in exponentials]
    if any(item.lo <= 0 for item in lengths):
        raise ArithmeticError("softmax interval failed positivity")
    return lengths


def _dyadic_cycle_laplacian(lengths, bits=80):
    ell = [as_interval(x) for x in lengths]
    n = len(ell)
    if n < 3 or any(x.lo <= 0 for x in ell):
        raise ValueError("need at least three positive length intervals")
    if not sum(ell, RI.point(0)).contains(1):
        raise ValueError("length box does not contain normalized vectors")
    half = RI.point(Fraction(1, 2))
    mass = [_dyadic_mul(_dyadic_add(ell[i-1], ell[i], bits),
                        half, bits) for i in range(n)]
    stiffness = [[RI.point(0) for _ in range(n)] for _ in range(n)]
    for i, length in enumerate(ell):
        j = (i+1) % n
        conductance = _dyadic_round_interval(length.reciprocal(), bits)
        stiffness[i][i] = _dyadic_add(stiffness[i][i], conductance, bits)
        stiffness[j][j] = _dyadic_add(stiffness[j][j], conductance, bits)
        stiffness[i][j] = _dyadic_add(stiffness[i][j], -conductance, bits)
        stiffness[j][i] = _dyadic_add(stiffness[j][i], -conductance, bits)
    laplacian = [[_dyadic_div(stiffness[i][j], mass[i], bits)
                  for j in range(n)] for i in range(n)]
    return laplacian, mass, stiffness


def _dyadic_resolvent_family(L, diffusion, shift, bits=80):
    n = len(L)
    return [[_dyadic_add(
        RI.point(int(i == j)),
        _dyadic_mul(RI.point(diffusion), L[i][j], bits), bits
    ) + RI.point(shift if i == j else 0)
        for j in range(n)] for i in range(n)]


def _rational_midpoint_inverse(A, decimal_digits=12):
    """Rational inverse of a decimal-rounded midpoint matrix."""
    scale = 10**decimal_digits
    midpoint = []
    for row in A:
        out = []
        for x in row:
            mid = (x.lo+x.hi)/2
            out.append(Fraction(round(mid*scale), scale))
        midpoint.append(out)
    return rational_matrix_inverse(midpoint)


def _norm_neumann_inverse_enclosure(A, preconditioner, bits=80):
    """Rigorous inverse enclosure using an induced-infinity Neumann bound.

    For E=I-R A and beta >= ||E||_infinity < 1,
      ||A^{-1}-R||_infinity <= beta/(1-beta) * ||R||_infinity.
    Every matrix product and bound is outward-rounded to a dyadic grid.
    The final scalar radius bounds every individual inverse entry.
    """
    n = len(A)
    if len(preconditioner) != n or any(len(row) != n for row in A):
        raise ValueError("preconditioner dimensions do not match")
    R = [[RI.point(x) for x in row] for row in preconditioner]
    RA = _dyadic_matmul(R, A, bits)
    defect = [[RI.point(int(i == j))-RA[i][j] for j in range(n)]
              for i in range(n)]
    beta = matrix_inf_norm_upper(defect)
    if beta >= 1:
        raise ArithmeticError("dyadic Neumann inverse certificate failed")
    r_norm = max(sum((abs(Q(x)) for x in row), Fraction(0))
                 for row in preconditioner)
    error = beta/(1-beta)*r_norm
    enclosure = [[RI(preconditioner[i][j]-error,
                     preconditioner[i][j]+error)
                  for j in range(n)] for i in range(n)]
    return {"inverse": enclosure, "defect": defect,
            "beta": beta, "preconditioner_inf_norm": r_norm,
            "entry_error_bound": error, "preconditioner": preconditioner}


def strong_n16_candidate_resolvent_enclosures(
        center_logits, radius=Fraction(1, 10**12), bits=80,
        exp_bits=80, preconditioner_digits=12):
    """Certify P and R resolvents over a logit box near the n=16 candidate.

    The candidate center is supplied explicitly as rational log-ratios.
    This certifies resolvent enclosures for every geometry generated by the
    box; it does NOT certify that the nonlinear fixed point lies in the box.
    """
    if len(center_logits) != 15:
        raise ValueError("the n=16 cycle requires exactly 15 logits")
    logits = [RI.point(Q(x)) for x in center_logits]
    lengths = _dyadic_softmax(logits, radius, bits, exp_bits)
    L, mass, stiffness = _dyadic_cycle_laplacian(lengths, bits)
    AP = [[_dyadic_add(
        RI.point(int(i == j)),
        _dyadic_mul(RI.point(Fraction(3, 10)), L[i][j], bits), bits
    ) for j in range(16)] for i in range(16)]
    AR = [[_dyadic_add(
        RI.point(int(i == j)),
        _dyadic_mul(RI.point(Fraction(1, 10)),
                    _dyadic_add(
                        _dyadic_mul(RI.point(Fraction(1, 5)), L[i][j], bits),
                        RI.point(Fraction(6, 5) if i == j else 0), bits
                    ), bits), bits
    ) for j in range(16)] for i in range(16)]
    P_pre = _rational_midpoint_inverse(AP, preconditioner_digits)
    R_pre = _rational_midpoint_inverse(AR, preconditioner_digits)
    P_result = _norm_neumann_inverse_enclosure(AP, P_pre, bits)
    R_result = _norm_neumann_inverse_enclosure(AR, R_pre, bits)
    return {"lengths": lengths, "laplacian": L, "mass": mass,
            "stiffness": stiffness, "P_matrix": AP, "R_matrix": AR,
            "P": P_result, "R": R_result}


def strong_n16_resolvent_logit_derivatives(resolvent_data, bits=80):
    """Enclose dP/dz_k and dR/dz_k over a certified n=16 geometry box.

    Uses d ell_i/dz_k = ell_i(delta_ik-ell_k), differentiates the dual
    masses and stiffness matrix, and applies
      dP = -P (0.3 dL) P,
      dR = -R (0.02 dL) R.
    The input must be the result of strong_n16_candidate_resolvent_enclosures.
    This is the geometry-to-resolvent part of the full Jacobian only.
    """
    ell = resolvent_data["lengths"]
    L = resolvent_data["laplacian"]
    P = resolvent_data["P"]["inverse"]
    R = resolvent_data["R"]["inverse"]
    n = 16
    if len(ell) != n or len(P) != n or len(R) != n:
        raise ValueError("expected n=16 resolvent enclosure data")
    mass = resolvent_data["mass"]
    dP_all, dR_all, dL_all = [], [], []
    for k in range(n-1):
        dell = []
        for i in range(n):
            factor = RI.point(int(i == k))-ell[k]
            dell.append(_dyadic_mul(ell[i], factor, bits))
        dmass = [
            _dyadic_mul(
                _dyadic_add(dell[i-1], dell[i], bits),
                RI.point(Fraction(1, 2)), bits
            ) for i in range(n)
        ]
        dK = [[RI.point(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            j = (i+1) % n
            inv_length = _dyadic_round_interval(ell[i].reciprocal(), bits)
            inv_square = _dyadic_mul(inv_length, inv_length, bits)
            dconductance = -_dyadic_mul(dell[i], inv_square, bits)
            dK[i][i] = _dyadic_add(dK[i][i], dconductance, bits)
            dK[j][j] = _dyadic_add(dK[j][j], dconductance, bits)
            dK[i][j] = _dyadic_add(dK[i][j], -dconductance, bits)
            dK[j][i] = _dyadic_add(dK[j][i], -dconductance, bits)
        dL = []
        for i in range(n):
            row = []
            mass_inverse = _dyadic_round_interval(mass[i].reciprocal(), bits)
            mass_ratio = _dyadic_div(dmass[i], mass[i], bits)
            for j in range(n):
                first = _dyadic_mul(dK[i][j], mass_inverse, bits)
                second = _dyadic_mul(mass_ratio, L[i][j], bits)
                row.append(_dyadic_add(first, -second, bits))
            dL.append(row)
        dP = _dyadic_matmul(
            _dyadic_matmul(P,
                [[_dyadic_mul(RI.point(Fraction(3, 10)), dL[i][j], bits)
                  for j in range(n)] for i in range(n)], bits),
            P, bits
        )
        dR = _dyadic_matmul(
            _dyadic_matmul(R,
                [[_dyadic_mul(RI.point(Fraction(1, 50)), dL[i][j], bits)
                  for j in range(n)] for i in range(n)], bits),
            R, bits
        )
        dP_all.append([[-x for x in row] for row in dP])
        dR_all.append([[-x for x in row] for row in dR])
        dL_all.append(dL)
    return {"dL_dz": dL_all, "dP_dz": dP_all, "dR_dz": dR_all}


def strong_n16_metric_optimizer_field_derivative(
        psi, lengths, q0=Fraction(1, 100), chi=Fraction(10),
        theta=Fraction(1, 20), bits=80):
    """Enclose the 15-by-16 derivative d(log-length ratios)/d(psi).

    This is the interval derivative of the tau=0 separable metric optimizer.
    Inputs are interval boxes for psi and normalized positive edge lengths.
    The differentiated KKT system includes the common multiplier variation,
    so the output respects the fixed-total-length constraint. No floating
    point arithmetic is used.
    """
    field = [as_interval(x) for x in psi]
    ell = [as_interval(x) for x in lengths]
    n = len(field)
    if n != 16 or len(ell) != n:
        raise ValueError("strong n=16 optimizer requires 16 field and length intervals")
    if any(x.lo <= 0 for x in ell):
        raise ValueError("edge-length intervals must be strictly positive")
    if not sum(ell, RI.point(0)).contains(1):
        raise ValueError("length intervals must contain normalized vectors")
    q0, chi, theta = Q(q0), Q(chi), Q(theta)
    if q0 <= 0 or chi < 0 or theta <= 0:
        raise ValueError("require q0>0, chi>=0, theta>0")

    edge = [_dyadic_add(field[(i+1) % n], -field[i], bits)
            for i in range(n)]
    loads = [_dyadic_add(
        RI.point(q0),
        _dyadic_mul(RI.point(chi),
                    _dyadic_mul(edge[i], edge[i], bits), bits), bits
    ) for i in range(n)]
    curvature = []
    for i in range(n):
        ell2 = _dyadic_mul(ell[i], ell[i], bits)
        ell3 = _dyadic_mul(ell2, ell[i], bits)
        first = _dyadic_div(loads[i], ell3, bits)
        second = _dyadic_div(RI.point(theta), ell2, bits)
        curvature.append(_dyadic_add(first, second, bits))
    if any(x.lo <= 0 for x in curvature):
        raise ArithmeticError("KKT curvature interval is not strictly positive")
    inverse_curvature = [_dyadic_div(RI.point(1), x, bits)
                         for x in curvature]
    denominator = sum(inverse_curvature, RI.point(0))
    if denominator.lo <= 0:
        raise ArithmeticError("KKT multiplier denominator is not positive")

    # For edge i, d(load_i)/(2 ell_i^2) / d psi_j equals
    # chi * edge_i * (delta_(i+1,j)-delta_(i,j)) / ell_i^2.
    dlogits_dpsi = [[RI.point(0) for _ in range(n)] for _ in range(n-1)]
    for j in range(n):
        bload = []
        for i in range(n):
            incidence = int(j == (i+1) % n) - int(j == i)
            numerator = _dyadic_mul(
                RI.point(chi*incidence), edge[i], bits
            )
            ell2 = _dyadic_mul(ell[i], ell[i], bits)
            bload.append(_dyadic_div(numerator, ell2, bits))
        weighted_sum = sum((
            _dyadic_mul(bload[i], inverse_curvature[i], bits)
            for i in range(n)
        ), RI.point(0))
        dLambda = _dyadic_div(weighted_sum, denominator, bits)
        dlength = [
            _dyadic_mul(
                _dyadic_add(bload[i], -dLambda, bits),
                inverse_curvature[i], bits
            ) for i in range(n)
        ]
        if not sum(dlength, RI.point(0)).contains(0):
            raise ArithmeticError("interval KKT derivative lost length constraint")
        for k in range(n-1):
            first = _dyadic_div(dlength[k], ell[k], bits)
            last = _dyadic_div(dlength[-1], ell[-1], bits)
            dlogits_dpsi[k][j] = _dyadic_add(first, -last, bits)
    return {"dlogits_dpsi": dlogits_dpsi,
            "edge_gradient": edge, "loads": loads,
            "kkt_curvature": curvature}


def strong_n16_full_interval_jacobian(
        psi, memory, metric_field, forcing, resolvent_data,
        optimizer_derivative, a=Fraction(1, 5), b=Fraction(1, 20),
        c=Fraction(1, 50), r=Fraction(4, 5), delta=Fraction(1, 10),
        eta=Fraction(1, 10), mu=Fraction(1), lam=Fraction(1, 5),
        kappa=Fraction(1, 10), tanh_bits=80, bits=80):
    """Assemble an interval enclosure of the complete 63x63 TSCO Jacobian.

    Inputs are interval boxes for (psi, memory, metric field, forcing), the
    certified n=16 P/R resolvent data and their 15 logit derivatives, and
    the interval metric-optimizer derivative d(z+)/d(psi). This routine
    encloses the derivative over the supplied boxes; it does not prove that
    those boxes contain a fixed point.
    """
    psi = [as_interval(x) for x in psi]
    memory = [as_interval(x) for x in memory]
    metric_field = [as_interval(x) for x in metric_field]
    forcing = [as_interval(x) for x in forcing]
    n = 16
    if any(len(v) != n for v in (psi, memory, metric_field, forcing)):
        raise ValueError("all n=16 state and forcing vectors must have length 16")
    P = resolvent_data["P"]["inverse"]
    R = resolvent_data["R"]["inverse"]
    resolvent_derivatives = strong_n16_resolvent_logit_derivatives(
        resolvent_data, bits=bits
    )
    dP = resolvent_derivatives["dP_dz"]
    dR = resolvent_derivatives["dR_dz"]
    G = optimizer_derivative["dlogits_dpsi"]
    if any(len(M) != n or any(len(row) != n for row in M)
           for M in (P, R)):
        raise ValueError("resolvent matrices must be 16x16")
    if len(G) != n-1 or any(len(row) != n for row in G):
        raise ValueError("optimizer derivative must be 15x16")
    if len(dP) != n-1 or len(dR) != n-1:
        raise ValueError("resolvent derivative families must have 15 matrices")

    a, b, c, r, delta = map(Q, (a, b, c, r, delta))
    eta, mu, lam, kappa = map(Q, (eta, mu, lam, kappa))
    m = mu + lam
    Ppsi = interval_matvec(P, psi)
    preactivation = [
        a*Ppsi[i] + b*memory[i] + c*(metric_field[i]-1) + forcing[i]
        for i in range(n)
    ]
    field_tanh = [tanh_interval(x, tanh_bits) for x in preactivation]
    field_slope = [RI.point(1)-x.square() for x in field_tanh]
    psi_tanh = [tanh_interval(x, tanh_bits) for x in psi]
    memory_slope = [RI.point(1)-x.square() for x in psi_tanh]
    hfield = [
        RI.point(1) + (lam*kappa/m)*psi[i].square()
        for i in range(n)
    ]

    dim = 4*n-1
    # Reuse geometry-to-resolvent Jacobian-vector products across all
    # affected output rows. Recomputing these inside the row loops caused
    # hundreds of identical 16x16 interval matvecs.
    dPpsi = [interval_matvec(dP[k], psi) for k in range(n-1)]
    dR_metric = [interval_matvec(dR[k], metric_field)
                 for k in range(n-1)]
    dR_hfield = [interval_matvec(dR[k], hfield)
                 for k in range(n-1)]

    J = [[RI.point(0) for _ in range(dim)] for _ in range(dim)]
    # Field output rows: psi+, columns (psi, memory, g, z).
    for i in range(n):
        for j in range(n):
            J[i][j] = field_slope[i]*(a*P[i][j])
        J[i][n+i] = field_slope[i]*b
        J[i][2*n+i] = field_slope[i]*c
        for k in range(n-1):
            J[i][3*n+k] = field_slope[i]*(a*dPpsi[k][i])

    # Memory output rows.
    for i in range(n):
        for j in range(n):
            value = (1-r)*P[i][j]
            if i == j:
                value = value + (1-r)*delta*memory_slope[i]
            J[n+i][j] = value
        J[n+i][n+i] = RI.point(r)
        for k in range(n-1):
            J[n+i][3*n+k] = (1-r)*dPpsi[k][i]

    # Metric-field output rows.
    metric_psi_gain = eta*2*lam*kappa
    for i in range(n):
        for j in range(n):
            J[2*n+i][2*n+j] = R[i][j]
            J[2*n+i][j] = metric_psi_gain*R[i][j]*psi[j]
        for k in range(n-1):
            J[2*n+i][3*n+k] = (
                dR_metric[k][i] + eta*m*dR_hfield[k][i]
            )

    # Metric optimizer output rows.
    for k in range(n-1):
        for j in range(n):
            J[3*n+k][j] = G[k][j]
    return J



def _log_atanh_bounds(value, bits=128):
    """Enclose log(value) for rational value in [1,2] by an atanh series."""
    value = Q(value)
    if value < 1 or value > 2 or bits < 8:
        raise ValueError("log series input must lie in [1,2] and bits >= 8")
    t = (value-1)/(value+1)
    t2 = t*t
    total = Fraction(0)
    power = t
    terms = max(16, bits)
    for k in range(terms):
        total += power/Fraction(2*k+1)
        power *= t2
    tail = 2*power/(Fraction(2*terms+1)*(1-t2)) if t else Fraction(0)
    return RI(2*total, 2*total+tail)


def log_fraction_bounds(value, bits=128):
    """Outward rational enclosure of log(x), x>0, with exact power-of-two reduction."""
    value = Q(value)
    if value <= 0 or bits < 8:
        raise ValueError("log requires a positive rational and bits >= 8")
    k = 0
    reduced = value
    while reduced < 1:
        reduced *= 2
        k -= 1
    while reduced >= 2:
        reduced /= 2
        k += 1
    log_reduced = _log_atanh_bounds(reduced, bits)
    log_two = _log_atanh_bounds(Fraction(2), bits)
    return log_reduced + k*log_two


def log_interval(value, bits=128):
    """Monotone outward enclosure of log on a strictly positive interval."""
    value = as_interval(value)
    if value.lo <= 0:
        raise ValueError("log interval must be strictly positive")
    return RI(log_fraction_bounds(value.lo, bits).lo,
              log_fraction_bounds(value.hi, bits).hi)


def _optimizer_length_at_multiplier(multiplier, load, theta, bits=160):
    """Interval enclosure of one KKT edge length at rational multiplier/load."""
    multiplier, load, theta = Q(multiplier), Q(load), Q(theta)
    radicand = theta*theta + 2*multiplier*load
    root = sqrt_fraction_bounds(radicand, bits)
    return (RI.point(theta)+root)/(2*multiplier)


def _optimizer_multiplier_root(loads, theta, bits=160, iterations=220):
    """Bracket the unique multiplier for sum_i ell_i(lambda,loads_i)=1."""
    loads = [Q(x) for x in loads]
    theta = Q(theta)
    if not loads or any(x <= 0 for x in loads) or theta <= 0:
        raise ValueError("optimizer loads and theta must be positive")
    def total(lam):
        return sum((_optimizer_length_at_multiplier(lam, q, theta, bits)
                    for q in loads), RI.point(0))
    lo = Fraction(1)
    while total(lo).lo < 1:
        lo /= 2
    hi = Fraction(1)
    while total(hi).hi > 1:
        hi *= 2
    for _ in range(iterations):
        mid = (lo+hi)/2
        value = total(mid)
        if value.lo > 1:
            lo = mid
        elif value.hi < 1:
            hi = mid
        else:
            # The exact sum is too close to one for this square-root
            # precision; retain the already valid enclosing bracket.
            break
    return RI(lo, hi)


def strong_n16_metric_optimizer_enclosure(
        psi, q0=Fraction(1, 100), chi=Fraction(10),
        theta=Fraction(1, 20), bits=160, log_bits=128):
    """Enclose the tau=0 metric optimizer and its 15 log-ratio outputs.

    Monotonicity in each load brackets the common KKT multiplier between
    the all-lower-load and all-upper-load scalar roots. This encloses the
    optimizer for every field vector in the supplied interval box.
    """
    field = [as_interval(x) for x in psi]
    if len(field) != 16:
        raise ValueError("strong n=16 optimizer requires 16 field intervals")
    q0, chi, theta = Q(q0), Q(chi), Q(theta)
    if q0 <= 0 or chi < 0 or theta <= 0:
        raise ValueError("require q0>0, chi>=0, theta>0")
    edge = [_dyadic_add(field[(i+1) % 16], -field[i], bits)
            for i in range(16)]
    loads = [_dyadic_add(
        RI.point(q0),
        _dyadic_mul(RI.point(chi),
                    _dyadic_mul(edge[i], edge[i], bits), bits)
    ) for i in range(16)]
    lambda_lo = _optimizer_multiplier_root(
        [x.lo for x in loads], theta, bits
    ).lo
    lambda_hi = _optimizer_multiplier_root(
        [x.hi for x in loads], theta, bits
    ).hi
    lengths = []
    for load in loads:
        lower = _optimizer_length_at_multiplier(
            lambda_hi, load.lo, theta, bits
        ).lo
        upper = _optimizer_length_at_multiplier(
            lambda_lo, load.hi, theta, bits
        ).hi
        lengths.append(RI(lower, upper))
    if any(x.lo <= 0 for x in lengths):
        raise ArithmeticError("optimizer interval lost strict positivity")
    logits = [log_interval(lengths[i]/lengths[-1], log_bits)
              for i in range(15)]
    return {"lengths": lengths, "logits": logits,
            "loads": loads, "multiplier": RI(lambda_lo, lambda_hi)}


def strong_n16_interval_map_residual(
        psi, memory, metric_field, logits, forcing, resolvent_data,
        q0=Fraction(1, 100), chi=Fraction(10),
        theta=Fraction(1, 20), a=Fraction(1, 5),
        b=Fraction(1, 20), c=Fraction(1, 50),
        r=Fraction(4, 5), delta=Fraction(1, 10),
        eta=Fraction(1, 10), mu=Fraction(1),
        lam=Fraction(1, 5), kappa=Fraction(1, 10),
        bits=128, tanh_bits=128, log_bits=128):
    """Enclose F(y)-y for y=(psi,memory,g,logits) in n=16 coordinates.

    The caller supplies P/R inverse enclosures covering the current logit
    box. The optimizer output is enclosed independently from the field box.
    """
    psi = [as_interval(x) for x in psi]
    memory = [as_interval(x) for x in memory]
    metric_field = [as_interval(x) for x in metric_field]
    logits = [as_interval(x) for x in logits]
    forcing = [as_interval(x) for x in forcing]
    if any(len(v) != 16 for v in (psi, memory, metric_field, forcing)):
        raise ValueError("state and forcing blocks must each have length 16")
    if len(logits) != 15:
        raise ValueError("logit block must have length 15")
    P, R = resolvent_data["P"]["inverse"], resolvent_data["R"]["inverse"]
    if len(P) != 16 or len(R) != 16:
        raise ValueError("resolvent enclosures must be 16x16")
    a, b, c, r, delta = map(Q, (a, b, c, r, delta))
    eta, mu, lam, kappa = map(Q, (eta, mu, lam, kappa))
    m = mu+lam
    Ppsi = interval_matvec(P, psi)
    preactivation = [a*Ppsi[i]+b*memory[i]+c*(metric_field[i]-1)
                     +forcing[i] for i in range(16)]
    psi_next = [tanh_interval(x, tanh_bits) for x in preactivation]
    psi_tanh = [tanh_interval(x, tanh_bits) for x in psi]
    memory_next = [
        r*memory[i]+(1-r)*(Ppsi[i]+delta*psi_tanh[i])
        for i in range(16)
    ]
    hfield = [RI.point(1)+(lam*kappa/m)*psi[i].square()
              for i in range(16)]
    Rg = interval_matvec(R, metric_field)
    Rh = interval_matvec(R, hfield)
    metric_next = [Rg[i]+eta*m*Rh[i] for i in range(16)]
    optimizer = strong_n16_metric_optimizer_enclosure(
        psi, q0=q0, chi=chi, theta=theta, bits=bits,
        log_bits=log_bits
    )
    mapped = psi_next+memory_next+metric_next+optimizer["logits"]
    current = psi+memory+metric_field+logits
    residual = [mapped[i]-current[i] for i in range(63)]
    return {"residual": residual, "mapped_state": mapped,
            "optimizer": optimizer}

def fixed_point_equation_jacobian(map_jacobian):
    """Convert an interval DT enclosure into DG=DT-I for G(x)=T(x)-x."""
    J = [[as_interval(x) for x in row] for row in map_jacobian]
    n = len(J)
    if n == 0 or any(len(row) != n for row in J):
        raise ValueError("map Jacobian enclosure must be nonempty and square")
    return [[J[i][j]-RI.point(int(i == j)) for j in range(n)]
            for i in range(n)]


def krawczyk_inclusion(center, radii, residual, jacobian, preconditioner,
                       weights=None, dyadic_bits=None):
    """Verify a rational Krawczyk inclusion for an interval Jacobian box.

    center and radii define B=center+[-radii,radii]. residual encloses
    F(center), jacobian encloses DF(B), and preconditioner is a rational
    point matrix C. Returns the Krawczyk image and exact strict-inclusion
    and contraction checks.

    The uniqueness check uses ||I-C*DF(B)||_w < 1. This same strict bound
    proves C nonsingular: if C were singular, C*J would be singular for
    every enclosed J, so I-C*J would have eigenvalue one. Optional positive
    weights select the weighted infinity norm for this test. If the bound
    is not below one, preconditioner nonsingularity is not certified here.
    """
    x0 = [Q(x) for x in center]
    rad = [Q(x) for x in radii]
    f0 = [as_interval(x) for x in residual]
    J = [[as_interval(x) for x in row] for row in jacobian]
    C = [[Q(x) for x in row] for row in preconditioner]
    n = len(x0)
    if n == 0 or len(rad) != n or len(f0) != n:
        raise ValueError("center, radii, and residual must have equal nonzero size")
    if len(J) != n or any(len(row) != n for row in J):
        raise ValueError("Jacobian enclosure must be square and match state size")
    if len(C) != n or any(len(row) != n for row in C):
        raise ValueError("preconditioner must be square and match state size")
    if any(r <= 0 for r in rad):
        raise ValueError("all box radii must be strictly positive")
    w = [Fraction(1)]*n if weights is None else [Q(x) for x in weights]
    if len(w) != n or any(x <= 0 for x in w):
        raise ValueError("weights must be positive and match state dimension")
    if dyadic_bits is None:
        CJ = interval_matmul(C, J)
        correction = interval_matvec(C, f0)
    else:
        if not isinstance(dyadic_bits, int) or dyadic_bits < 16:
            raise ValueError("dyadic_bits must be an integer >= 16")
        C_interval = [[RI.point(x) for x in row] for row in C]
        CJ = _dyadic_matmul(C_interval, J, dyadic_bits)
        correction = _dyadic_matvec(C_interval, f0, dyadic_bits)
    defect = [[RI.point(int(i == j))-CJ[i][j] for j in range(n)]
              for i in range(n)]
    beta = max((
        sum((defect[i][j].abs_upper()*w[j] for j in range(n)),
            Fraction(0))/w[i]
        for i in range(n)
    ), default=Fraction(0))
    centered = [RI.point(x0[i])-correction[i] for i in range(n)]
    # For D_ij=[a,b] and t_j in [-r_j,r_j], the exact interval
    # product is [-max(|a|,|b|)r_j, +max(|a|,|b|)r_j]. Summing these
    # symmetric products therefore needs only one rational radius sum.
    spread = []
    for i in range(n):
        spread_radius = sum((
            defect[i][j].abs_upper()*rad[j] for j in range(n)
        ), Fraction(0))
        spread.append(RI(-spread_radius, spread_radius))
    image = [centered[i]+spread[i] for i in range(n)]
    box = [RI(x0[i]-rad[i], x0[i]+rad[i]) for i in range(n)]
    strict = all(box[i].lo < image[i].lo and image[i].hi < box[i].hi
                 for i in range(n))
    # beta<1 itself proves C nonsingular. If C were singular, C*J
    # would be singular, so I-C*J would have eigenvalue 1 and its induced
    # weighted norm could not be <1.
    preconditioner_nonsingularity_certified = beta < 1
    return {"image": image, "box": box, "defect": defect,
            "contraction_bound": beta, "strict_inclusion": strict,
            "preconditioner_nonsingularity_certified":
                preconditioner_nonsingularity_certified,
            "unique_zero_certificate": bool(
                strict and preconditioner_nonsingularity_certified
            )}



def rational_krawczyk_preconditioner(jacobian, decimal_digits=12):
    """Invert a rounded midpoint of the equation Jacobian supplied by caller.

    For a fixed-point equation G(x)=T(x)-x, caller must supply DG=DT-I.
    The Krawczyk defect is then I-C*DG(B), and C approximates DG(center)^-1.
    This helper does not decide which nonlinear equation is being certified.
    The full interval Krawczyk check validates C against the supplied box.
    """
    J = [[as_interval(x) for x in row] for row in jacobian]
    n = len(J)
    if n == 0 or any(len(row) != n for row in J):
        raise ValueError("Jacobian enclosure must be nonempty and square")
    if decimal_digits < 0:
        raise ValueError("decimal_digits must be nonnegative")
    return _rational_midpoint_inverse(J, decimal_digits)
