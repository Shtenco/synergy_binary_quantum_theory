#!/usr/bin/env python3
"""Exact rational interval primitives for validated finite-dimensional bounds.

Endpoints are Fractions, so every arithmetic operation is outward exact.
This module intentionally does not claim to enclose TSCO transcendental
operations or its 63-dimensional Jacobian yet.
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
