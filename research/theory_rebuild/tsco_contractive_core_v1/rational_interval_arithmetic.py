#!/usr/bin/env python3
"""Exact rational interval primitives for validated finite-dimensional bounds.

Endpoints are Fractions, so every arithmetic operation is outward exact.
This module intentionally does not claim to enclose TSCO transcendental
operations or its 63-dimensional Jacobian yet.
"""
from dataclasses import dataclass
from fractions import Fraction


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
