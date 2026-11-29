#!/usr/bin/env python3
"""Exact-rational checker for an a-posteriori contraction-ball certificate.

All inputs are rational enclosures supplied by a future interval evaluator.
This module does not itself produce interval bounds for the TSCO map.
"""
from fractions import Fraction


def F(value):
    return value if isinstance(value, Fraction) else Fraction(value)


def verify_ball_certificate(weights, center_residual, jacobian_center_abs,
                            jacobian_variation, radius, q_target):
    """Check a sufficient Banach self-map certificate using exact fractions.

    Required data:
      weights[i] > 0;
      |J(center)| is bounded entrywise by jacobian_center_abs;
      |J(y)-J(center)| is bounded entrywise by jacobian_variation
          throughout the closed weighted-norm ball;
      center_residual[i] bounds |T(y0)-y0| componentwise;
      radius is the radius in ||.||_{w,infinity}.

    Returns the exact maximum center and total weighted row ratios, and
    checks ||T(y0)-y0||_w + q_target*radius <= radius.
    """
    w = [F(x) for x in weights]
    residual = [F(x) for x in center_residual]
    C = [[F(x) for x in row] for row in jacobian_center_abs]
    E = [[F(x) for x in row] for row in jacobian_variation]
    r = F(radius)
    q = F(q_target)
    d = len(w)
    if d == 0 or len(residual) != d or len(C) != d or len(E) != d:
        raise ValueError("incompatible dimensions")
    if any(len(row) != d for row in C+E):
        raise ValueError("Jacobian bounds must be square")
    if any(x <= 0 for x in w) or r <= 0 or not (0 <= q < 1):
        raise ValueError("weights/radius must be positive and q in [0,1)")
    if any(x < 0 for row in C+E for x in row):
        raise ValueError("entrywise majorants must be nonnegative")
    if any(x < 0 for x in residual):
        raise ValueError("center residual inputs must be nonnegative upper bounds")

    center_ratios = []
    total_ratios = []
    for i in range(d):
        c_row = sum((C[i][j]*w[j] for j in range(d)), Fraction(0))/w[i]
        e_row = sum((E[i][j]*w[j] for j in range(d)), Fraction(0))/w[i]
        center_ratios.append(c_row)
        total_ratios.append(c_row+e_row)
    q_center = max(center_ratios)
    q_box = max(total_ratios)
    residual_norm = max(abs(residual[i])/w[i] for i in range(d))
    self_map_bound = residual_norm + q*r

    if q_box > q:
        raise ArithmeticError("Jacobian neighborhood bound exceeds q_target")
    if self_map_bound > r:
        raise ArithmeticError("contraction ball is not proved invariant")

    return {
        "dimension": d,
        "q_center": q_center,
        "q_box": q_box,
        "residual_norm": residual_norm,
        "radius": r,
        "self_map_bound": self_map_bound,
        "self_map_margin": r-self_map_bound,
    }


def verify_weighted_jacobian_bound(weights, majorant, q_target):
    """Exact check A w <= q_target w for a nonnegative rational matrix."""
    w = [F(x) for x in weights]
    A = [[F(x) for x in row] for row in majorant]
    q = F(q_target)
    d = len(w)
    if d == 0 or len(A) != d or any(len(row) != d for row in A):
        raise ValueError("incompatible dimensions")
    if any(x <= 0 for x in w) or not (0 <= q < 1):
        raise ValueError("invalid weights or target")
    ratios = [
        sum((A[i][j]*w[j] for j in range(d)), Fraction(0))/w[i]
        for i in range(d)
    ]
    bound = max(ratios)
    if bound > q:
        raise ArithmeticError("weighted row bound exceeds target")
    return bound
