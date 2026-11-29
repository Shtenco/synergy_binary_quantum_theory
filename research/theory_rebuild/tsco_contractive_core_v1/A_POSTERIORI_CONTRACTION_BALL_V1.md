# A-posteriori contraction ball: exact finite certificate interface

Date: 2026-11-30

## 1. The missing logical link

A center Jacobian bound is not enough. To prove a local fixed point, one
needs a derivative bound throughout a neighborhood and a residual small
enough relative to the neighborhood radius. This note records the exact
criterion that joins those ingredients.

Work in the 63-dimensional log-ratio coordinates
(y=(\psi,I,g,z)\), with the weighted maximum norm
[
\|h\|_{w,\infty}=\max_i |h_i|/w_i,
\qquad w_i>0.
]

Let (T) be the coupled one-step map, (y_0) an approximate fixed point,
and
[
B_r=\{y:\|y-y_0\|_{w,\infty}\le r\}.
]

Assume the following rigorous bounds hold:

1. Center residual:
   [
   \|T(y_0)-y_0\|_{w,\infty}\le\varepsilon.
   ]
2. Uniform derivative bound throughout the convex ball:
   [
   \sup_{y\in B_r}\|DT(y)\|_{w,\infty}\le q<1.
   ]

Then for every (y\in B_r), the mean-value inequality gives
[
\|T(y)-y_0\|_{w,\infty}
\le \|T(y)-T(y_0)\|_{w,\infty}
   +\|T(y_0)-y_0\|_{w,\infty}
\le qr+\varepsilon.
]
Therefore, if
[
\boxed{\varepsilon+qr\le r,}
]
the ball is invariant. Banach's theorem then gives exactly one fixed point
in (B_r), and every iteration starting in (B_r) converges geometrically
to it. This is local uniqueness only.

## 2. Entrywise form suitable for exact checking

Suppose an interval evaluator proves
[
|DT(y_0)|\le C,\qquad
|DT(y)-DT(y_0)|\le E\quad(y\in B_r),
]
where C and E are nonnegative rational matrices. For a rational positive
weight vector w, it is sufficient to verify the finite inequalities
[
(C+E)w\le q w.
]
The residual can likewise be enclosed componentwise by rational numbers
(s_i\ge |T_i(y_0)-(y_0)_i|), giving
[
\varepsilon=\max_i s_i/w_i.
]
All inequalities can then be checked exactly with integer arithmetic.

The checker `a_posteriori_contraction_ball.py` implements precisely these
rational comparisons. It accepts C, E, s, w, r, q as inputs. It does not
generate C or E; those must come from a rigorous interval evaluation of the
analytic derivative.

## 3. Application to the strongly coupled point

Reference parameters remain
[
n=16,\quad q_0=0.01,\quad\chi=10,\quad\theta=0.05,
\quad u_i=4\sin(2\pi i/16).
]
The existing binary64 center calculation has a positive-majorant factor
near 0.893, leaving a substantial center margin against a target q=0.95.
The exact rational center audit is a prerequisite but not yet a proof about
the exact mathematical derivative.

The next implementation task is to produce rigorous C, E and s. In
particular:
- the trigonometric forcing must be enclosed, not treated as an exact
  binary64 constant if the theorem is stated for the real sine values;
- the fixed-point center must be enclosed consistently in log-ratio
  coordinates;
- the implicit metric optimizer and both metric-dependent resolvents
  require outward-rounded derivative bounds;
- the interval enclosure must preserve positivity of every edge length.

No numerical radius is declared successful in this document. The radius
must be selected only after the interval derivative variation E and
residual enclosure s have been computed.

## 4. Scope

This criterion would establish a unique locally attracting fixed point
for the specified finite 16-cycle and parameter values. It would not prove
global uniqueness, stability for all chi, or any continuum/physical claim.
