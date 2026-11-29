# Rational center majorant and neighborhood uncertainty budget

Date: 2026-11-30

## 1. Logical status

This note turns the computed positive-majorant observation into an exact
finite-arithmetic check for the binary64 matrix emitted by the current
analytic-Jacobian implementation. It does not yet certify the exact real
derivative or a nonlinear neighborhood.

## 2. Rational weighted-norm lemma

Let J0 be a d-by-d matrix and let w in Q^d be strictly positive. If
[
\sum_{j=1}^d |(J_0)_{ij}|w_j\le q_0w_i
\quad\text{for every }i,\qquad q_0<1,
]
then
[
\|J_0h\|_{w,\infty}\le q_0\|h\|_{w,\infty},
\qquad
\|h\|_{w,\infty}=\max_i |h_i|/w_i.
]
This follows directly by taking absolute values componentwise. Once w is
rational, every row inequality can be checked using exact rational arithmetic.

The script rationalizes a numerical Perron vector and interprets each
binary64 entry of |J0| as its exact rational representation. It then checks
all row ratios with Python Fraction. This certifies the represented center
matrix only, not the exact derivative of the real-valued map.

## 3. Explicit neighborhood robustness budget

Assume an exact center Jacobian J* and a rational positive vector w are
available. Suppose an entrywise neighborhood enclosure satisfies
[
|J(y)-J_*|\le E,\qquad y\in B(y_*,r),
]
for a nonnegative matrix E. If
[
|J_*|w\le q_0w
]
and
[
Ew\le(q_{\rm target}-q_0)w,\qquad q_{\rm target}<1,
]
then throughout the box
[
|J(y)|w\le (|J_*|+E)w\le q_{\rm target}w.
]
The nonlinear map is therefore contractive on any convex invariant box
where this derivative enclosure holds.

For each row, the center computation reports the budget
[
b_i=q_{\rm target}-\frac{(|J_0|w)_i}{w_i}.
]
An interval derivative implementation must establish
[
\sum_j E_{ij}w_j\le b_iw_i
]
for all 63 rows. This makes the remaining Jacobian-neighborhood obligation
a finite list of explicit inequalities. The default target is 0.95.

## 4. Fixed-point existence is a separate obligation

A derivative estimate alone does not establish a fixed point in the box.
One must additionally prove either that the nonlinear map sends the closed
box into itself, or that a preconditioned interval Newton/Krawczyk operator
maps the box strictly into itself.

If a fixed point is enclosed and the derivative estimate holds throughout
the box, Banach's theorem gives uniqueness in that box and local geometric
convergence. No global uniqueness follows.

## 5. Reproducibility

Run: python rational_majorant_certificate.py

The output contains rational weights, exact rational row ratios, and
positive row uncertainty budgets. The fixed point and center Jacobian are
still generated in float64 by the existing routines. No interval enclosure
of the real Jacobian or Krawczyk inclusion is claimed.
