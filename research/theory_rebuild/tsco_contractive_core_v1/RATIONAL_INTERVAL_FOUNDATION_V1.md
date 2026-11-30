# Rational interval foundation for the TSCO neighborhood proof

## Scope

This step adds exact rational interval arithmetic for finite-dimensional
matrix expressions and a verified inverse test based on a rational
preconditioner. It is infrastructure, not yet the requested interval
certificate for the strongly coupled TSCO fixed point.

The implementation uses `fractions.Fraction` endpoints. Addition,
subtraction, multiplication, squaring, and reciprocal operations are exact;
there is no floating-point rounding in these operations.

## Verified inverse lemma

Let \\(A\\) range over a square interval matrix family and let \\(R\\)
be a fixed rational matrix. Form the interval matrix
\\[
E=I-RA.
\\]
If exact interval arithmetic proves
\\[
\\sup_{A}\\|I-RA\\|_\\infty\\leq\\eta<1,
\\]
then every matrix in the family is nonsingular. Indeed, for every such
matrix, \\(RA=I-E\\), and the Neumann series gives
\\[
(RA)^{-1}=\\sum_{k=0}^\\infty E^k,
\\qquad
\\|(RA)^{-1}\\|_\\infty\\leq(1-\\eta)^{-1}.
\\]
Since \\(RA\\) is nonsingular and square, both \\(R\\) and \\(A\\)
are nonsingular. In applications, choose \\(R\\) as a rational
approximation to the inverse of the midpoint matrix. The check itself is
exact and applies uniformly to the entire interval family.

This is useful for enclosing the resolvents
\\[
P(\\ell)=(I+\\sigma L(\\ell))^{-1},\\qquad
R(\\ell)=[I+\\eta(\\alpha L(\\ell)+mI)]^{-1},
\\]
and for validating linear systems in the interval Jacobian calculation.
It does not by itself bound the nonlinear derivative: interval enclosures
for the entries of \\(L(\\ell)\\), the state, and all derivative blocks
are still required.

## Exact rational enclosure route for the coupled map

The state has dimension \\(4n-1=63\\) at \\(n=16\\), in coordinates
\\((\\psi,I,g,z)\\), with \\(z_i=\\log(\\ell_i/\\ell_n)\\).
A rigorous certificate must proceed in this order:

1. Enclose the forcing values \\(4\\sin(2\\pi i/16)\\) by rational
   intervals. Values at quarter-turns are exact; the remaining values need
   a certified algebraic enclosure for \\(\\sqrt2\\).
2. Enclose a candidate center state and prove a fixed-point inclusion
   (interval Newton/Krawczyk or a validated contraction ball).
3. Convert the coordinate ball into positive length intervals using
   a validated exponential/softmax enclosure. Prove \\(\\ell_i>0\\)
   throughout the ball.
4. Build interval enclosures for mass, stiffness, \\(L\\), and the
   resolvents. Use the preconditioned Neumann lemma above to certify
   inverse systems; do not treat a floating-point matrix inverse as exact.
5. Propagate the analytic block derivative formulas through interval
   arithmetic, including the KKT multiplier derivative for the optimizer.
6. With the already chosen positive rational weight vector \\(w\\),
   prove every row inequality
   \\[
   \\sum_j (C_{ij}+E_{ij})w_j\\leq 0.95w_i.
   \\]
7. Enclose the center residual and verify the self-map condition
   \\(\\varepsilon+0.95r\\leq r\\).

Only after all seven checks pass may the local Banach theorem be applied
to the actual strongly coupled TSCO map.

## Current status and explicit non-claims

- Exact rational interval primitives and a Neumann inverse verifier are
  implemented.
- Synthetic tests exercise interval arithmetic and the inverse criterion.
- No certified interval enclosure of the TSCO fixed point has been
  computed.
- No interval enclosure of the 63-by-63 Jacobian or its variation over a
  ball has been computed.
- No local contraction claim for the strongly coupled example is made.

The next implementation gate is a validated enclosure of the center state
and the two resolvents. The trigonometric forcing should be enclosed exactly
before using the state solver; otherwise a certificate would apply only to
rounded forcing data, not to the stated model.


## Exact forcing enclosure for the 16-cycle

The prescribed forcing is not inserted as rounded binary64 samples. The
identities
\\[
4\\sin(\\pi/8)=2\\sqrt{2-\\sqrt2},\\quad
4\\sin(\\pi/4)=2\\sqrt2,\\quad
4\\sin(3\\pi/8)=2\\sqrt{2+\\sqrt2}
\\]
and reflection/half-period symmetries reduce all 16 entries to rational
interval enclosures of nested square roots. The helper
`forcing_n16_enclosures(bits=96)` computes dyadic outward bounds using
integer square roots and exact rational arithmetic. Thus the forcing vector
for the stated n=16 example can be represented by exact rational intervals
without evaluating sine in floating point.

This closes only the forcing-data enclosure gate. It does not enclose the
fixed point or any derivative.


## Entrywise inverse enclosure, not merely nonsingularity

The implementation now goes beyond the scalar Neumann norm check. Given
an interval matrix family \\(A\\) and rational point preconditioner
\\(R\\), form \\(D=I-RA\\) and the nonnegative rational matrix
\\[
B_{ij}=\\sup |D_{ij}|.
\\]
If \\(I-B\\) is a nonsingular M-matrix, certified here by an exact
rational inverse with every entry nonnegative, then
\\[
|(I-D)^{-1}-I|\\leq(I-B)^{-1}B
\\]
entrywise. Consequently,
\\[
|A^{-1}-R|\\leq (I-B)^{-1}B|R|.
\\]
The code returns explicit rational intervals
\\[
A^{-1}_{ij}\\in
[R_{ij}-\\Delta_{ij},R_{ij}+\\Delta_{ij}],
\\quad
\\Delta=(I-B)^{-1}B|R|.
\\]
This is a rigorous entrywise enclosure for every matrix in the input
interval family. The M-matrix check is exact; it is stronger and more
informative than merely reporting that a floating-point inverse exists.

## Cycle-specific resolvent builder

`cycle_laplacian_interval` constructs interval enclosures for dual masses,
stiffness, and the reversible cycle Laplacian from strictly positive edge
length intervals. `cycle_resolvent_interval_enclosures` then builds
\\[
A_P=I+\\sigma L,\\qquad
A_R=I+\\eta(\\alpha L+mI)
\\]
and applies the entrywise inverse enclosure separately to both matrices.
If the two rational preconditioners pass the M-matrix tests, the returned
interval matrices rigorously enclose the two resolvents for all admissible
length vectors represented by the supplied intervals.

A four-cycle with exactly uniform rational edge lengths is included as an
exact regression case: its resolvent preconditioners can be computed by
rational Gauss-Jordan elimination, yielding zero defect intervals.

## Precise boundary of the result

The generic interval-resolvent machinery and its cycle assembly are now
implemented. This does **not** mean the strongly coupled n=16 TSCO
resolvents have been certified: no interval box for the 16 edge lengths
around the computed fixed point has yet been constructed, and no rational
preconditioners for that box have yet passed the M-matrix checks. The
next task is to construct that state/length box and produce the two
actual 16-by-16 resolvent enclosures.



## Rational Krawczyk inclusion verifier

The interval module now includes a generic exact-rational Krawczyk verifier.
Given a rational box center (x_0), positive component radii (r), an
interval enclosure of (F(x_0)), an interval Jacobian enclosure (J(B)),
and a nonsingular rational preconditioner (C), it forms
[
K=x_0-CF(x_0)+(I-CJ(B))[-r,r].
]
The symmetric box multiplication is performed explicitly; this matters
when an entry of (I-CJ(B)) is one-sided rather than centered at zero.

The verifier checks strict componentwise inclusion (K\subset\operatorname{int}B)
and computes the exact rational weighted infinity-norm bound
[
\beta=\max_i\frac{1}{w_i}
\sum_j\sup|(I-CJ(B))_{ij}|w_j
]
for optional positive rational weights (w). It rejects singular (C)
using exact Gauss-Jordan inversion. If strict inclusion holds and
\(\beta<1\), the returned flag certifies a unique zero in the box under
the stated interval-Jacobian hypotheses.

Synthetic scalar tests cover successful inclusion, one-sided defect
multiplication, and failed inclusion. They have been committed but not
executed by CI. This is generic proof infrastructure only: the strong
(n=16) model still lacks a validated 63-dimensional residual and a
state box whose inclusion has been established.


A helper now constructs a rational candidate preconditioner by exactly
inverting a decimal-rationalized midpoint of J(B), as required by the
Krawczyk defect I-CJ(B). This is not itself a proof: the complete interval Krawczyk check still verifies nonsingularity
of the candidate and strict inclusion using the full interval Jacobian.


## Interval logarithm, metric optimizer, and complete map residual

The interval foundation now includes:
- `log_fraction_bounds` and `log_interval`, using exact rational power-of-two reduction and a geometric tail bound for the atanh series;
- `strong_n16_metric_optimizer_enclosure`, which brackets the KKT multiplier using monotonicity in the load vector, then encloses all 16 lengths and 15 log-length ratios;
- `strong_n16_interval_map_residual`, which encloses the complete 63-dimensional residual (F(y)-y) for the strong n=16 map when supplied with P/R inverse enclosures covering the input logit box.

The KKT multiplier bracket is certified by endpoint inequalities: the lower multiplier endpoint has total-length lower bound at least one, and the upper endpoint has total-length upper bound at most one. The root is monotone decreasing in the multiplier and increasing in every load.

These routines provide the residual side of a future Krawczyk check. They do not by themselves show that the chosen state box contains a zero. In particular, the float64 stationary point has not yet been enclosed in all 63 coordinates, and no strict Krawczyk inclusion has been computed.


## Strong n=16 Krawczyk candidate assembly

Added `strong_n16_krawczyk_candidate.py` to assemble the 63-dimensional rational center and box, resolvent enclosures over the logit box, the fixed-point residual T(x0)-x0, the interval equation Jacobian DT(B)-I, the optimizer derivative using the optimizer's own interval output lengths, and the rational Krawczyk preconditioner. A first draft incorrectly supplied T(x0) and DT(B); that mismatch has been corrected. The driver has not yet been executed in the repository environment; no strong-coupling proof is claimed.


## Krawczyk preconditioner: proposal versus proof

The strong n=16 driver no longer performs an exact rational Gauss-Jordan
inverse of its 63x63 midpoint Jacobian. It computes a floating-point inverse
of the interval midpoint, converts every entry to an exact decimal rational,
and treats this matrix only as a candidate preconditioner C. No floating-point
claim is used in the final acceptance decision.

The verifier forms I-C DG(B) with exact rational interval arithmetic and
computes an exact weighted induced-norm upper bound beta. If beta<1, then C
is necessarily nonsingular: if C were singular, C DG(x) would be singular
for every x, so I-C DG(x) would have eigenvalue 1, contradicting the strict
norm bound. Therefore the same exact test supplies the needed nonsingularity
condition without explicitly inverting C. When beta>=1, the verifier does
not certify nonsingularity or uniqueness.

For the center correction, the driver separately encloses the resolvents at
the rational center logits (zero logit radius). The full logit-box resolvents
are retained for DG(B). This avoids contaminating G(x0) with variation that
belongs only to the derivative box while preserving validated enclosures.

This is a computational acceleration, not a relaxation: every coefficient
of C is rational, the residual and Jacobian are interval enclosures, and the
strict-inclusion and weighted-defect decisions remain exact. The candidate
has not yet passed the complete 63D Krawczyk inclusion.


## Exact interval arithmetic performance path

`RI.__mul__` now has a scalar-point fast path. If one operand is the
point interval [c,c], the product is formed directly from the two ordered
endpoint products, with order reversed for c<0. This is exactly equivalent
to the four-corner interval product and does not use floating-point
rounding. It accelerates rational-preconditioner times interval-Jacobian
products without changing the enclosure.

The 63x63 Jacobian assembler also computes each of the 15 interval vectors
(dP/dz_k) psi, (dR/dz_k) g, and (dR/dz_k) h only once and reuses them for
all dependent output rows. This removes repeated identical interval
matrix-vector products; it does not alter any derivative formula.

Candidate positive weights are now proposed from a floating majorant
|I-C mid(DG)|+|C| rad(DG), rather than from the roundoff-scale midpoint
defect alone. The proposal includes interval width; it remains only a
heuristic for selecting weights. The exact Fraction verifier evaluates the
actual interval defect and remains the sole pass/fail gate.

The CI candidate step now uses `--require-certificate` and fails unless
the exact strict inclusion and weighted beta<1 conditions both hold. Its JSON
diagnostic report is uploaded with `actions/upload-artifact` even if the
certificate gate fails. Thus a green workflow is tied to the actual
mathematical certificate, not merely execution of the candidate program.


## Outward-dyadic acceleration inside the 63D Krawczyk operator

`krawczyk_inclusion` accepts an optional `dyadic_bits` setting.
When enabled, the products C*DG(B) and C*G(x0) are accumulated with outward
rounding to a dyadic grid after each scalar product and addition. For 128
bits, each rounded interval endpoint is a multiple of 2^-128. This caps
intermediate Fraction denominator growth; it does not replace intervals by
floating point. Every rounding is outward, so the exact rational products
remain enclosed.

The term D[-r,r] is also computed through its exact symmetric radius:
for D_ij=[a,b], the product interval is exactly
[-max(|a|,|b|)r_j, +max(|a|,|b|)r_j]. Summing these radii gives the same
interval hull as general interval multiplication, using fewer rational
operations.

The candidate uses 128-bit dyadic Krawczyk products while the final beta,
strict-inclusion, and nonsingularity tests remain exact rational comparisons
on the outward-enclosed values. A regression checks that the dyadic Krawczyk
image contains the exact-rational image for a scalar example.


## Integer-accumulated dyadic products

The dyadic matrix kernels now use integer endpoint pairs instead of
repeated Fraction operations. At scale S=2^bits, each rational interval
[a,b] is enclosed by integer endpoints
[ floor(a S), ceil(b S) ] / S using integer division only. For two such
intervals, the four endpoint products are integers over S^2. A full dot
product accumulates the minimum and maximum corner products as integers;
one final floor/ceil division by S gives an outward enclosure on the 1/S
grid. The same procedure is used for matrix-vector products.

This is algebraically an interval matrix product: each input interval is
first enlarged to its dyadic enclosure, interval multiplication is bounded
by all four corners, and addition is exact at the common S^2 scale before
the final outward rounding. It uses no binary floating-point values.
Consequently the result contains the exact rational interval product.

Regression tests compare these kernels against the exact Fraction
`interval_matmul` and `interval_matvec` implementations on mixed-sign
rational intervals. The Krawczyk 63x63 products benefit most because the
integer work is performed with bounded-size numerators and a fixed scale,
rather than carrying variable rational denominators through every term.
