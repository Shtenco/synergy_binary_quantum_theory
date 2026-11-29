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


## Rigorous logit-to-length enclosure

The coupled map is parameterized by
\\[
z_i=\\log(\\ell_i/\\ell_n),\\quad i<n,
\\qquad
\\ell=\\operatorname{softmax}(z_1,\\ldots,z_{n-1},0).
\\]
The interval layer now implements exact-rational enclosures of \\(e^x\\)
and \\(\\tanh x\\). For rational \\(x\\), the exponential routine
uses exact range reduction \\(x=2^s y\\), \\(|y|\\le1/2\\), a rational
Taylor polynomial, and a geometric upper bound on the absolute tail.
Repeated interval squaring then encloses \\(e^x\\). Monotonicity extends
this to interval endpoints. The hyperbolic tangent is enclosed using
\\[
\\tanh x=\\frac{e^{2x}-1}{e^{2x}+1}.
\\]

`softmax_logit_intervals` maps an interval box in the 15 independent
logits to strictly positive rational intervals for all 16 lengths. Its
component intervals may overestimate because the common denominator
dependency is discarded, but they rigorously contain every softmax vector
generated by the input box. `interval_cycle_matrices_from_logits` then
builds interval lengths, dual masses, stiffness and the reversible
Laplacian directly from the state-coordinate box.

This closes a missing transformation primitive. It does not yet provide
the actual numerical/rational logit box around the n=16 fixed point, and
therefore does not yet certify that model's resolvents. In particular,
interval dependency may make a wide logit box unusable; the next step must
start from a narrow validated center box and test whether the M-matrix
preconditioners pass.

## Transcendental enclosure caveat

The Taylor remainder is bounded in absolute value by the first omitted
term divided by \\(1-|y|/(N+2)\\), valid for \\(|y|\\le1/2\\).
All endpoints and tail bounds are rational. No floating-point exponential
or hyperbolic tangent is used in these routines.
