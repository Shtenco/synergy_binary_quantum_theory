# Strong-coupling continuation and positive Jacobian majorant

Date: 2026-11-30

## Purpose

The previous strong-coupling calculation found one highly nonuniform stationary
state at n=16, q0=0.01, chi=10. This note tests whether local stability persists
along a parameter branch and whether a positive weighted norm can replace a
dense Lyapunov matrix in a future computer-assisted proof.

All values below are floating-point diagnostics. They are not interval
enclosures and do not prove existence or uniqueness of the stationary branch.

## Continuation experiment

Keep the complete coupled equations, forcing
\[
u_i=4\sin(2\pi i/16),
\]
and theta=0.05 fixed. Set q0=0.01, and continue in chi using the preceding
converged state as the initial state for the next parameter.

| chi | Iterations | ell_max/ell_min | rho(J) | rho(|J|) |
|---:|---:|---:|---:|---:|
| 0 | 203 | 1.0000 | 0.892857144221 | 0.8928607321 |
| 0.01 | 172 | 1.2761 | 0.892857144202 | 0.8928711533 |
| 0.03 | 175 | 1.6961 | 0.892857144527 | 0.8928835406 |
| 0.1 | 180 | 2.7089 | 0.892857145126 | 0.8929035425 |
| 0.3 | 181 | 4.5584 | 0.892857145594 | 0.8929233724 |
| 1 | 181 | 8.4405 | 0.892857145835 | 0.8929430079 |
| 3 | 177 | 14.9664 | 0.892857145808 | 0.8929557067 |
| 10 | 173 | 27.9290 | 0.892857145677 | 0.8929640361 |
| 30 | 168 | 49.0279 | 0.892857145597 | 0.8929680555 |
| 100 | 163 | 90.2602 | 0.892857145565 | 0.8929704737 |
| 300 | 157 | 156.6778 | 0.892857145554 | 0.8929718277 |
| 1000 | 151 | 284.1731 | 0.892857145543 | 0.8929727312 |

The continuation residuals were below 2.0e-13 in the log-ratio state
coordinates. The table indicates no loss of local linear stability on this
sampled branch, even while the metric contrast grows by more than two orders
of magnitude. The absolute-Jacobian Perron root also remains below one at all
sampled points (the chi=0 matrix is reducible, so a strictly positive Perron
weight is not asserted there). This is not a proof that no bifurcation occurs between samples
or on another branch.

## Positive majorant at the reference point

At chi=10, form the entrywise absolute Jacobian
\[
A=|J_*|.
\]
The numerical Perron root is
\[
\rho(A)\approx0.892964036129510<1.
\]
A positive right Perron vector w, normalized by ||w||_infinity=1, gives
\[
\max_i (Aw)_i/w_i\approx0.892964036129512<1.
\]
Thus the computed linearization is contractive in the weighted maximum norm
\[
\|h\|_{w,\infty}=\max_i |h_i|/w_i.
\]
This is stronger and more useful than merely checking rho(J*)<1: it uses a
nonnegative majorant and has an explicit margin of approximately 0.107036.

The Perron weight vector is strongly nonuniform:
\[
\min_i w_i\approx6.4335\times10^{-5},\qquad \max_iw_i=1.
\]
That spread matters. A rigorous proof must enclose the weights away from zero
and bound the whole Jacobian throughout a neighborhood, not just at its
center.

## Dominant mode

At chi=10, the dominant eigenvalue is approximately 0.892857145676. The
eigenvector norm fractions in the (psi,I,g,z) blocks are approximately
\[
(0.008505,\ 0.004467,\ 0.999385,\ 0.033731),
\]
and the g-block aligns with the constant spatial vector to 0.99999999935.
This is consistent with the exact frozen-resolvent constant-mode eigenvalue
25/28=0.892857142857. It explains the observed slow mode, but does not by
itself bound the other modes or prove stability.

## Proof strategy opened by this result

A promising computer-assisted route is now:

1. Use the computed fixed point y0 and analytic Jacobian J(y).
2. Construct a rational or outward-rounded interval vector w>0 around the
   Perron vector of |J(y0)|.
3. Prove, on a box B(y0,r), that
   \[
   |J(y)|w\le q_{\rm loc}w,\qquad q_{\rm loc}<1.
   \]
4. Prove that the nonlinear map sends the box into itself, or use a
   preconditioned interval Newton/Krawczyk operator to establish a unique
   fixed point in the box.
5. Keep the global result separate: a local interval certificate at this
   parameter point would not imply global uniqueness or stability for all
   initial states.

The key new opportunity is the positive majorant A=|J|. It avoids having to
certify a dense 63x63 Lyapunov matrix, provided a neighborhood enclosure can
retain a strict weighted row-sum margin.

## Reproducibility

- strong_coupling_continuation.py performs the continuation and computes
  positive-majorant Perron weights.
- It reuses the analytic derivative in analytic_coupled_jacobian.py.
- The output is deterministic for the stated forcing and parameter sequence.
- This experiment is diagnostic only; no interval arithmetic is used.
