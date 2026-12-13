# Reverse V1–V29: original V19 current limit and V21 history identification test

Only the archived Reverse V19, V21 and the explicit original-word estimate in V27 are used. No V61 source, data or recurrence is used. V18 is the finite SO(5) K5 Euclidean carrier. V19–V27 use the declared fixed-Q4 Peter–Weyl Lorentzian word candidate. Equality of these carriers is not assumed.

## 1. Original histories fix the bare mixed current

The original V21 connection B_v = i hbar (partial_v W) W^-1, with W=exp(-i sum tau_v H_v/hbar), gives at the reference cut
  partial_u B_v(0) = [H_u,H_v]/(2 i hbar).
Thus its antisymmetric derivative is precisely C_uv=[H_u,H_v]/(i hbar), the original V19 pair current. This is a consequence of the original history coefficients, not a fitted relation. The connection contribution cancels the bare vertical commutator in the supplied V21 embedding algebra. V27 preserves these reference-slice word coefficients for every fixed finite word. This is not yet a realization of the independent V18 route shift.

## 2. New strong local limit for the unchanged V19 words

Use the four-bit reference chart b_v in {0,1}^4, x_v=x0+a b_v, a>0. N and M are fixed C^2 scalar lapse functions in this reference chart, not resolution-dependent tests. Let beta_i=N(x0) partial_i M(x0)-M(x0) partial_i N(x0).

V19 gives the exact identity (with its oriented H and pair-current convention)
  [H[N_a],H[M_a]]/(i hbar)
    = sum_edges omega_e J_e + sum_face_diagonals r_vw C_vw.
The original J_e are C_e plus six signed half-currents. There are 32 edges and 48 face diagonals; 40 distant pairs commute by the original locality theorem. The actual archived 32-by-80 doubled coefficient map A gives, for each of the four coordinate directions i and every pair v<w,
  sum_{edges e parallel i} A[e,(v,w)] = 2 (b_w[i]-b_v[i]).
All 320 integer identities verified; this four-by-80 formal map has rank four. This rank is a coefficient rank, not a derivation of four physical spatial dimensions or an operator-rank assertion.

By Taylor's theorem, uniformly on the finite cell, omega_e/a -> beta_i for edges parallel i. The face-diagonal remainder is
  r_vw = ((N_v-N_w)(M_v+M_w-M_u-M_z) -
          (M_v-M_w)(N_v+N_w-N_u-N_z))/2.
If L_N,L_M bound the gradient norms and K_N,K_M bound the Hessian operator norms on the cell, then |N_v-N_w|<=2a L_N and the mixed finite difference is at most a^2 K_N (and similarly for M), giving
  |r_vw| <= a^3 (L_N K_M+L_M K_N).
This is exact for affine lapses (r=0), and a uniform analytic bound for fixed smooth lapses, not an extrapolation of tests.

To control the actual operator factors, use the V27 bound for the unchanged declared words:
  P_n H_v P_m=0 if |n-m|>18,
  ||P_n H_v P_m|| <= C (m+18)^(15/2), C=10^9.
For a two-word product, the intermediate shell lies within 18 of m. At most 37 intermediate shells contribute, hence its block norm is <=37 C^2 (m+36)^15 and its bandwidth is 36. For the commutator multiply by 2. A shell diagonal is a direct sum of maps with orthogonal source and target shells; summing 73 diagonals and using m+36<=37 max(1,m) yields, on every finite-spin seed,
  ||C_vw psi|| <= K ||psi||_15,
  K = 2*73*37*C^2*37^15/|hbar|,
  ||psi||_15^2=sum_m max(1,m)^30 ||P_m psi||^2.
Here hbar is nonzero. The bound is very conservative and independent of shell dimension. The word operators and their commutators extend as bounded maps from the weighted H_15 to H; this is not a claim of boundedness on H itself.

Consequently the original face residual divided by a has norm bounded by
  48 K a^2 (L_N K_M+L_M K_N) ||psi||_15.
The edge coefficient error is O(a) by Taylor. More explicitly each pair has
  |omega_vw/a-beta dot (b_w-b_v)|
    <= a (4|N0|K_M+4|M0|K_N+8 L_N L_M).
Since there are 80 potentially nonzero pairs, the operator-norm error as a map H_15 -> H is bounded by 80 K times this coefficient bound. This proves
  lim_{a->0} [H[N_a],H[M_a]] psi/(i hbar a)
    = sum_{i=1}^4 beta_i sum_{edges parallel i} J_e psi.
The same pair current coefficients are precisely the antisymmetric mixed-clock derivatives fixed by V21. This is a local tangent-current limit of the original Q4 word algebra, valid on the algebraic domain and its weighted extension. It is NOT a spatial graph refinement into a nondegenerate three-dimensional metric, and it does not prove that the current sum is the physical D with the independent flux Q.

## 3. Why the original vertical history does not yet realize the V18 compensation

In the original V18 fixed-node route model the internal geometric term sum N(y_v)H_v is diagonal in Fourier mode. Any word, sum or convergent vertical clock connection built from such internal operators remains mode diagonal at a fixed material-clock cut. A single cosine route transfers k by +/-e1 or +/-e2. For k=0 and target e1+e2, neither one-route block reaches the target. A product of a mode-diagonal term with a single-route term cannot reach it either. Both vertical-vertical and vertical-route cross terms therefore vanish in this coefficient exactly, regardless of their regulator scaling. The six new Lean declarations include a general matrix selection theorem covering this conclusion.

The required odd-ordering bracket from OrderedHistory has a nonzero transfer at that target (the exact archived mask 73 residual). Hence original V21 vertical histories alone cannot realize the required cancellation on the unchanged fixed-route carrier. V21's separate nonvertical embedding derivative is an external geometric construction; V27's adaptive clock lift adds variables and does not prove its independent identification with V18. This argument does not forbid a genuine graph-moving, mode-changing history coupling from the original binary amplitudes. It isolates the missing identification rather than inserting it as a counterterm.

## 4. Reproducibility and status

Six original file SHA-256 hashes checked against the preserved monolith. Historical V19 and V21 verifiers executed again in disposable directories; the V19 report exactly matches its archive. All 320 original axis-map identities, 5120 new pair-coefficient and 5120 first-order coefficient tests, 3072 cubic remainder and 3072 affine remainder tests passed for 64 integer polynomial lapse pairs. No new full Lorentzian PW amplitude matrix was computed. These finite coefficient checks support the analytic theorem, not substitute for a proof of continuum physical equivalence.

Run:
  OPENBLAS_NUM_THREADS=1 python formal/lean4/verify_original_history_limit.py /path/to/BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py results.json

At commit 0acb55e all 116 prior declarations passed their relevant audited runs (81 historical and 35 extensions, latest extension run 49081632128). Six new Lean scripts in OriginalHistory await CI. The old modules remain unchanged.
