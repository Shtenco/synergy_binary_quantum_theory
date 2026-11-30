# TSCO theory rebuild — status

Branch: \`theory-rebuild/tsco-contractive-core-v1\`  
Date: 2026-11-30

## Proven finite-graph core

See \`THEORY_TSCO_CONTRACTIVE_CORE_V1.md\`. The replacement finite-dimensional map preserves the declared box and is a contraction with weighted maximum-norm factor \(q<0.893\), uniformly over all finite undirected weighted graph Laplacians and all nonnegative row-stochastic kernels. Existence, uniqueness, global geometric convergence, and forcing sensitivity are proved.

## Proven continuum result for one graph family

See \`CONTINUUM_LIMIT_PERIODIC_LATTICE_V1.md\`. For periodic nearest-neighbour grids on the flat torus, with
- \(L_h\) the \(h^{-2}\)-scaled positive finite-difference Laplacian;
- \(P_h=(I+\sigma L_h)^{-1}\);
- \(R_h=[I+\eta(\alpha L_h+mI)]^{-1}\);

the continuum system on \(\mathbb T^d\) is well posed and contractive with the same \(q<0.893\). For \(C^4\) forcing and the stated regularity assumptions, the discrete stationary states converge to the continuum stationary state with \(O(h^2)\) error in the weighted supremum norm.

## Numerical verification

- \`test_continuum_convergence.py\` checks a manufactured smooth 1-D periodic solution at \(n=16,32,64,128\). The expected second-order error ratios are near 4.
- The numerical test is a consistency/regression check, not the proof; the proof is in the continuum theorem document.
- The continuum limit is for a flat torus specified in advance. It is not an emergent geometry theorem.

## Not claimed

No Lorentzian signature, Einstein equation, quantum field theory, particle spectrum, or cosmological prediction has been derived. The current \(g\) is a positive scalar response field.

## Next proof gates

1. Extend from regular periodic lattices to irregular graph sequences using explicit convergence of Dirichlet forms/resolvents and compatible sampling/identification maps.
2. Define an independent Lorentzian tensor or causal-cone variable; a positive scalar field alone cannot provide Lorentzian signature.
3. Derive coordinate covariance and a continuum action/principle before claiming relativistic field equations.
4. Define observables and blind comparisons with external data.


## Irregular reversible weighted graphs — new result

See \`IRREGULAR_GRAPHS_AND_FIXED_POINT_TRANSFER_V1.md\`.

- The contraction theorem now covers every finite connected undirected weighted graph with positive vertex masses and symmetric conductances, using the reversible weighted graph Laplacian \(L=\mu^{-1}D_c\).
- The proof uses the \(L^2(\mu)\) operator norms of Markov resolvents, not a regular-grid embedding. The same comparison matrix gives \(q<0.893\).
- A fixed-point transfer theorem is proved: if graph update maps have one-step consistency defect \(\varepsilon_n\) against a limiting map, then their fixed points differ from the identified limit fixed point by at most \(\varepsilon_n/(1-q)\).
- Mosco convergence can supply the linear resolvent convergence under a valid varying-Hilbert-space identification, but it does not by itself establish nonlinear map consistency. Compatibility of pointwise nonlinearities and forcing must still be checked.

Numerical regression: \`test_irregular_weighted_graphs.py\` tests irregular reversible graphs of 12, 25, 50, and 100 vertices. Independent local execution produced one-step contraction ratios approximately 0.3245, 0.4164, 0.3378, and 0.3135; two independent starts agreed to displayed floating-point precision after 700 iterations. These are checks, not the proof.


## Smoothly graded irregular cycle — concrete continuum theorem

See \`SMOOTHLY_GRADED_IRREGULAR_CYCLE_LIMIT_V1.md\`.

- Constructed a genuinely nonuniform periodic mesh using \(F(s)=s+0.35\sin(2\pi s)/(2\pi)\).
- Edge conductances \(c_i=1/\ell_i\) and dual vertex masses \(\nu_i=(\ell_{i-1}+\ell_i)/2\) define a reversible weighted graph Laplacian.
- Proved \(O(h^2)\) maximum-norm consistency with the circle Laplacian for \(C^4\) functions; smooth grading is essential to the second-order cancellation.
- Proved \(O(h^2)\) resolvent consistency and, under explicit smoothness of the continuum fixed-point profiles, \(O(h^2)\) convergence of TSCO stationary states using the uniform contraction.
- Manufactured-solution numerical regression at 16, 32, 64, 128, 256 vertices gave errors \(3.2374e-4, 8.1383e-5, 2.0374e-5, 5.0952e-6, 1.2739e-6\), with ratios approaching 4.
- The limit circle and its smooth grading map are still prescribed. No emergent-geometry claim is made.


## Internal metric selection — variational closure v1

See `VARIATIONAL_METRIC_SELECTION_V1.md`.

- Added a candidate strictly convex functional for positive normalized edge lengths on a fixed cycle, coupled to the squared field differences.
- Proved existence, strict positivity, uniqueness, and the KKT equations for every finite cycle and every bounded field.
- Proved `theta`-strong convexity and a conditional Lipschitz estimate for the selected metric when both minimizers stay above a common positive edge-length floor.
- Proved uniform field selects the uniform cycle metric; uniqueness gives equivariance under cyclic shifts and reflections.
- Added a SciPy implementation with tunable field-coupling parameter `chi` and regression tests. Local execution of the six checks passed: positivity/normalization/KKT, constant-field uniformity, zero-coupling uniformity, rotation equivariance, correctly indexed reflection equivariance, and KKT stationarity.
- This is a proposed variational ansatz, not derived from the original TSCO equations. It does not yet prove coupled field–geometry contraction, an n-uniform lower edge bound, or a continuum limit with internally selected geometry.


## Coupled field–geometry small-gain theorem

See `COUPLED_FIELD_GEOMETRY_SMALL_GAIN_V1.md`.

- Defined the coupled map `(X,ell) -> (T_ell(X), M_delta(psi))` on a fixed cycle with a positive edge-length floor.
- Proved a finite-dimensional sufficient condition `C_T C_M < 1-q` for joint contraction, uniqueness of the coupled fixed point, and global geometric convergence.
- Derived explicit resolvent perturbation bounds using the unweighted infinity norm. These yield a conservative `C_T=4.80e5` at n=16, delta=.01 with current parameters.
- At theta=.05 and chi=1, the resulting small-gain product is about `1.536e12`; the criterion is not met. The implied sufficient chi threshold is approximately `6.97e-14`.
- This failure is only failure of a crude sufficient estimate, not evidence of instability. A sharper relative Dirichlet-form/resolvent estimate is now the next proof gate.


## Relative-form resolvent stability and coupled contraction — stronger result

See `RELATIVE_FORM_RESOLVENT_AND_COUPLED_CONTRACTION_V1.md`.

- Replaced the earlier `delta^-3` matrix perturbation estimate with a relative Dirichlet-form comparison on the unit metric cycle.
- Proved resolvent perturbation bounds independent of vertex count and minimum edge length.
- Used piecewise-linear interpolation and the one-dimensional Sobolev estimate to obtain supremum-norm resolvent control.
- For the separable variational optimizer (`tau=0)), proved
  `||log M(psi)-log M(phi)||_infinity <= 12 chi/q0 ||psi-phi||_infinity`,
  uniformly in n and without a minimum-edge floor.
- Proved a joint Banach contraction when `60 chi/q0 < 1-q`.
- Explicit nonzero-coupling example: `q0=1000, chi=1, theta=.05, tau=0`; the small-gain product is `0.06 < 0.107 < 1-q`. A conservative balancing choice gives joint contraction factor below `0.956`.
- The example has a deliberately weak geometric response: for bounded fields, the edge-load modulation is at most 0.4% relative to q0. It does not establish strong metric emergence.
- Added an analytic scalar-multiplier solver for the `tau=0` metric minimizer and numerical coupled-map regression tests. Six checks are included; equivalent local executions verified KKT residual, normalization, weak nonuniformity, logarithmic sensitivity, the relative-form resolvent/supremum bounds for n=12,24,48, and convergence of two starts.
- The previous `COUPLED_FIELD_GEOMETRY_SMALL_GAIN_V1.md` estimate remains a valid but much coarser sufficient bound. The new relative-form theorem supersedes it for the metric-cycle setting.


## Stability–heterogeneity trade-off — exact contrast theorem

See `STABILITY_HETEROGENEITY_TRADEOFF_V1.md`.

- Proved the exact optimizer contrast estimate `ell_max/ell_min <= sqrt(1+4 chi/q0)` for the separable `tau=0` metric functional.
- Combined it with the certified field factor `q*=0.892983) and the global small-gain condition to show that this proof regime implies `ell_max/ell_min < 1.0035609`, i.e. less than approximately 0.3561% max-to-min edge-length contrast.
- This is a limitation of the current sufficient contraction certificate and optimizer, not a proof that stronger coupling is unstable or has no stable fixed point.
- The next proof target is a state-dependent/block Lyapunov estimate or a mesh-uniform sensitivity theorem for a smoothed (`tau>0`) optimizer.


## Strongly nonuniform coupled fixed point — local numerical study

See `STRONG_NONUNIFORM_LOCAL_STABILITY_STUDY_V1.md`.

- Tested the unchanged coupled finite-cycle equations at `n=16, q0=0.01, chi=10, theta=0.05`, with fixed forcing `u_i=4 sin(2 pi i/16)`.
- The iteration reaches a stationary state with edge-length contrast `ell_max/ell_min ≈ 27.92897`.
- The global small-gain theorem does not apply: `60 chi/q0 = 60000), far above the certified margin.
- In simplex log-ratio coordinates, a centered finite-difference Jacobian gives numerical spectral radius `≈0.8928571457`; values are stable across finite-difference steps from `2e-5` to `1e-6`.
- Three independent random initial states numerically reach the same state to approximately `1e-14` in the local exploratory run.
- Added `strong_coupling_local_jacobian.py` and `test_strong_coupling_regime.py`.
- This is numerical evidence only. No global uniqueness or rigorous local stability theorem is claimed. The next proof gate is an analytic derivative plus a certified Lyapunov/spectral bound.


## Strong-coupling analytic Jacobian and Lyapunov diagnostic

See `ANALYTIC_JACOBIAN_AND_LYAPUNOV_V1.md`.

- Derived the exact Fréchet derivative of the separable metric optimizer, including the common KKT multiplier required by the fixed-length constraint.
- Derived the metric-dependent cycle Laplacian derivative and exact resolvent identities for both field kernels.
- Combined these expressions into the full analytic Jacobian in simplex log-ratio coordinates.
- For the previously studied strong-coupling point, the analytic Jacobian has numerical spectral radius approximately 0.89285714567669.
- Analytic and centered finite-difference Jacobians agree to relative Frobenius discrepancy approximately 1.67e-9.
- A floating-point discrete Lyapunov solve gives positive-definite H with eigenvalue range approximately [1, 285.587] and residual norm approximately 1.71e-12.
- Added `analytic_coupled_jacobian.py` and `test_analytic_coupled_jacobian.py`.
- Explicit limitation: this is not yet a rigorous local-stability proof; interval fixed-point/Jacobian/Lyapunov enclosures are still required.


## Structural Jacobian and dominant relaxation mode

See `STRUCTURAL_JACOBIAN_MODE_ANALYSIS_V1.md`.

- Recorded the exact four-block sparsity pattern of the full Jacobian in (psi, memory, metric response, log-length) coordinates.
- Identified the exact frozen-resolvent uniform metric mode: 1/(1+eta*m)=25/28.
- Numerically decomposed the dominant eigenvector of the complete Jacobian: its metric-response component carries about 99.94% of its norm, and that component aligns with the constant spatial mode to about 0.99999999935.
- The complete dominant eigenvalue is approximately 0.89285714567669, shifted from 25/28 by about 2.82e-9 in this instance.
- Added `jacobian_mode_decomposition.py` and `test_jacobian_mode_decomposition.py`.
- This is a local numerical modal interpretation, not a parameter-uniform stability theorem.


## Strong-coupling continuation and positive Jacobian majorant

See `STRONG_COUPLING_CONTINUATION_AND_POSITIVE_MAJORANT_V1.md`.

- Continued the stationary branch at n=16, q0=0.01, theta=0.05, forcing u_i=4 sin(2 pi i/16), over chi=0 through 1000, seeding each solve from the preceding state.
- Across the sampled branch, the metric contrast grows from 1 to approximately 284.17 while the analytic-Jacobian spectral radius remains approximately 0.892857145.
- At chi=10, the entrywise absolute Jacobian has numerical Perron radius approximately 0.8929640361, below one. Its positive Perron vector gives a weighted infinity-norm bound with the same value.
- The dominant eigenvector remains almost entirely in the metric-response block and aligned with its constant spatial mode.
- Added strong_coupling_continuation.py and test_strong_coupling_continuation.py.
- This is still floating-point evidence. The next rigorous step is an interval enclosure of a neighborhood Jacobian using a rational positive weight vector, together with interval Newton/Krawczyk validation of the fixed point.


## Rational center majorant and explicit neighborhood budgets

See `RATIONAL_CENTER_MAJORANT_AND_NEIGHBORHOOD_BUDGET_V1.md`.

- Added `rational_majorant_certificate.py`: rationalizes a Perron weight vector and verifies all 63 weighted row inequalities using exact Fraction arithmetic on the exact rational representations of the binary64 center Jacobian entries.
- Added per-row uncertainty budgets for a target contraction factor 0.95. An interval enclosure E for the Jacobian variation will be sufficient if E w is bounded by these row budgets times w.
- Added regression tests for exact rational row arithmetic and the strong-coupling center margin.
- Crucial limitation: this checks the represented binary64 center matrix, not the exact real Jacobian. The fixed point and Jacobian center remain float64. No interval Jacobian enclosure, Krawczyk inclusion, or nonlinear neighborhood proof has yet been obtained.


## Rational interval arithmetic foundation — verified inverse lemma

See `RATIONAL_INTERVAL_FOUNDATION_V1.md`, `rational_interval_arithmetic.py`,
and `test_rational_interval_arithmetic.py`.

- Added exact `Fraction` interval arithmetic for scalar and matrix operations.
- Added a preconditioned Neumann-series test: if exact interval arithmetic
  proves `||I-R A||_infinity < 1`, every matrix in the interval family is
  nonsingular, with an explicit inverse norm factor.
- This supplies a rigorous primitive for future enclosures of the field and
  metric resolvents.
- The tests are synthetic regression cases; they have not been reported as
  executed in this update.
- Explicit limitation: no TSCO state box, resolvent enclosure, interval
  Jacobian, or local contraction certificate has yet been produced.


- Extended the interval foundation with exact dyadic square-root enclosures and
  algebraic interval values for the full forcing vector
  `4 sin(2 pi i/16)`. The forcing enclosure uses nested radicals and symmetry,
  not rounded floating-point sine samples.
- The exact forcing-data gate is now covered in code. The state enclosure,
  resolvent enclosures, full interval Jacobian, and contraction-ball inclusion
  remain open.


## Exact interval inverse and cycle resolvent machinery

See `RATIONAL_INTERVAL_FOUNDATION_V1.md`.

- Added exact rational Gauss-Jordan inversion.
- Added an entrywise inverse enclosure for interval matrix families. The
  certificate uses the nonnegative inverse of `I-|I-RA|`, an exact
  nonsingular M-matrix witness, and returns explicit rational bounds on
  every inverse entry.
- Added interval assembly of the reversible cycle Laplacian from positive
  edge-length intervals, followed by separate enclosures for the field and
  metric resolvents.
- Added an exact uniform four-cycle regression case with rational
  preconditioners.
- Important boundary: these are validated generic routines. They have not
  yet been applied to the strongly coupled 16-cycle's unknown length box;
  therefore its actual resolvents remain uncertified. No 63-by-63 interval
  Jacobian or invariant contraction ball is claimed.


## Logit-coordinate interval enclosure

- Added exact rational Taylor/range-reduction enclosures for `exp` and
  monotone enclosures for `tanh`.
- Added interval softmax from the 15 independent log-ratio coordinates to
  16 strictly positive edge-length intervals.
- Added a direct bridge from logit boxes to interval cycle masses,
  stiffness, and Laplacian.
- Synthetic tests cover these transformations. Their execution is not
  confirmed by CI in this update.
- The actual n=16 fixed-point logit box is still not validated; hence its
  two resolvents, 63-by-63 Jacobian, weighted contraction inequality, and
  invariant-ball certificate remain open.


## Strong n=16 candidate interval resolvents

- Added outward-dyadic interval construction from a rational 15-logit box
  centered on the rounded strong-coupling candidate.
- Added exact-rational midpoint preconditioners and an induced-infinity
  Neumann inverse enclosure for both (P=(I+0.3L)^{-1}) and
  (R=(I+0.1(0.2L+1.2I))^{-1}).
- Added a regression test requiring (\beta_P<10^{-7}) and
  (\beta_R<10^{-8}).
- An independent local prototype gives defects about (5.59e-9) and
  (5.02e-10), respectively. These are preliminary values, not a claim
  that the committed test has executed.
- Scope is only the candidate geometry box. Exact fixed-point inclusion,
  interval 63x63 Jacobian, weighted neighborhood contraction, and
  invariant-ball proof remain open.


## Interval derivatives of the n=16 resolvents

- Added interval formulas for all 15 derivatives of the edge lengths,
  dual masses, stiffness, and Laplacian with respect to log-length ratios.
- Added interval enclosures for (\partial P/\partial z_k) and
  (\partial R/\partial z_k) using the certified resolvent boxes.
- Added shape/regression tests; execution remains unconfirmed because no
  CI run/status is available for the latest commits.
- This closes only the geometry-to-resolvent derivative sub-block, not the
  full 63-by-63 Jacobian.


## Interval derivative of the variational metric optimizer

- Added a rational/outward-dyadic enclosure of the (15\times16) derivative
  of the separable metric optimizer's log-ratio output with respect to the
  16 field coordinates.
- The differentiated KKT multiplier is included explicitly; the derivative
  is tangent to the unit-length simplex, with an interval check that its
  component sum contains zero.
- Added exact-zero regression for constant fields and a nontrivial
  nonconstant-field shape/positivity regression.
- This closes only the (z^+\leftarrow\psi) Jacobian block. The full
  63-by-63 interval Jacobian, validated state residual, Krawczyk inclusion,
  and nonlinear invariant ball remain unproved. CI execution is unconfirmed.


## Full n=16 interval Jacobian assembler

- Added a reusable (63\times63) interval Jacobian assembler for coordinates
  ((\psi,I,g,z)), combining the field, memory, metric-response,
  geometry-to-resolvent, and variational-optimizer derivative blocks.
- Included interval tanh slopes, resolvent geometry derivatives, and exact
  structural zero blocks. Added a regression for dimensions and sparsity.
- The assembler encloses derivatives over supplied input boxes. It does not
  validate that a box contains the nonlinear fixed point; no residual,
  Krawczyk inclusion, or invariant-ball proof has been completed.
- CI execution remains unconfirmed; the latest commit has no reported
  status checks or associated workflow runs.



## Exact-rational Krawczyk verifier

- Added a generic Krawczyk operator for rational centers/box radii,
  interval residuals, interval Jacobians, and rational preconditioners.
- Computes the symmetric-domain image (x_0-CF(x_0)+(I-CJ(B))[-r,r])
  with outward interval arithmetic, verifies strict componentwise inclusion,
  and checks a weighted infinity-norm contraction bound.
- Rejects singular preconditioners by exact rational inversion.
- Added synthetic tests for a successful scalar inclusion, a one-sided
  defect interval, and a failed inclusion.
- This is a proof primitive, not yet a certificate for the strong n=16
  nonlinear map. Its 63-dimensional residual and validated state box remain
  open. CI execution remains unconfirmed.


- Follow-up test added for the optional weighted infinity norm in the
  Krawczyk verifier, using an asymmetric positive rational weight vector.


- Added rational_krawczyk_preconditioner() to construct a rational candidate
  inverse of the midpoint of J(B), plus a regression for exact
  midpoint inversion. The candidate is accepted only after the Krawczyk
  verifier checks it against the full interval Jacobian.


## Strong n=16 interval map residual — new primitive

- Added rational-log enclosures using power-of-two range reduction and a rigorously bounded atanh series.
- Added an interval enclosure for the separable `tau=0` metric optimizer. The common KKT multiplier is bracketed by monotonicity between the all-lower-load and all-upper-load scalar problems; edge lengths and log-ratios are then enclosed with rational square-root and logarithm bounds.
- Added `strong_n16_interval_map_residual`, which assembles all 63 components of `F(y)-y` from interval field, memory, metric, forcing, and supplied P/R inverse enclosures.
- Added regression cases for the uniform optimizer and residual-vector structure.
- Boundary: this primitive has not yet been applied to the strong-coupling candidate's complete 63-coordinate center and radii. No Krawczyk inclusion or fixed-point proof is claimed. Its caller must ensure that the supplied P/R inverse enclosures cover the logit box.


- Added `strong_n16_krawczyk_candidate.py` to connect the candidate state, interval residual, interval Jacobian, and Krawczyk verifier. The driver now consistently treats the fixed-point equation as G(x)=T(x)-x: it passes the interval enclosure of T(x0)-x0 and transforms the map Jacobian enclosure to DT(B)-I before constructing the preconditioner.
- A previous draft incorrectly paired T(x0) with DT(B), which would have certified the wrong zero equation. That draft is superseded. The corrected driver has not yet been executed; no strong-coupling fixed-point proof is claimed.


## 2026-12-01 — fixed-point Krawczyk assembly hardening

- The strong n=16 driver now certifies the correct zero equation G(x)=T(x)-x:
  it uses G(x0)=T(x0)-x0 and DG(B)=DT(B)-I.
- It builds separate resolvent enclosures: a point-center enclosure for
  G(x0), avoiding unnecessary residual widening, and a full logit-box
  enclosure for the interval Jacobian.
- The 63x63 rational preconditioner is proposed by a floating-point inverse
  of the interval-Jacobian midpoint and rationalized. It is only a proposal:
  the exact Fraction interval defect test I-C DG(B) is the acceptance gate.
- The strict weighted defect bound below one itself proves C nonsingular:
  if C were singular, I-CJ would have eigenvalue one. The verifier now
  records this implication rather than performing a costly exact 63x63
  Gauss-Jordan inverse.
- Added a singular-preconditioner regression. The latest complete test pass
  before the performance hardening succeeded; the 63D candidate stage then
  ran substantially longer than the unit tests, motivating the latest exact
  interval fast paths and derivative-product reuse.
- The current workflow is fail-closed: it exits nonzero unless strict box
  inclusion and the exact weighted defect bound beta<1 both pass, and it
  uploads the numerical report even on failure. No strong-coupling
  certificate is claimed until that report is inspected.


## 2026-12-01 — exact interval performance and CI fail-closed gate

- Added exact fast paths for multiplication of a point interval by a general
  interval. These are algebraically identical to four-corner interval
  multiplication and preserve outward exactness; the Krawczyk 63x63 product
  uses this case extensively.
- Cached the 15 geometry-resolvent Jacobian-vector products and reused them
  across field, memory, and metric output rows instead of recomputing the same
  interval matvecs hundreds of times.
- Replaced midpoint-only numerical weight proposals with an interval-aware
  floating majorant including both midpoint defect and interval Jacobian
  radius. The exact rational verifier still makes the final decision.
- Added direct regression tests for positive, negative, and zero point
  interval multipliers.
- The workflow now requires a true Krawczyk uniqueness flag to exit
  successfully and uploads the detailed report even when the certificate
  gate fails. A green workflow will therefore mean the strict inclusion and
  beta<1 gates both passed, not merely that the script ran.


## 2026-12-01 — dyadic Krawczyk matrix products

- The final 63x63 products C*DG(B) and C*G(x0) now support outward
  rounding after every scalar product and accumulation to a 128-bit dyadic
  grid. This caps rational denominator growth while preserving inclusion.
- The symmetric-box term is evaluated by its exact radius
  sum_i sup|D_ij| r_j, which is algebraically identical to multiplying
  each interval defect by [-r_j,r_j] and summing.
- Added a regression proving the dyadic path encloses the exact-rational
  Krawczyk image and does not weaken the certificate conditions.
- The candidate reports the exact weighted row bounds and the worst row
  index, so any failed beta gate is directly diagnosable.


## 2026-12-01 — integer-accumulated dyadic interval products

- Replaced per-term Fraction dyadic matrix/vector accumulation with an
  integer endpoint representation at scale 2^bits.
- Every input endpoint is converted by exact integer floor/ceil. All four
  corner products and dot-product sums are accumulated as integers at the
  squared scale, then each output interval is rounded outward once.
- Added 2x2 matrix and matrix-vector regressions with mixed-sign rational
  intervals, checking containment of the exact Fraction products.
- This affects only the arithmetic implementation of the outward-dyadic
  enclosure; no floating-point arithmetic or weakened comparisons were
  introduced.
