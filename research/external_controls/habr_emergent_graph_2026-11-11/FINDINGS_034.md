# Findings 034 — seeded trajectory tangent audit and finite-difference validation

Date: 2026-11-30  
External source: \`homoastricus/emergent_graph_theory@cef073201bb087d02f292243a9fe8400dc6d6e57\`  
File: \`draft/tsco.py\`

## 1. Why this experiment was added

FINDINGS_033 established that a conservative global comparison matrix has spectral radius slightly above one. That result only says the current uniform bound cannot certify contraction. To determine whether the same issue appears along an actual source-parameter trajectory, this experiment evaluates the analytic \(3N\times3N\) Jacobian on a reproducibly seeded finite simulation.

This is a numerical trajectory audit, not a proof for all initial conditions or graph sizes.

## 2. Reproducibility controls

The experiment uses:
- Watts–Strogatz graph: \(N=120,K=6,p=0.05\), graph seed 42;
- simulation length: 300 time points, \(\Delta t=0.005\);
- NumPy initialization seed 20261130;
- explicit deterministic starting vector for the sparse eigensolver, seed 31415;
- tangent-vector seed 1234;
- directional finite-difference seed 991.

The explicit eigensolver starting vector matters: the external source seeds the graph generator but does not seed NumPy's random initialization or the iterative eigensolver. Therefore the original program, as written, is not fully reproducible from the graph seed alone.

The experiment uses the exact source parameter values and update order. It uses the algebraically exact one-vector memory recurrence in place of recomputing the full history sum.

## 3. Trajectory observations

Across all 299 outer updates:
- the inner iteration used all 15 iterations; the stopping condition was never reached;
- \(\max_t\|\psi_t\|_\infty\) was approximately \(0.1345261\);
- the minimum absolute field coordinate encountered was approximately \(9.7361\times10^{-7}\), above the source's \(10^{-8}\) sign-floor threshold;
- the metric remained in its clipped interval, with observed range approximately \([0.5,1.083266]\).

Thus, on this seeded run, the tangent calculation did not cross the zero-floor discontinuity and the inner stopping-count branch remained fixed at \(m=15\). The metric projection was active on some coordinates.

## 4. Finite-difference validation of the full Jacobian

At outer step \(t=150\), the analytic Jacobian from FINDINGS_032 was compared with a central directional finite difference of the complete source-faithful augmented map:

\[
\frac{\mathcal F(X+\varepsilon v)-\mathcal F(X-\varepsilon v)}
{2\varepsilon}
\quad\text{versus}\quad J(X)v,
\]

using \(\varepsilon=10^{-5}\) and a unit random direction \(v\). The relative discrepancy was

\[
\boxed{9.19\times10^{-11}}.
\]

At the tested point:
- the inner loop used 15 iterations;
- the final inner residual norm was \(8.2680\times10^{-5}\), safely above the \(10^{-6}\) stopping threshold;
- the smallest distance of a raw metric coordinate to the lower clipping threshold was about \(5.96\times10^{-3}\).

This validates the implemented block-Jacobian formula at that smooth-branch point to high numerical precision. It does not validate derivatives at branch boundaries.

## 5. Finite-time tangent growth

Four independently seeded tangent directions were propagated through the sequence of analytic Jacobians, with each vector renormalized after every step. Their average log growth rates over 299 steps were approximately

\[
-0.00254696,\quad
-0.00266542,\quad
-0.00302601,\quad
-0.00280769
\]

per outer step.

All four tested directions contracted along this one trajectory. This is useful evidence that the conservative comparison-matrix value \(\rho(K_3)>1\) is substantially pessimistic for this run: state-dependent \(\tanh\) derivatives and the realized field amplitudes reduce the actual tangent response.

These four directional rates are **not** a certified Lyapunov spectrum, and their negativity does not prove global asymptotic stability. A proof would require controlling all perturbation directions, all admissible initial states, all stopping branches, and the zero-floor discontinuity—or proving that the relevant invariant set excludes those nonsmooth sets.

## 6. Interpretation

The current evidence is consistent with the following narrower statement:

> For one fully specified \(N=120\) seeded Watts–Strogatz realization and the source parameter defaults, the observed trajectory remains bounded and four tested tangent directions contract over the 299-step run; the analytic full Jacobian agrees with a central finite difference at the selected smooth-branch point.

It does **not** establish:
- convergence to a fixed point;
- uniqueness of a fixed point;
- global contraction of the complete map;
- stability for the article's general graph class;
- a continuum or spacetime limit;
- physical validity of the TSCO interpretation.

## 7. Regression script

\`audit_tsco_seeded_trajectory_jacobian.py\` reproduces the graph, initialization, source-order evolution, analytic augmented Jacobian, four tangent-vector growth rates, and the finite-difference check. It depends on NumPy, SciPy, and NetworkX. Its fixed seeds make this audit reproducible independently of the original program's unseeded initialization.
