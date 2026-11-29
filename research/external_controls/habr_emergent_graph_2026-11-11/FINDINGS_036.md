# Findings 036 — long-horizon TSCO fixed-point evidence and local stability

Date: 2026-11-30  
External source: \`homoastricus/emergent_graph_theory@cef073201bb087d02f292243a9fe8400dc6d6e57\`  
File: \`draft/tsco.py\`

## 1. Why a longer run was required

The 300-step source horizon is shorter than the relaxation time suggested by the memory-field feedback. A negative finite-time tangent rate over 299 steps is therefore not enough to establish that the trajectory has reached its asymptotic regime.

The exact memory recurrence permits long-horizon continuation without storing or recomputing the complete history. The experiment below uses the same source update rules and a 30,000-point time grid.

## 2. Reproducible case

- Graph: Watts–Strogatz, \(N=120,K=6,p=0.05\), graph seed 42.
- Initial field/metric RNG seed: 20261130.
- Sparse eigensolver start-vector seed: 31415.
- Declared \(\Delta t=0.005\), \(T=30000\), source time-grid convention \(h=T\Delta t/(T-1)\).
- Original TSCO parameters and the original 15-step cap.
- The exact compressed memory recurrence is used.

The metric is set to its proven absorbing value after the finite-time bound has elapsed; this is algebraically identical to continuing the source metric update.

## 3. A numerical fixed point

After 29,999 updates, the baseline state satisfies

\[
\|\psi^+-\psi\|_2=6.14\times10^{-12},
\]
\[
\|I^+-I\|_2=3.17\times10^{-11},
\qquad
\|g^+-g\|_2=0.
\]

The field range is approximately

\[
-0.6310353\le\psi_i\le-0.4702045,
\]

the compressed memory range is approximately

\[
-2.3018019\le I_i\le-1.8998659,
\]

and the metric is exactly \(g=0.5\mathbf1\).

The fixed point lies on a smooth branch:
- \(\min_i|\psi_i|\approx0.4702\), far from the \(10^{-8}\) nonlinearity discontinuity;
- the inner loop uses all 15 iterations;
- the inner stopping residual is about \(2.61\times10^{-2}\), well above \(10^{-6}\);
- every raw metric coordinate is below \(0.5\) by more than \(2.1\times10^{-3}\), so the metric projection is locally constant.

This is a numerical fixed point of the finite-dimensional simulator for this graph and this fixed forcing vector \(\psi_0\). It is not a fixed point theorem for arbitrary graphs or forcing vectors.

## 4. Local Jacobian spectrum

At this state, the metric projection derivative is zero in every coordinate. Metric perturbations are therefore erased in one step; the nonzero eigenvalues of the full \(3N\)-dimensional Jacobian equal those of the \((\psi,I)\) block.

The computed local spectral radius is

\[
\boxed{\rho(J_*)\approx0.9992559708<1.}
\]

The corresponding linear e-folding scale is

\[
-\frac{1}{\ln\rho(J_*)}\approx1.344\times10^3
\]

outer updates. This is local attraction, but it is weak: the slowest mode is close to neutral. It explains why the 300-step horizon can substantially underestimate the time needed to approach the fixed point.

The result is numerical, based on a floating-point eigensolve. A formal stability theorem would require a certified eigenvalue enclosure and a neighborhood on which the same smooth branch remains active.

## 5. Same-forcing initial-condition tests

To separate initial-condition dependence from forcing dependence, all runs below use the **same** graph, kernel, \(\psi_0\), and model parameters. Only the initial dynamical state \((\psi_{\rm init},I_{\rm init},g_{\rm init})\) is changed.

Three independent starts were drawn with

\[
\psi_{\rm init}\sim U[-1,1]^N,\quad
I_{\rm init}\sim U[-3,3]^N,\quad
g_{\rm init}\sim U[0.5,2]^N.
\]

After 29,999 updates, their distances from the baseline fixed point were:

| Run | \(\|\Delta\psi\|_2\) | \(\|\Delta I\|_2\) |
|---|---:|---:|
| 1 | \(2.20\times10^{-11}\) | \(1.13\times10^{-10}\) |
| 2 | \(2.13\times10^{-9}\) | \(1.10\times10^{-8}\) |
| 3 | \(1.20\times10^{-8}\) | \(6.19\times10^{-8}\) |

All three metric fields reached \(0.5\mathbf1\). This is strong basin evidence for the tested forcing and graph, not a proof of global uniqueness.

Changing the random seed used to generate \(\psi_0\) changes the fixed forcing vector and therefore defines a different dynamical system. Different fixed points across those seeds do not contradict same-system attraction.

## 6. QR tangent-growth cross-check

A separate QR propagation was performed using the analytic Jacobian along source-parameter trajectories.

For three initial-field seeds, the one-vector finite-time QR rates over 299 updates were approximately

\[
-0.0025642,\quad-0.0026301,\quad-0.0029109.
\]

For 9,999 updates, the corresponding rates were

\[
-0.0012687,\quad-0.0010002,\quad-0.0006179.
\]

For these three 10,000-point runs, the minimum absolute field coordinates remained respectively about (1.22\times10^{-6}), (1.69\times10^{-7}), and (5.76\times10^{-7}), above the (10^{-8}) discontinuity threshold. The minimum inner-loop residuals were about (3.00\times10^{-6}), (3.05\times10^{-6}), and (3.04\times10^{-6}), so the 15-step branch remained active throughout.

For one seed, a 256-column QR run over the 299-step horizon produced no positive finite-time rate among the 256 computed directions. The full state dimension is 360, so this is not the complete spectrum.

The rates become less negative over longer horizons, consistent with the very slow local mode near the fixed point. These finite-time estimates are diagnostics, not certified Lyapunov exponents.

## 7. Conclusions and open proof obligations

The current evidence supports the following restricted statement:

> For one fixed \(N=120\) graph, one fixed source forcing vector, and the default parameters, the source-faithful finite-dimensional recurrence approaches a numerically resolved fixed point from several tested initial states. The metric component is absorbed at its imposed lower clip, and the local Jacobian at the resulting fixed point has spectral radius below one.

Still unproved:
1. uniqueness for every admissible fixed forcing vector and graph;
2. global attraction from every admissible initial state;
3. uniform stability over the article's graph family;
4. any continuum, Lorentzian, or physical-spacetime interpretation.

The metric-collapse theorem in FINDINGS_035 is exact under its stated assumptions. The fixed-point and local-spectrum results here are numerical evidence for one concrete instance.

## 8. Reproduction

\`audit_tsco_long_horizon_fixed_point.py\` reproduces the 30,000-point source-faithful runs, the same-forcing initial-state tests, the fixed-point residual, and the local \((\psi,I)\) Jacobian spectrum.
