# Audit status — 2026-11-30

## Branch isolation

- Repository: Shtenco/synergy_binary_quantum_theory
- Branch: audit/habr-emergent-graph-independent-control-20261111
- Base: main
- No audit artifacts remain on canonical main. A transient FINDINGS_013.md add/delete pair was accidentally committed to main and then reverted. During this update, two TSCO source-audit files were also briefly created on main, then deleted and recreated on this audit branch. The current main tree has none of these audit artifacts; its history records the add/delete commits.

## Artifacts committed

- README.md — independence contract and audit sequence.
- FORMULA_LEDGER.md — claim/formula checklist.
- CONSTANT_FORMULA_REGISTER.md — 77 individually numbered displayed constant/mass/lifetime/ratio formulas transcribed from the article.
- independent_recompute.py and first_pass_audit.py — dependency-free numerical checks.
- audit_mass_relations.py — safe AST evaluator and consistency checker for the mass-ratio JSON.
- FINDINGS_001.md — geometric resonance, divergent 3D sum, zeta(4)/zeta(2), variation scaling, units.
- FINDINGS_002.md — N provenance conflicts, constants/code mismatch, strange-quark mismatch, fitting protocol.
- FINDINGS_003.md — all 380 JSON mass-ratio rows, teta inversion, formula-string parser audit, dependence structure.
- FINDINGS_004.md — neutron lifetime comparison against PDG 2026.
- FINDINGS_005.md — finite graph zeta identities, TSCO, current, unitarity, metric, mass scaling.
- FINDINGS_006.md — independent recalculation of all 82 code targets at four N conventions and LOO.
- FINDINGS_007.md — matrix-version drift, 70×6 vs 55×6 vs 30×6, duplicate rows, and LLL implementation status.
- FINDINGS_008.md — full algebraic audit of the spectral-zeta derivation, including zero-mode subtraction and the dropped p factor.
- FINDINGS_009.md and simulate_smallworld_scaling.py — initial small-size simulation; its ln^(-2) spectral-gap interpretation is explicitly withdrawn by the larger control.
- FINDINGS_010.md and audit_variational_functional.py — analytic strict-convexity proof and continuous minimum; exponent 2/3 is input, not output.
- FINDINGS_011.md and sparse_scaling_control.py — larger sparse random-graph experiment (L=16…48, three seeds) plus exact expected-Laplacian FFT through L=512; logarithmic spectral-gap claim withdrawn.
- FINDINGS_012.md and audit_integer_kernel.py — exact Smith-normal-form audit: the old 30×6 draft LLL basis spans a sublattice of index ≈6.356×10²⁶; saturated kernel LLL yields 24 short basis vectors (max coefficient 2).
- FINDINGS_013.md and audit_integer_kernel_corrected_matrix.py — second 30×6 matrix audit: 24/30 rows differ from the old draft; the newer matrix's row-wise integer kernel is also non-saturated, index 2⁵⁴.
- FINDINGS_014.md — NLO R²/AIC square SSE twice, calibration and NLO are in-sample, raw dimensionful SI values are regressed against dimensionless basis, covariance is ignored in chi-square.
- FINDINGS_015.md — selective minor-gcd routine is not SNF, torsion is assigned to the wrong group, and Gram/angle clustering is basis-dependent.
- FINDINGS_016.md and audit_mass_dependency.py — the 380 pairwise mass-ratio rows have incidence rank 19, not 380 independent tests; uncertainty/covariance provenance is absent, and duplicated experimental entries are flagged in mass_analyzis.py.
- FINDINGS_017.md and exact_bernoulli_gap.py — exact independent Bernoulli shortcut sampling, 190 graph realizations for L=8…40, decreasing finite-sample CV of the spectral gap; positive limiting gap remains unproved.
- FINDINGS_018.md — positive Gram tensors cannot yield Lorentzian signature; generic SL(2,C) links do not preserve the displayed Hermitian current; macroscopic shortcuts obstruct an automatic local continuum limit.
- FINDINGS_019.md and audit_integer_kernel_full_matrices.py — exact SNF/saturated kernels for complete 69×6 and 70×6 matrices, 127 LLL vectors directly verified; source-style primitive kernels have indices 2^179 and 2^180.
- TSCO_REPAIRED_EXISTENCE_UNIQUENESS_THEOREM.md — rigorous finite-dimensional proximal TSCO existence/uniqueness theorem under explicit hypotheses.
- FINDINGS_020.md — scope and theorem audit; explicitly does not promote the raw article operator to proved.
- FINDINGS_021.md and audit_public_tsco_iteration.py — source-level audit of public tsco.py / tsco_6.py and fixed-point search scripts; 15-step residual, post-tanh mismatch, time-grid quadrature error, graph-ensemble mismatch, and zero-objective fallback are documented.
- FINDINGS_022.md — historical BQG uniqueness-claim crosswalk: scalar variational minimum, conditional binary/HDA chain, S4 multiplicity/no-go, Hermitian projection, q=2 causal-volume fixed point, and BQG refinement-projector limit are distinguished from raw TSCO fixed-point uniqueness.
- FINDINGS_023.md and audit_tsco_unitary_nonuniqueness.py — exact unitary fixed-space obstruction, nonlinear U(1)-equivariance phase-orbit obstruction, K=6 cyclic-shift counterexample, and norm-preservation regression; local execution PASS.
- test_tsco_repaired_graph_operator.py — finite 10-node K=6 spinor graph with antipodal shortcut and one-step augmented memory; Frobenius certificate q=0.659300689939, 19 Picard steps, residual 6.804e-15; local execution PASS.
- FINDINGS_024.md — projective spectral theorem: every unitary eigenvector induces a fixed ray; finite-dimensional projective unitary dynamics has at least n fixed rays and preserves Fubini–Study distance.
- FINDINGS_025.md — invariant constraint-sector theorem and residual degeneracy: graph-harmonic K=6 constraint leaves a two-dimensional spinor sector (CP¹ of stationary rays); arbitrary spin selection is not derived from the graph.
- audit_tsco_constraint_sector.py — exact Fraction-based rank regression: rank(L)=9, rank(L⊗I₂)=18, nullity=2; local execution PASS.
- FINDINGS_026.md — exact commutant analysis for K=6 circulant graph: dim comm(A₆)=18, dim comm(S)=10, spinor lifts 72 and 40; explains scalar-vs-spinor and nonlocal/memory symmetry conditions.
- test_tsco_commutant_exact.py — exact rational commutator-map rank regression: rank 82/90, commutant dimensions 18/10; graph Laplacian rank 9; PASS.
- FINDINGS_027.md — source-backed confirmation of spinor state space C^(2N); SL(2,C) does not ensure Hermitian H; exact U=exp(−iL⊗I₂) counterexample has a C² fixed subspace and CP¹ fixed-ray family.
- test_tsco_unitary_hamiltonian_obstruction.py — exact finite-graph regression for H=L⊗I₂: rank(L)=9, two independent zero-energy spinors and two-dimensional fixed subspace; PASS.
- FINDINGS_028.md — source-level mismatch across public code: TSCO drafts are real scalar, history-dependent, damped and tanh-limited; separate unitary demo is complex scalar C^N and omits TSCO terms. Inner iteration multiplier derived exactly as q_v=0.9+0.000025g.
- FINDINGS_029.md — positive Markov kernel proof (P=D_r⁻¹W, Perron–Frobenius mixing, non-unitary); exact affine diagonal inner iteration, q_max^15≈0.206, 132 steps for 10⁻⁶ relative error; time-grid mismatch 0.3344%.
- test_tsco_markov_kernel_and_iteration.py — checks positivity, stochasticity, reversibility, non-unitarity, q bounds, 132-step estimate, and time-grid mismatch; local Python execution PASS.
- FINDINGS_030.md — proves exact exponential and normalized Euler updates are different; Euler normalization preserves one-step norm but not linear unitarity, with a quantified relative-phase error; bounds repository indexed-search coverage.
- test_normalized_euler_vs_unitary.py — two-energy phase regression: 3.313475×10⁻⁴ rad per step and 0.03313475 rad after 100 steps; local Python execution PASS.
- FINDINGS_031.md — exact one-vector compression of the exponential memory; complete 2N augmented outer map; closed-form finite inner iteration and Jacobian; identifies discontinuity of F at zero.
- test_tsco_memory_compression.py — direct-history versus recursive-memory equivalence, affine solver closed form, a posteriori error bound, and F(0) discontinuity; local Python execution PASS.
- test_tsco_repaired_theorem.py — dependency-free regression test for the scalar proximal model; executed successfully in the working environment.

## Confirmed quantitative checks

- Geometric resonance at K=6: lnN=280.1115142805333; N=4.4759473527207435e121.
- Article's 3D inverse-square lattice sum diverges; finite cube partial sums grow from 14.6667 at radius 1 to 183.0091 at radius 12.
- Nonlocal series shown as Σ n^-4 is ζ(4), not ζ(2).
- Variation script has μc=2/3 hard-coded and returns x*=0.0239770591844; its p coefficient differs from the separate article value 1/K by factor Kx*=0.1438623551.
- stress_test.py has 82 reference constants and 83 formula outputs; B_s_meson is unmatched.
- The article, stress-test script, variation script and JSON use different N values.
- The displayed strange-quark formula evaluates to about 1.678e-28 at JSON N, while the article table prints 9.64e-30.
- mass_relation.json contains 20 particles and 380 directed relations (190 reciprocal pairs), not 32 particles as the article says.
- All 380 teta values are model/experimental, opposite to the article prose definition experimental/model.
- Literal standard-precedence parsing of JSON formula strings: 378 parse, 37 do not reproduce stored model_value, 2 fail parsing.
- Current PDG 2026 neutron mean life is 878.3±0.4 s; the article's prediction is around 879.8–880.0 s depending on N convention.
- Repaired proximal TSCO scalar regression: PASS; q=0.47619047619, unitary-phase input q=0.595238095238, x*=-2.27272727273.
- Public simulator iteration regression: PASS; q=0.900025, q^15=0.205976936749, actual linspace spacing 0.005016722408 versus declared dt=0.005.
- K=6 unitary TSCO counterexample: cyclic shift on 10 vertices preserves norm exactly (probe norm²=16513), with a two-complex-dimensional fixed subspace and a continuous global-phase family.
- Repaired graph TSCO regression: ||C||_F≤0.988951034908 < 1+γμ=1.5, so q≤0.659300689939; observed Lipschitz ratio 0.093214283343, 19 iterations to step 2.773e-14, fixed-point residual 6.804e-15.

## Open gates — no complete-theory verdict

1. Reproduce all 82 constants exactly by executing a frozen copy of the source script at each declared N; compare article, JSON, and code outputs row by row.
2. Independently source and validate every experimental reference value, uncertainty, renormalization scheme, and measurement method.
3. Rebuild the article's claimed 55×6 exponent matrix from its original source; reconcile it against the audited 69×6 and 70×6 versions, then recompute the 29/49 claimed identities.
4. Recompute every one of the 77 displayed formulas at every N convention, and check dimensions before comparing numerical values.
5. Reproduce the variation functional's grid scan, continuous stationary point, second derivative, parameter sensitivity, and alternative exponents.
6. Specify and simulate the exact random graph ensemble; compute finite-graph Laplacian spectra, heat traces, zeta functions, spectral dimensions, and graph distances over size sweeps.
7. Extend exact-Bernoulli graph runs to larger L and seeds, report solver residuals, and derive concentration bounds before asserting an asymptotic gap.
8. Identify the article's raw TSCO with a concrete finite-memory operator; verify its graph-dependent norm and variational convexity. The repaired proximal theorem is proved, but the raw article operator is still not. Historical uniqueness results catalogued in FINDINGS_022.md include an exact scalar dimension fixed point and a unique inductive-limit physical projector; neither is the raw TSCO fixed point without a proved equivalence.
9. Prove or refute discrete current conservation, continuum convergence, metric nondegeneracy, Lorentzian signature, and particle interpretation.
10. Build a source-backed particle-level mass dataset with covariance, scheme/scale, and preregistered held-out species; replace ratio-row statistics with rank-aware likelihoods.
11. Only then compare the surviving mechanism with BQG's binary-edge / Regge / causal-slab construction.
12. Decide whether TSCO is the physical unitary update or a separate equilibrium solver; define the phase/gauge quotient, fixed-space multiplicity, and stability notion before attempting a uniqueness proof.
13. If uniqueness is claimed only in a constrained physical sector, define that sector, prove invariance under the update, and establish that it contains exactly one admissible eigenray.
14. Recover all TSCO conserved observables and derive their commutant; test whether a non-arbitrary joint constraint sector exists and whether the eigenvalue-1 multiplicity there is exactly one.
15. Instantiate the complete finite-N TSCO (local, nonlocal, memory, meta) and compute its actual common symmetry algebra; toy circulant commutants are controls, not evidence about the unspecified raw operator.
16. Reconstruct the intended block Hamiltonian from source code; verify H_N†=H_N from edge orientation/reverse-edge rules, then compute dim ker(exp(−iH_N)−I) and test whether nonlocal, memory, and meta terms remove the spinor zero-mode degeneracy.
17. Search all public repository refs for a single implementation matching C^(2N), self-adjoint block H_N, nonlocal/history TSCO, and the meta term; if absent, retain the explicit implementation-theory mismatch and require a two-map equivalence theorem.
18. Derive the full augmented-history operator for the TSCO code and establish its spectrum/stability; compare that dissipative map with a separately specified physical unitary layer.
19. Prove a projective-state error bound between exact exp(−iHΔt) and normalized Euler under an explicit spectral bound on H; keep it separate from the memory/meta TSCO solver.
20. Interval-verify the radius-1e-8 local Banach-ball candidate for the 2N field-memory map on g=0.5; then extend the certificate across graph realizations and fixed forcing vectors. Separately test whether any global invariant region can be proved. Do not infer global uniqueness from the current finite set of initial-condition tests.

All findings are claim-specific and reproducible from the committed scripts and source hashes. No complete-theory verdict has been issued. The current crosswalk search did not locate a prior raw-TSCO theorem; this is a bounded search result, not proof that no such artifact exists elsewhere.
- FINDINGS_032.md — source-faithful reconstruction of the affine inner iteration; exact exponential memory bound; correction from 2N to the complete 3N state because the metric evolves; full block Jacobian; worst-case comparison-matrix spectral radius 1.0003388 (failure of a coarse contraction certificate, not proof of instability); zero-floor discontinuity and repaired-model distinction.
- test_tsco_full_augmented_map.py — dependency-free regression for the source-default memory recurrence, inner affine closed form, q-range, finite-horizon memory bound, zero-floor jump, 3N state accounting, and comparison-matrix spectral radius; local Python execution PASS.
- FINDINGS_033.md — proves the normal metric resolvent is a nonnegative row-stochastic averaging operator; derives invariant bounds for compressed memory and metric; builds a full 3×3 positive comparison matrix for the 3N augmented map. Its spectral radius is 1.000339087, so this conservative global contraction certificate fails due to a slow memory/field mode, while the metric relaxation mode is below one.
- test_tsco_metric_resolvent_and_3x3_bound.py — checks resolvent positivity/row sums on representative cycles, invariant bounds, metric derivative range, full comparison matrix and spectral radius; local Python execution PASS.
- FINDINGS_034.md — seeded N=120, 299-step source-parameter trajectory audit. All inner loops used 15 iterations; four propagated tangent directions contracted with finite-time average log growth rates around -0.00255 to -0.00303 per step. The analytic 3N Jacobian matched a central finite difference at step 150 with relative error 9.19e-11. This is trajectory-specific numerical evidence, not a global stability proof.
- audit_tsco_seeded_trajectory_jacobian.py — reproducible NetworkX/NumPy/SciPy audit with explicit graph, RNG, eigensolver, and tangent seeds; includes analytic Jacobian, finite-difference check, and four tangent directions. The underlying numerical calculations were executed locally and passed.
- FINDINGS_035.md — proves the source metric field is absorbed at the hard lower clip g=0.5 in at most 232 updates from the source initialization range [0.7,1.3] (336 from [0.5,2]); the seeded N=120 run reaches the floor at update 172. This is graph-independent for undirected graphs and shows the long-time metric is clipping-selected, not an emergent interior geometry.
- test_tsco_metric_floor_absorption.py — verifies resolvent positivity/row-stochasticity, the maximum-norm decay inequality, finite-time bounds, and absorption/invariance of the lower-floor state; local execution PASS.
- FINDINGS_036.md — 30,000-point source-faithful continuation for one fixed N=120 graph/forcing reaches a numerical fixed point; same-forcing perturbed initial states converge to the same state; local Jacobian spectral radius ≈0.99925597 with ≈1,344-step e-folding time. A state-dependent weighted comparison matrix gives a local contraction factor ≈0.9996231 on a field box; a radius-1e-8 Banach-ball candidate is self-mapping at floating-point precision, pending interval verification. Finite-time QR rates remain negative but approach zero with longer horizons; no global uniqueness theorem claimed.
- audit_tsco_long_horizon_fixed_point.py — reproduces long-horizon fixed point residuals, same-forcing initial-state convergence tests, and local (psi,memory) Jacobian spectral radius.
