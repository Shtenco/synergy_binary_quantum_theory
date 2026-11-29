# Independent control audit: Habr emergent graph / small-world universe

Status: **OPEN — no endorsement, no rejection by assertion**  
Target: https://habr.com/ru/articles/1046730/  
Target code: https://github.com/homoastricus/emergent_graph_theory  
Control branch: `audit/habr-emergent-graph-independent-control-20261111`

## Independence contract

1. This audit is a separate research branch of BQG. It does not modify or redefine the canonical BQG model.
2. No formula, coefficient, exponent, normalization, particle assignment, or numerical result from the target article is accepted without an independent derivation.
3. Every displayed mathematical expression is entered in the formula ledger with source location, assumptions, dimensions, derivation status, independent implementation, test, and verdict.
4. Distinguish exact identities, asymptotic statements, numerical fits, definitions, assumptions, and physical claims. Never label a fit as a derivation.
5. Preserve the target's original values and code; all corrections are recorded as separate findings.
6. All fits are quarantined from prediction tests. Held-out data may not be used to refit the global scale or formula exponents.
7. Correlated observables and quantities defined from one another count as one dependency cluster, not independent confirmations.
8. Report failures and inconclusive results as first-class outcomes. No PASS from a plotting script or self-reported summary.

## BQG comparison boundary

The independent control may compare target claims with the established BQG research objects:
- binary edge variables (b_e\in\{0,1\});
- Regge-type geometry and curvature-squared term;
- line-integral blocking / perfect blocking;
- causal-slab transfer and canonical constraint structure;
- the project's current strict finite certificates and open physicalization gates.

These are comparison targets, not permission to silently replace the article's model with BQG assumptions. Any cross-theory mapping must be stated and proved separately.

## Audit sequence

- A0: freeze target article, code revision, data tables, and source hashes.
- A1: transcribe every formula and claim into the ledger.
- A2: independently recompute all elementary algebra and numerical values.
- A3: prove or refute graph/spectral derivations, including finite-size and asymptotic limits.
- A4: dimensional analysis and unit-system reconstruction for every dimensional observable.
- A5: reproduce the full constants and particle-mass pipeline from raw source, without trusting printed outputs.
- A6: identify every fitted / selected degree of freedom, including formula-family search and post-selection.
- A7: perform preregistered held-out tests with dependency-aware statistics.
- A8: compare the surviving mathematical mechanism with BQG without importing target-specific tuning.
- A9: issue a claim-by-claim verdict and archive reproducible tests.

## Initial findings (provisional, based on direct source inspection)

- The article's geometric resonance is a definition/criticality ansatz unless an independent dynamical derivation is supplied.
- The article's displayed 3D lattice sum \(\sum_{n\in\mathbb Z^3\setminus\{0\}}|n|^{-2}\) diverges; a finite value requires a specified cutoff/regularization and cannot equal \(K\zeta(2)\) as written.
- For a finite connected graph, \(\zeta_G(0)=N-1\) under the usual nonzero-spectrum definition by direct counting; this is distinct from the claimed \(N(2K)^{3/2}\) density-of-states expression.
- The local edge current and continuum metric claims require additional hypotheses and derivations; they do not follow from the displayed definitions alone.
- The public stress-test implementation contains a global fit of \(N\) to the same constants subsequently discussed as predictions; its LOO procedure refits \(N\) on the remaining constants.
- The public variation script inserts \(\mu_c=2/3\) and free-energy coefficients as inputs; its minimization does not independently derive that exponent.

These findings are initial and do not substitute for the complete formula-by-formula audit.


## TSCO theorem repair (2026-11-30)

A separate finite-graph theorem is now archived in `TSCO_REPAIRED_EXISTENCE_UNIQUENESS_THEOREM.md`. It proves a unique fixed point and geometric solver convergence for the proximal/implicit operator `T(X)=prox_{gamma Phi}(CX+f)` when the augmented finite-memory state is complete, `Phi` is proper lower-semicontinuous and strongly convex, and `||C|| < 1+gamma mu`. The dependency-free regression test is `test_tsco_repaired_theorem.py`.

This is a rigorous repair, not a retroactive proof of the article's raw explicit TSCO. The raw operator still requires an identified finite-memory realization, verified graph-dependent norm bound, and proof that its actual meta-functional is strongly convex (or a replacement monotonicity argument). The physical unitary propagator and the contractive equilibrium solver are kept as distinct maps; a unitary map cannot be a strict contraction in the same Hilbert norm.
