# TSCO theory rebuild — status

Branch: \`theory-rebuild/tsco-contractive-core-v1\`  
Parent: \`audit/habr-emergent-graph-independent-control-20261111\`  
Date: 2026-11-30

## Scope

This branch is a clean mathematical replacement model. It does not overwrite or silently reinterpret the audited article/source equations. Original audit findings 001–036 remain on the parent audit branch.

## Implemented

- \`THEORY_TSCO_CONTRACTIVE_CORE_V1.md\`: complete finite-dimensional model, invariant-domain proof, weighted-norm contraction proof, unique fixed point/global convergence theorem, exact stationary equations, forcing sensitivity bound, and explicit limits of the result.
- \`tsco_contractive_core.py\`: NumPy reference implementation of the new update map.
- \`test_tsco_contractive_core.py\`: deterministic regression tests for the contraction bound, invariant domain, convergence from independent initial states, forcing sensitivity, and a non-boundary constant-field metric equilibrium.

## Proven theorem

For every finite undirected weighted graph Laplacian \(L\), every nonnegative row-stochastic matrix \(P\), and every fixed forcing vector \(u\), the specified map preserves

\[
[-1,1]^N\times[-1.1,1.1]^N\times[0.8,1.2]^N.
\]

With the fixed parameter set in the theory document, it is a contraction in a weighted maximum norm with factor \(q<0.893\). Therefore it has a unique fixed point in that invariant domain and every initial state in the domain converges geometrically to it.

The bound is independent of graph size and topology within the stated assumptions. The fixed point is Lipschitz-continuous in the forcing with constant at most \(1000/107\) in the weighted norm.

## Not claimed

This is not a proof that the original article's equations are correct. It is not a derivation of Lorentzian geometry, Einstein's equations, quantum mechanics, particle masses, or cosmological observables. Those remain separate open research goals.

## Next gates

1. Execute the committed tests in a clean Python environment and record interpreter/NumPy versions.
2. Add graph-distance kernel constructions and prove their stochasticity/regularity conditions.
3. Derive and analyze a continuum limit for a specified graph sequence.
4. Introduce a genuine tensor-valued spacetime geometry with signature and coordinate covariance if the target remains relativistic spacetime.
5. Define observables and compare predictions against independent data.
