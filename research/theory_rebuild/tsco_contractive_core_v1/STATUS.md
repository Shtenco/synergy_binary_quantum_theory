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
