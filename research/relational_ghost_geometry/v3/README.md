# V3 — Dynamical selection audit of the original Euclidean W5 form

Date: 2026-12-06. Scope: finite archived-data reanalysis, not a new production Hamiltonian run or physical state-selection proof.

## Provenance and reproduction

Source: [actual Euclidean W5 log evidence](https://github.com/Shtenco/synergy_binary_quantum_theory/blob/research/bqg-v26-multiprecision-charge-20261109/research/node1_fullstate_gate_2026_10_31/V04_CROSS_BRANCH_REAL_EUCLIDEAN_W5_LOG_EVIDENCE.json), blob 0231c54d2e9a7fc9401995c999d3989f3f1f7648, Actions run 42121958625. Preserved local copy [evidence](w5_original_euclidean_evidence.json). Run with Node.js 18+:

    node w5_dynamic_selection.mjs

[Computed results](w5_dynamic_selection_results.json). The same numerical function was executed before committing. The saved Gram is a restricted positive form of stacked genuine Euclidean node maps; no new amplitudes, adjoints or Lorentzian output are claimed. The original production runner prunes amplitudes; source equivalence and full error certificates remain open.

## Original constraints and coherent input

Use the repository's real Clebsch-Gordan convention, coupling legs 1,2 to K and 3,4 to K, then to a singlet with coefficient (-1)^(K-M)/sqrt(2K+1). W5 has j=2 on ten K5 edges; four spectator intertwiners are fixed to K=0 and one ranges over K=0,1,2,3,4 (doubled labels 0,2,4,6,8). Project the regular Walsh spin-coherent product onto that one local intertwiner. This is not the all-node coherent K5 state (which has 5^5=3125 intertwiner components before any graph/spin changes), nor the original 16-cell seed. The j=1/2 check reproduces local Gauss weight 2/9. At j=2 the weight is 0.03957584862934674.

The stored Gram is real to 1.27e-15. Independent real symmetric diagonalization agrees with its archived spectrum to 4.27e-14, and full complex residuals are below 3e-14. The minimum eigenvalue is 32.41356449685596; gap to the next eigenvalue is 0.40490299224642. The normalized Walsh probe has expectation 32.962070822893615 and squared overlap with the minimum eigenvector 0.3026664131724543. Mirrored probe has the same expectation and is orthogonal to the original probe (fidelity ~1.8e-31). The normalized heat filter at T=32 approaches the same real minimum eigenvector for both probes (mutual fidelity ~0.999999999968); this erases their orientation distinction in this compressed diagnostic. The unnormalized filter tends to zero because no Euclidean common kernel exists in W5. This is not physical time, and exponentiating the compressed Gram is not equivalent to compressing the full-space heat kernel.

## Theorems and next gates

For any finite Hermitian positive M and normalized seed u with nonzero projection onto the unique lowest eigenvector v0, normalized heat filtering gives squared fidelity p0/(p0+sum_i>0 p_i exp(-2T(lambda_i-lambda0))). This selects the lowest mode, not necessarily a zero mode or a geometric state. No real-time relaxation follows from unitary evolution of a closed system.

For stacked E and correction B on the same output space, ||(c E+B)u|| >= (|c| sqrt(lambda_min(E*E))-||B||)||u||. With c=-2/3 the minimum required compensating operator norm is 3.795527455475631, numerically, for this W5 source. It is necessary, never sufficient. The lower bound for any particular normalized probe uses |c| ||E u||; relative phases matter. The full Lorentzian map is missing. Do not substitute raw KKV for its Hermitian-completed normalized operator.

The exact full-space compression identity P M P = P H* H P includes the leakage norm for a single H; P H P alone discards it. For multiple constraints stack the maps. If a common physical zero sector exists, P0 is its spectral projector. For a geometric subspace projector Pc, ||(I-Pc)P0||^2 = ||P0(I-Pc)P0||. A quantitative sufficient criterion is a form inequality M >= gamma (I-Pc)-epsilon I with gamma>0, implying all normalized zero modes have geometric leakage <=epsilon/gamma. This is a proposed test, not established for BQG.

Next: produce all-node coherent probes using the exact repository intertwiner ordering and orientation conventions; run original Euclidean maps at multiple cutoffs with no intermediate pruning and compare production/shadow linearity; compute full Lorentzian maps with independently checked adjoints and fixed normalizations on the same output carrier; assemble joint Gram including all cross terms. Examine physical spectral windows without shifting a positive eigenvalue to zero. Measure geometric moment defect, shape matching, orientation, and refinement uniformity on physically selected states. No physical status upgraded.
