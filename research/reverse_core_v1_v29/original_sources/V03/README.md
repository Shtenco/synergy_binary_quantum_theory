# BQG Reverse Core V3 — exact fixed-spin obstruction and refinement fixed point

## Scope

This is a reproducible exact theorem for the all-j=1/2, five-state SO(5) vector-link K5 finite Euclidean constraint family and a separate fixed-spin Pachner tensor-contraction model with sorted frames and identity internal intertwiner gluing. It is not the full Peter-Weyl Lorentzian E-KKV-D family or a proof of continuum HDA. Bare fixed-spin Pachner invariance is not required by general interacting 4D gravity. No modification of the original Hamiltonian or GitHub.

Sources (pinned GitHub):
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/5a4685d2f734/K5_S5_CARRIER_SYMMETRY_PREREGISTRATION.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/five_tetrahedron_vertex_gate.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/k5_thiemann_constraint_gate.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/k5_quantum_geometry_bridge.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/su2_quantum_link_vector5_gate.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/3ef24222d703/research/relational_ghost_geometry/v48/README.md

## Exact theorem

Use physical amplitude coordinates c_b/3^(weight(b)/2), with c an integer or complex coefficient vector. Four adjacent-transposition matrices of S5 are constructed exactly from the local [2,2] recoupling tensors, with Coxeter relations verified. Their simultaneous alternating space has dimension 2. Let Z be the primitive integer coordinate vector of the original independent simplex amplitude, W the primitive orthogonal second basis in symmetry_rg_results.json. Their squared norms in physical coordinates are 56/9 and 560, cross term zero. The original simplex amplitude is Z/4 in this convention. Every ray is T(t)=Z+t W, or W at infinity. Contract internal tetrahedron labels with the identity in the fixed sorted frames, with all triangle spins 1/2. Each of the two move boundary vectors is a polynomial of degree equal to the number of vertices being contracted; exact integer interpolation gives them all. Projective equality requires every cross minor to vanish. The gcd of pivot cross minors (nonzero ones) for 1-5, 2-4 and 3-3 respectively, up to constants, is:

- (6t-1)(594t^2+54t-1)(7776t^3+3546t^2+228t-1)
- (t+1)(6t-1)
- (t+1)^3(6t-1)

Their common gcd is 6t-1. The point at infinity fails. The extra candidate t=-1 for 2-4 and 3-3 arises because the chosen pivot vanishes; independent nonzero cross minors 6175160712 and 12350321424, respectively, exclude it. The exact counts of real projective fixed points are therefore 6, 1, 1. All candidate boundary vectors were independently checked to be nonzero. The common candidate has nonzero amplitudes on both sides of each move and all cross minors vanish exactly. Thus exactly one ray in this complex projective sign sector satisfies all three representative fixed-spin projective moves in this declared matching. This does not certify an invariant state sum with a common normalization across all moves or arbitrary spin histories.

The common ray T*=Z+W/6 is, in normalized Y eigenbasis, (|01010>+|10101>)/sqrt(2). Fidelity to Z is 2/7. All 20 directed one-to-one channel transfer singular spectra are (1,0,0). The local distinguishability of one logical component does not decay. The four independently refined star supports have zero rank overlap with original V46, rank 1 with V48 in all 16 previous natural Q4 partitions (fixed sorted port assignments). The additional consecutive control has ranks 1 and 3. No general no-go over arbitrary port basis maps is claimed.

## Exact original K5 physical constraint comparison

Reconstruct the five-state SO(5) link generator matrices and standard magnetic basis symbolically. The U components divided by i sqrt(2) have integer entries; adjoints in that scaling are negative transposes of the transposed color components. The fully active Gauss input is assembled as exact integer sparse states with common denominator 32*3^5. The source's active-link volume projector makes [U(c,v),V_v]=U(c,v) on this input. All 60 original local operators are evaluated with exact integer loops, and their raw outputs projected into the entire relevant four-dimensional Gauss sector (triangle inactive, other edges active). Norm squares equal raw norm squares exactly, not by assuming projection loss zero. The overall squared factor from five U hits is 32. For Z every projected output is exactly zero; for W all 60 are nonzero, each with squared norm 75264. Thus the identity-metric master restricted in quadratic form to the orthonormal Z,W coordinates equals diag(0,8064). In particular its normalized expectation on T* equals (5/7)*8064=5760 exactly. This proves the physical null ray in the original finite alternating sector is Z, not T*. The two conditions have no common nonzero vector/ray on this sector. No claim about the kernel outside the alternating sector or the full Lorentzian theory follows from this calculation.

## Actual 1-5 flow from the original state

In this coordinate chart, 1-5 induces the exact rational map r(t) stored in the results. On [0,1/200] it maps the interval into itself. Direct rational monomial interval bounds give 0<=r'(t)<=378684727447027597211/459045000000000000000<0.825. Banach therefore guarantees convergence from t=0 to a unique fixed point in that interval, isolated between 35875/8708304 and 71419/17336261 (approximately 0.0041196311015). This fixed point has fidelity approximately 0.998474907 to Z but is not the common point of the other moves and is not the exact original finite master null ray. No conclusion about physical renormalization with running spin amplitudes and nontrivial gluing is drawn from this map.

## Consequence

A fixed bare all-half tensor cannot simultaneously meet the original finite Euclidean null condition and the three selected Pachner conditions. The correct next target is the renormalized physical boundary amplitude with variable spin and induced internal gluing/measure, not another rescaling of the same bare tensor. Establishing equivalence to full E-KKV-D, physical metric/history and off-shell HDA remains open. An exact induced parent projector does not supply those missing identities.

## Reproduce

Python 3.10+, numpy, sympy. Run `python symmetry_rg.py`, `python fixed_point_physics.py`, `python exact_k5_constraint.py` in this directory. All three scripts executed successfully. Exact input tensor is reconstructed by the first script, no external matrices required. SHA256SUMS covers the seven content files.
