# BQG Reverse Core V4: exact full finite K5 kernel

## Scope and provenance
The five-state SO(5) vector-link finite K5 model, with the active-link local volume projector and the 60 original Euclidean Thiemann-type local constraint maps. This is not the full Peter-Weyl Lorentzian Hamiltonian, diffeomorphism constraints, refinement habitat or physical HDA. Neither the original operators nor the GitHub repository were changed.

Original source commit: 74a89b47e0a692509f5df4304e8192eb11bbde86.
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/k5_thiemann_constraint_gate.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/k5_quantum_geometry_bridge.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/su2_quantum_link_vector5_gate.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/five_tetrahedron_vertex_gate.py

## Exact full kernel theorem
For the 10 K5 links, enumerate all active masks with even incident degree at each vertex. There are 64. At degree 0 or 2 the local singlet dimension is 1, and at degree 4 it is 2. The full Gauss dimension is therefore 140. The integer magnetic-space tensor bases in the verifier are mutually orthogonal, from orthogonality of distinct active masks and the local singlet tensors. Their squared norms are 2^(number of degree-2 vertices) * 4^(number of degree-4 vertices) * 3^(number of recoupling-1 labels). The exact SO(5) link matrices are obtained from the source generators by symbolic magnetic basis change and removal of a common i sqrt(2) factor.

A constraint with root v vanishes identically on an input sector with degree(v) less than 4. Indeed the active-link projector and its image after a single spur toggle both vanish there (Gauss degrees are even). On degree 4 the commutator reduces exactly to the single reverse spur transporter. Two spur hits restore the spur active label, and the three triangle hits toggle the triangle mask. Thus each fixed constraint maps input mask m to m XOR triangle, with distinct inputs giving distinct output masks. The positive master M=sum C_a^dag C_a is exactly block diagonal in masks. The factor in its quadratic form from five stripped link factors is 32.

All 3240 potentially nonzero constraint columns were recomputed; all 5160 other columns are analytically zero. For every computed column the projected squared norm equals the raw squared norm exactly, hence there is no missing Gauss output. The local integer overlap matrices are archived; the Gram matrix in unnormalized coordinates is the sum of 32 A^T D_out^{-1} A. It is converted to a self-adjoint operator in the weighted inner product using D_in^{-1}. Rational rank and characteristic polynomials are computed via SymPy DomainMatrix.

| Fully active vertices | Sectors | Dimension | Rank | Nullity |
|---:|---:|---:|---:|---:|
|0|38|38|0|38|
|1|15|30|30|0|
|2|10|40|40|0|
|5|1|32|31|1|
|Total|64|140|101|39|

The two-dimensional one-full-vertex sectors have eigenvalues 1152 and 3456. The four-dimensional two-full-vertex sectors have eigenvalues 1152, 3456 (twice), 5760. The full-active 32D characteristic polynomial is exactly

lambda*(lambda-9216)*(lambda-8064)*(lambda-6912)^5*(lambda-6336)^4*(lambda-5760)*(lambda-5184)^4*(lambda-4608)^5*(lambda^2-11520 lambda+23887872)^5.

The zero eigenvector is exactly the independently constructed original simplex tensor Z. Rank 31 on the full-active block, not only on the alternating S5 sector, proves uniqueness there. The full kernel is the 38-dimensional zero-volume sector direct sum the span of Z. Nondegenerate physical projector in this model is the product of the five volume projectors times the zero spectral projector. The global positive master gap is 1152 and the full-active gap is 5760-1152 sqrt(7). Both refer to the frozen normalization of the original identity-metric master. With another strictly positive constraint-space metric the zero space is unchanged, but the positive gaps generally change.

## Exact spectral projection and projected 1-5 refinement
The polynomial p(x)=product(1-x/a)*(x^2-11520 x+23887872)/23887872, with a in {1152,3456,4608,5184,5760,6336,6912,8064,9216}, is exactly the spectral indicator of the master zero eigenvalue. It was evaluated on the full-active exact matrix and verified equal to P_Z, the rank-one orthogonal projector in the D-weighted coordinates. In each other block, the characteristic polynomial's distinct factors divide x p(x), giving the corresponding exact zero projector.

Use the original V3 fixed-spin identity gluing result on the common five-port boundary. In the same amplitude coordinates the unprojected 1-5 contraction of Z is A_5(Z)=(808/189)Z+(8/1701)W, where W is orthogonal to Z. Thus P_Z A_5(Z)=(808/189)Z exactly. The correction relative to Z is 1/909, the bare squared fidelity 91809/91819, and the bare normalized master expectation 11520/13117. The nonzero projected normalized ray is invariant under repetition of this common-boundary projection. This establishes a projected 1-5 identity, not bare Pachner invariance, full cylindrical consistency, or refined-graph constraint annihilation. The V3 exact obstruction to one unchanged bare all-half tensor satisfying all three moves still holds, but that extra requirement is not necessary for the finite K5 kernel. The 2-4 and 3-3 moves require independently derived physical projectors on different boundaries; no such projectors were assumed or invented here.

## Limits
The result proves the exact physical kernel of the declared finite Euclidean model. A single nondegenerate line is insufficient to derive independent physical graviton polarizations, an intrinsic relational clock, or a connected physical metric response. The missing theorem remains a constraint-preserving physical refinement map for one and the same full Lorentzian E-KKV-D family with common domains, positive physical metric/rigging and off-shell HDA, followed by a controlled continuum/semiclassical limit. The conditional ADM/HDA result from the repository gives c=1/2, AB=1 and the Einstein-Hilbert leading form within its hypotheses; the present calculation does not establish those hypotheses from the microscopic dynamics. Do not label full BQG proven.

## Reproduce
Python 3.10+, NumPy, SymPy. The prior V3 source symmetry_rg.py and exact output are included unchanged for independent reconstruction of Z, W and the raw Pachner polynomial (optional rerun). In this V4 pass both new programs were executed:

```
python exact_full_k5.py
python physical_projector.py
```

The first takes about 8-10 seconds on the tested container. SHA256SUMS verifies all included files; run `sha256sum -c SHA256SUMS`.
