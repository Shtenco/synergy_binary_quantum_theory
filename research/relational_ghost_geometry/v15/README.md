# V15 — all-node finite KKV and charged volume extension audit

2026-12-06. Scope: finite fixed-K5 diagnostics, not physical closure.

## Completed all-node calculation

Run V14 finite_kkv.py with --node 0,...,4. All 24 epsilon-oriented terms for each node, for both delta-form and literal commutators, have been evaluated (240 term matrices). The two versions are identical in the untruncated theory but not at the severe j<=1/2 wall. The stacked 700x140 matrices have numerical ranks 137 (E only), 139 (E+L delta form), 140 (E+L literal form), stable for singular thresholds 1e-12 through 1e-4. The delta form kernel is the zero-spin vacuum. Neither result is a physical verdict, because intermediate hits and outputs are truncated. The open V6 E Gram trace on the 32 all-jhalf directions is 723.619363199173; the hard cutoff trace is 24.356964481437657. The two full stacked H matrices differ by 1.544478967032 in Frobenius norm and 0.209515285453 in operator norm.

## Off-Gauss volume ambiguity

The original V123=sqrt(abs(T123)), T_abc=J_a dot (J_b cross J_c), acts on three legs only. It commutes exactly with the fourth-leg holonomy on the unrestricted carrier. Thus C_4(V123)=0 and six out of the 24 oriented KKV terms have zero volume factor. In the severe-wall literal calculation this is reproduced to <=5.93e-17 in term Frobenius norm. The delta form spuriously introduces the missing leg because the projected hh^dagger is not identity.

For the declared four-valent local Walsh geometry define T_sym=(T123-T124+T134-T234)/4. Gauss closure and the cancellation of the two repeated-generator commutator terms give T124 P_G=-T123 P_G, T134 P_G=T123 P_G, T234 P_G=-T123 P_G. Both T_sym and T123 preserve the invariant subspace, hence functional calculus yields V_sym P_G=V123 P_G for V_sym=sqrt(abs(T_sym)). On charged states they need not agree. The signed four-triple combination is, up to scale, the unique S4-alternating linear combination of distinct-leg triple products in the declared four-face formal carrier: permutations permute the triple labels with orientation sign, and the alternating condition fixes all four coefficients from one. The Gauss normalization fixes the factor 1/4. This does NOT establish uniqueness among all volume operators or select the physical dynamics.

Executed seven local spin quartets, with max Gauss triple difference 7.043e-16 and max volume difference 7.991e-15. On the 32 all-jhalf K5 input states, using all intermediate one-hit sectors (no wall reached), four open covariant volume maps were computed independently for the original and symmetric extension. Original C(V) Frobenius norms 3.4248806374166, 3.4248806374166, 3.4248806374166, 1.47844e-14. Symmetric norms 1.42183770432478 on all four edges. The maximum hh^-1 identity error on these 32 inputs is 2.353e-14. The charged extension differences are substantial despite identical Gauss volume. This is a candidate comparison, NOT replacement of the original operator. The full symmetric E, K and KKV still need evaluation and production equivalence.

Literature context: Brunnemann and Rideout, Class. Quantum Grav. 25 (2008) 065001, DOI 10.1088/0264-9381/25/6/065001; gauge-invariant reduction of orientation-weighted triple sums does not fix their full non-invariant continuation.

## Next physical gates

Derive orientation signs from the frozen binary routes (not from desired HDA results); compare original and symmetric extensions with open outputs, safe doubled-spin wall s_max+6 for full fixed-K5 KKV, all 24 terms and adjoint, no fitted coefficients. Then assemble stacked full gravitational constraints, independently derive diffeomorphism constraint and history/physical inner product. No physical kernel, metric phase, HDA, Einstein equation or independent infoton is established here. Full production proof and CI remain open.
