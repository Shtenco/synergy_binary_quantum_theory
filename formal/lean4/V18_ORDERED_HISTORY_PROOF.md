# Reverse V1–V29: exact ordered-route compensation (V18)

This pass uses only the original V18 matrices/route prescription and the historical V21/V27 transport results. No V61 data, modified microscopic coefficients, fitted counterterm, or new production degrees of freedom.

## Exact all-order operator identity

Write the two existing orderings of the V18 route operator as L_N=N Omega and R_N=Omega N. Restore the historical regulator by replacing Omega with Omega/e. Put A_N=(L_N+R_N)/2 (the original route generator), B_N=(R_N-L_N)/2. Direct multiplication in any associative algebra gives

[A_N,A_M]-[B_N,B_M]
= (N Omega^2 M-M Omega^2 N + Omega[N,M]Omega)/2.

For commuting scalar lapse multiplication N,M the last term is zero. The remaining term is the independently specified V18 Fourier shift, because Omega(k)^2=k_a Q^{ab} k_b; its transfer for two modes s,r is (k+(s+r)/2)_a Q^{ab}(r-s)_b. This derivation requires no mutual commutativity of the Q components, no small-lapse approximation, and no numerical fit. The whole old route anomaly is exactly the odd-ordering commutator, with the same e^-2 scaling. The compensated ordered bracket therefore has the same weak limit as the independent shift wherever that limit exists. No separate limit of either divergent term is required.

Important: this is an exact relation between existing orderings, not an equality of the ordinary commutator of the original A with the independent shift. It does not identify the required odd-ordering term with the actual V19 graph-changing history currents.

## Full-carrier and exact mixed-history calculations

The independent local verifier regenerates the original 30,720 color paths and the 140-dimensional rational common kernel from the SHA-256 verified original monolith. On all 38 scalar masks and three coordinate-axis pairs, 114/114 radical identities hold; all 65 nonzero old residual coefficients match the odd-ordering coefficient exactly. In the original normalized intermediate kernel ray, the old mean residual is (81-21 sqrt(2)-21 sqrt(3)-6 sqrt(6))/9280, about 2.49471739783957e-5. Compressing individual route actions alone leaves a different nonzero defect about 1.09664826021139e-6; projection alone is not the required compensation.

Full original noncommuting flux Gram blocks are independently reconstructed in orthonormal coordinates from the local singlets. Across 24 fixed Fourier input/shift triples on all 140 input/output directions (470,400 entries), the maximum Frobenius error of the compensated bracket normalized by max(1,||shift||_F) is 2.7417190837358126e-14. The largest uncorrected Frobenius defect is 0.33793265580839876. These are numerical regressions of the exact algebraic theorem, not a replacement for it.

In the original rational coordinates J_v=4 D^-1(R_v+R_v^T)=sqrt(2)H_v, and on the 22 one-dimensional singlet masks supporting n1 the six original flux components 120 Q_ab are exact integer multiplication. The thirty actual vectors J_v (120 Q_ab)n1 have exact rank 20; 29 are nonzero. The Gram norm of n1 is 464. In particular ||H_0 Q_01 n1_hat||^2=648/725, where n1_hat is the normalized physical vector. Thus genuinely mixed metric/history directions exist in the original carrier. These data do not fix the coefficient or dynamical rule with which the required odd bracket would occur.

## A constructive realization and the physical test that remains

The Hermitian block operator (for self-adjoint A and anti-self-adjoint B)
K_N = [[A_N,B_N],[-B_N,-A_N]]
is exactly the Hadamard transform of [[0,L_N],[R_N,0]]. The upper diagonal of [K_N,K_M] equals the independent shift S=(N Omega^2 M-M Omega^2 N)/2. But the off-diagonal block is ALSO S for commuting lapses, so projecting the top block is not a proof of full HDA; the additional carrier and its full shift would need independent physical identification.

The V21/V27 constructions cancel bare H-only curvature by derivatives on the supplied embedding, but do not supply a verified equality between their mixed geometric history maps and the V18 odd route ordering. Their finite reference carriers also differ. The old route prescription uses A alone. The new exact split specifies the required compensation without choosing any empirical coefficients; it does not prove that the unchanged original graph histories supply it. This is not a global no-go. No full microscopic Lorentzian/continuum HDA or unconditional focusing claim is made.

## Reproduction and formal verification

Run from repository root:
    OPENBLAS_NUM_THREADS=1 python formal/lean4/verify_v18_ordered_history.py /path/to/BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py results.json

Original source hashes are checked before reconstruction. The monolith is the preserved user archive, not claimed to be part of this repository.

Before this extension, all 110 prepared Lean theorems passed: original 81, ContinuumGR 9, MicroscopicBridge 7, HistoricalV18 13 (run 49081131857). The six new OrderedHistory declarations are pending independent Lean compilation and axiom inspection. All prior theorem files are unchanged.
