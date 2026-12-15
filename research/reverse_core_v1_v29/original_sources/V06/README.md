# Reverse Core V6 — inverse-designed Hermitian E–KKV kernel

Scope: modified finite 140D SO(5) vector-link K5 diagnostic of V5. The corrections are inverse-designed to preserve the proven Euclidean anchor. They are not the unmodified production Peter–Weyl operator, not a derivation of full HDA, and not a proof of GR. The original Euclidean maps are preserved. All matrix ranks, nullspace equalities, projector identities and spectral-filter identities are computed over Q in the V5 parity similarity coordinates; physical inner product metric is S^* D S (odd entries multiplied by 2). No floating point thresholds select the kernels.

## Minimal inverse correction

Let P=|Z><Z|/<Z|Z>, Q=I-P. QG_vQ is Hermitian and annihilates Z. In the P/Q block basis every Hermitian correction enforcing this must cancel the original P-P and cross blocks; taking the Q-Q correction zero uniquely minimizes the Hilbert–Schmidt norm. Here E_v Z=0 and P B_v P=0, so the change is -P B_v-B_v P, of rank 2 and squared Hilbert–Schmidt norm 8589934592/7 per node (relative HS norm 0.18768328034). The original matrix norm squared is 313532925952/9. Operator norm squared of the correction is 4294967296/7, the minimum possible since any correction sends normalized Z to -G_v Z.

## Reverse derivation without inserting the vector in the operator

The original 60-map Euclidean master M_E is reconstructed from the raw magnetic matrices, including factor 32 in the Gram. Its fully active 32D block has the original characteristic polynomial V4. P is exactly V_all p(M_E), where V_all=product of the five active-volume projectors, and p(x)=prod_{mu>0}(1-x/mu) over the nine distinct positive eigenvalues on the fully active block. Exact degree-nine polynomial evaluation independently returns the same rank-one projector. It is not a fit to the vector coefficients. The volume selection and spectral dressing are new definitions of the modified model.

More economical locality relative to the node operator family: let A=M_v^E be the sum of the 12 original Euclidean Gram operators at node v. Its root-full zero projector P0 has rank 11, and the eigenspace of f(A)=A^2-4992 A+5750784 I at eigenvalue zero has rank 2, projector P2. Exactly f(A) B_v Z=0 and rank[B_v Z,A B_v Z]=2 at all five nodes. Hence both distinct eigenvalues 2496 +/- 192 sqrt(13) participate. Both projectors derive from the original local spectrum, not from Z. The inverse-designed correction B'_v=B_v-P0 B_v P2-P2 B_v P0 kills Z and preserves Hermiticity. Exact rank of the correction is 4, relative HS norm 0.21831117635. This is the recommended compact spectral modification; it is local in the sense of the node's original 12-map family, not a demonstrated uniformly local operator under graph refinement.

A projector-free alternative is q(ad_A^2) B_v, q(x)=1-7 x/17252352+x^2/33071516614656. It follows by squaring the two positive spectral values of A above. All five nodes independently yield identical coefficients; degree one in ad_A^2 is impossible on B_v Z because the two Krylov columns are independent. The fourth-order commutator filter is Hermitian but changes the operator by 101.78% in HS norm, so it is not the minimum perturbation. A third variant (I-P0)B_v(I-P0) changes it by 44.31%. All preserve the Euclidean part.

## Exact kernel and gap

All four variants have common rank 137 and identical three-dimensional kernel, the two original degenerate vectors plus Z. Proof: low-volume output rows remain unchanged (rank 101), forcing x=alpha Z+d, with d in the 38-dimensional zero-local-volume space. The modified constraints kill Z, are unchanged on d, and the remaining Euclidean map on d has rank 36. Thus the kernel is exactly 3D, and the fully active projection is exactly span Z. Equivalently the kernel orthogonal to the original degenerate subspace is one-dimensional. No numerical cutoff is used. The finite master has a positive gap; the second verifier certifies explicit lower bounds by positive principal minors of D*(M+P_kernel-gap I), with D the physical metric. SVD estimates are separate diagnostics, not proof.

## Off-shell algebra

For the minimum compression, exactly [QG_uQ,QG_vQ]=Q[G_u,G_v]Q-QG_u P G_vQ+QG_v P G_uQ. The additional bracket term has rank 2 in all ten pairs. All ten modified brackets fail to belong to the constant span of five constraints. This is not the microscopic HDA (no independently defined D, structure functions, or full graph/refinement domain). On-shell vanishing is automatic and not sufficient. The full Peter–Weyl embedding, uniform locality/refinement, physical Lorentzian history and unconditional Einstein equations remain unproved.

## Reproduce
The complete V5 inputs are included under v5/. Use Python 3.10+, SymPy, NumPy:

```
python reverse_fit.py v5
python resonant_filter.py
```

Exact sparse matrices, results JSON and execution logs accompany the source. For regenerating the V5 inputs from raw magnetic indices, follow the archived V5 README. This archive publishes an explicitly revised finite model, not an assertion that the old operator was equivalent to it.
