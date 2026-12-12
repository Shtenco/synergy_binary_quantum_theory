# BQG Hidden Dimensions V15 — conditional all-node local single-site protection

2026-12-12. Fixed V41/V42 square-spur H, V15 symmetric volume, V46 code, V12 A and B interval matrices, c=9/50. No fit or coefficient change. This report is a publication checkpoint: the full V15 original matrices and source bundle remain local. The exact original V10–V12 ZIPs are published in ../.. /original_archives (see repository tree). This is not proof of the full Hamiltonian kernel or off-shell HDA.

## Result

For the selected row, X=X0+N U exp(K) S, with X0=-A^+B, N an exact kernel isometry and S=(cI-X0^T X0)^(1/2), guarantees AX=-B and X^T X=cI. V14's 1450 independent spectator constraints are retained. Add 156 scalar-compression conditions for X,Y,Z on active vertices [0,1,2,4,5,6] separately in both correction sectors; exact integer contraction of V46 shows 60 identically zero and 96 nonzero conditions. First search residual 7.929602797509953e-13 had four nearly singular directions. Seeded tangent perturbation and Gauss-Newton returned residual 3.4396671186694232e-16, selected-row residual 1.239968827184038e-15, isometry residual 3.4689381254911332e-15, unweighted Jacobian min singular value .0003366520304901791.

For the exact equation vector f in dyadic tangent coordinates Z and output preconditioner P0, verify the old row span by integer elimination (3372 rows, rank 1450), all exact zero identities, polar factors and positive square root enclosures (V12), and the preconditioner with Cholesky witnesses. ||Z||<1.001; ||P_s||<240, ||P_a||<3100; ambient preconditioned gradient norm <101; its Lipschitz constant <7500. Exact dyadic center contractions use V46 coefficients integer/192. The preconditioned origin residual <7.2e-6, base derivative defect <.01, Hessian <3000 on radius 2e-5. Thus the map y -> y-P0 f(Zy) has Lipschitz constant <.071, image radius <8.7e-6. Banach yields a root. Base derivative invertibility also implies P0 invertible and the exact 1546-row Jacobian has full row rank. Conditional on archived A,B intervals and stated binary64 rounding assumptions. Anchor weight 50/59, prior local volume lower bound .5576584800645. Scope: scalar compression of sector/spectator Pauli products of weight <=3 and sector/single-active-site Pauli; no claim for joint active products or all physical errors.

## Held-out failure

144 direct single-site tests across three sectors, max numerical defect <3.82e-17. In the second correction sector the held-out Pauli Z1 Z5 has exact dyadic diagonal difference .009859760704828066, uniformly >=.00984218418137044 across this parameter ball. This rules out this local branch for stronger error algebra, not all repairs. Boundary KKV stays at 10/16 (7 direct, 3 transported). No missing block is assumed zero.

## Recovered GR evidence

Repository inventory 306 branches / 186 distinct heads before this branch. Targeted branch/commit and archived-source audit, not exhaustive recomputation of every source.
- QUBIT_TO_EINSTEIN_END_TO_END.md: encoded S4 control Lambda=2.999999897308107; ASD negative control >=.737225989.
- REGGE_EH_CUBIC_BRIDGE.md: quadratic/cubic extrapolates .497924/.491859 toward .5; CUBIC_WARD_SCALING.md: .155213 -> .0121031 from L=3..8.
- CONDITIONAL_GR_QM_BRIDGE_AUDIT_2026-11-26.md: c=1/2, AB=1 conditional ADM HDA; EH endpoint conditional.
- ecd76fbed79d0e7ece63d2d5e47eb04a4e7d301d: selected coherent-intertwiner semiclassical limit O(1/j), not dynamical selection.
- docs/compact_holonomies/verification/v2_3_verified_quantum_verify_quantum_linearized_3d.log: rank-2 TT residue, positive inner product, unitarity defect 3.305967926522289e-16; linear constraints only.
- A19 chosen covariant EFT is not a microscopic derivation. No standalone gravitational one-loop calculation located in the targeted search; archived one-loop gauge coupling unification is not that calculation.

The prior GR results are preserved as conditional theorems and finite controls. The common physical kernel, physical history and metric, full protected error algebra, nonlinear HDA, and microscopic continuum limit remain open.

## Local bundles
Portable: bqg_hidden_dimensions_v15_portable.zip, 861312 bytes, SHA256 ae860512cca6c71063b6c8ac096400566cf0efd7a5302f6740e89dedc00f98d3.
Full: bqg_hidden_dimensions_v15_reproducible.zip, 43115623 bytes, SHA256 b83da8504b9c793da409726eb5ed651d02b8e812e3c2da5dd587cb1ff53cd230.
Both internal SHA256 manifests passed locally. Not yet uploaded as Git blobs. Original V13/V14 full bundle likewise pending.
