# BQG Hidden Dimensions V11 - intersecting-square KKV and an infinite one-half obstruction

Research date: 2026-12-12 (Asia/Qostanay). Continuation of the saved local V10 experiment, based on the pinned V9 repository and V56 KKV formulas. The candidate is the unchanged fixed-Q4 V41/V42 square-spur Hamiltonian with the V15 symmetric absolute volume. Claims about all roots assume the historical signed translation covariance (not independently established here) and the declared E/two-square B spin support rules. This is not a graph-changing production equivalence, physical H/D/HDA proof, or proof of the Einstein limit. V11 is a local reproducibility package, not a GitHub publication.

## 1. Four-plane infinite product carrier and exact E uniqueness

Let P be the set of all spin assignments with independent nonnegative integer doubled labels on the four uniform parallel squares with directions 1,2 and roots 0,4,8,12; all transverse edges have doubled label 1. This is an infinite carrier, not a finite cutoff. For a cross-plane E square with directions 1,4, its two altered transverse edges fix the square uniquely. The remaining unchanged edges in each plane fix all four original spin labels. E flips the grade, B preserves it. Consequently, within a fixed-grade P, every such output has exactly one potential input sector (assuming the target is Gauss-admissible). An interval-certified injective block at the all-half anchor proves that anchor must vanish for any common kernel state in such a fixed-grade P. It does not establish injectivity at every spin level.

`parallel_E.py` calculates 20 actual 16x16 cross-plane E blocks, all numerically rank 16. Seven low-label combinations (1,1), (1,2), (2,1), (2,2), (1,3), (3,1), (3,3) have exact 112-bit dyadic left-inverse certificates using the V10 evaluator. Max certified defect 5.733e-14. The smallest sampled numerical singular value is 0.0027584255393957916, and the minimum certified infinity-norm lower bound among the seven is 0.0024683805086863683. No extrapolation to all labels is asserted.

## 2. New actual KKV block for intersecting squares

`parallel_B.py` transcribes the historical V56 numerical K, CV, CK and raw KKV evaluator, adapted from disjoint squares to q1=(1,4), q2=(2,4) sharing the (0,4) edge. At the all-half input, raise the common edge by two doubled-spin units and all six other edges by one. The intermediate spin on the shared edge is uniquely fixed at 2; include both orders, all 24 signed triples and Hermitian completion B=16i/9*(L-L_reverse^*). The two distinct changed outer transverse edges and the shared +2 edge force this specific pair of squares. At least two unchanged horizontal edges in each affected plane determine its original uniform label. Thus the all-half anchor is the unique possible preimage in P, even when both grades are included. No E square can reach the three changed transverse edges (one shifted by two).

Numerical results: 64x64 B, rank 64 at tolerance 1e-10, min singular value 0.021909513109066758, Frobenius norm 0.8126923545004383. K regression 1.49e-15 versus independently implemented E/volume commutator; CK anti-Hermiticity errors below 3.71e-15. These are numerical checks; the B rank is not yet interval-certified. In particular, the full two-grade P anchor exclusion remains a numerical conclusion until the B rank is validated exactly. No arbitrary full-H amplitude calculation is claimed.

## 3. Actual local E repair, exact existence of isometric compensation

`repair_B_leakage.py` independently enumerates the reverse support of the new target: 96 E and 2607 B candidate sectors. These are necessary support upper bounds, not counts of nonzero amplitudes. Sixteen E candidates minimize the number of changed transverse labels (two). Actual E matrices are evaluated for all 16. Two have invertible 16x16 local blocks, yielding surjective 64x64 maps after tensoring the relevant spectator factors. Their interval right-inverse defects are below 4.86e-15 and 4.24e-15. Each can compensate the selected B output for any input in the full 64-dimensional active anchor space; numerical relative residuals 1.194e-15 and 1.167e-15.

`isometric_repair.py` constructs A=[A1 A2], shape 64x128, rank 64 and nullity 64. For exact A, B, surjectivity of A is already interval-certified. X0=-A^+B, N is an isometry onto ker A. For any c>=||X0||^2, X=X0+N sqrt(c I-X0^*X0) gives AX=-B and X^*X=c I. Thus F=(I,X)/sqrt(1+c) is an exact isometry into the three sectors. All ten untouched vertex factors are identical, so F intertwines the blockwise identical spectator operator algebra and preserves its code compressions. It does not automatically preserve individually resolved spin labels, or errors on active vertices. If the input is the V46 distance-4 code, detection of weight <=3 errors supported entirely on those spectator vertices follows from the isometry and commutation, not from a new test of every physical error. The claim concerns this one selected row only.

Numerical implementation: A min singular value 0.30483517981892655; ||X0||^2=0.17182196129706215; choose c=0.18 (numerical choice, not separately interval-certified). Anchor norm fraction 0.8474576271186441; correction fraction 0.15254237288135594; selected equation residual 1.456316151290872e-15; isometry defect 3.921254011935983e-15. Positive all-half volume scalar 0.6580370064762461 gives numerical anchor contribution lower bound 0.5576584800646154 for the positive spin-diagonal local volume. Separate spin-label effects on the whole active space have nonscalar defects 0.09088565, so this construction does not show full KL protection. The exact existence theorem does not depend on the numerical choice c=0.18: one can choose c using the exact norm.

## 4. Strict infinite one-half extension theorem

Let A_half be *all* Gauss-admissible spin assignments on the twelve edges wholly inside the half bit8=0, with the other twenty edge labels frozen to 1. The carrier P union A_half allows arbitrary, unbounded near-half spin variation, not just the 16 candidates above. We prove, conditional on the fixed support and signed root covariance, that a solution of every H_v on this carrier has zero component on A_half minus P. Thus the common kernel restricted to this union coincides with the common kernel restricted to P. This is not a theorem of global kernel nonexistence.

Proof: for a source z in A_half minus P, choose a root v in the remote half (bit8=1) and raise all four edges of its square with directions (1,2) from 1 to 2. At every such root, a finite exact support check of six squares and 21 unordered square pairs shows that among sources in A_half the only possible E preimage is z, and there is no B preimage: any distinct second square produces a forbidden change on a frozen edge; a repeated square changes labels by even amounts. The only near-half edges accessible by any incident square or pair at root v are the three edges incident to its opposite near vertex v xor 8. If z has a nonunit near transverse edge, choose v so that this edge is not in that star. Otherwise z not in P means one near horizontal plane is nonuniform; choose v above the other plane. In both cases no P source can produce the target, since P is uniform on each horizontal plane and has transverse labels 1. The target has a unique E preimage in the whole infinite union, and no B preimage. Its local E map is the all-half 16x16 remote block tensored with exact spectator identity. The V10 exact interval inverse was independently recomputed: defect 1.4330502810054064e-16, induced infinity norm lower bound 0.0040186473291918415. Injectivity forces the z component to vanish. This argument covers every z in A_half minus P without a spin cutoff and both grades. Signed root translation is needed for transfer of the local block.

`remote_exclusion.py` independently enumerates all reverse supports for 16 actual minimal E repair candidates and proves unique E preimages, no B in P union A_half. `halfspace_theorem.py` generalizes the argument; in the reverse support of the original KKV witness, 48 E and 570 B inputs lie in A_half. The anchor is the sole P input. All 617 other near-half potential sources are excluded in this carrier, including 48 E and 569 B, leaving 48 E and 2037 B candidates outside A_half as necessary support search targets. These counts do not imply existence or nonzero amplitudes. Two-grade anchor elimination in P still relies on the numerical B rank; the theorem itself is exact conditional on the declared covariance/support.

## 5. Next scientific tasks

A viable anchored solution must not be restricted to P plus the single half's frozen-edge extension (conditional on validation of the B anchor rank). Candidate families must include both spatial halves or linking edges and be closed against all-root E and B leakage. Compute actual B amplitudes for the new reverse frontier, certify the 64x64 KKV rank with exact intervals, and build a nested weighted constraint sequence with complete preimages. Use the V61 minimum-norm orthogonal correction recurrence and prove summable weighted costs rather than merely finite residuals. Use the same three logical columns for volume nondegeneracy, error-algebra KL conditions, and all constraints, including the independent D and HDA requirements. A strictly positive uniform anchored Gram bound remains unproved. No full physical kernel claimed.

## Reproduction

Python 3.10+, numpy, scipy, sympy. The package includes the V10 helper sources (frontier, e_pilot, certify_unique, all_root_support and witnesses). These are included as dependencies, not new V11 results. Run in the extracted directory:

```
python parallel_E.py
python parallel_B.py
python repair_B_leakage.py
python remote_exclusion.py
python halfspace_theorem.py
python isometric_repair.py
python verify_v11.py
```

Before rerunning check SHA256SUMS. Recomputed timing and numerical bytes can differ. The interval certificates are rigorous arithmetic verifiers for their specific E matrices; KKV is numerical. NPZ archives retain the actual numeric E, KKV, repair, remote and isometry matrices. Pinned historical references:
- https://github.com/Shtenco/synergy_binary_quantum_theory/tree/ed57e80355cf3a6e7ea68864ba3e03a7a7a4c6a6/research/hidden_dimensions/v9
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/ed57e80355cf3a6e7ea68864ba3e03a7a7a4c6a6/research/hidden_dimensions/v4/deps/bqg_v56/targeted_mixed_B.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/tree/c51b8789ddbb01cbdcce249cd7b908884765ab4e/research/relational_ghost_geometry/v46
