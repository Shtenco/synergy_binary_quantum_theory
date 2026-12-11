# BQG Hidden Dimensions V1 — exact access structure and compact-coordinate test

Research date: 2026-12-11 (Asia/Qostanay). Scope: fixed historical V46 kinematic qutrit on Q4. No claim of physical Hamiltonian kernel, string compactification, or additional spacetime dimensions.

## Exact access structure

The three codewords are equal normalized superpositions of the signed Q4 automorphism orbits of masks 1782, 6030, 1020, each of size 96. For a subset A, compute the compressed local operator system W* B(H_A) W. Its traceless Hermitian real dimension r(A) is the rank over Q of the reduced transition-matrix coefficients after quotienting out scalars. Exact integer elimination on all 402 subset-orbit representatives (and each final representative as a separate check) covers 65536 subsets. The action of signed graph automorphisms on each logical state is the identity (1152 direct orbit checks). This justifies the orbit reduction. Full monotonicity over subset inclusion is checked.

- r(A)=0: no logical information in that region; all states have identical reduced density matrix.
- r(A)=8: complete statistical tomography on repeated preparations; not necessarily exact recovery of an unknown state.
- Erasure of complement B is correctable iff r(B)=0. All logical operators can then be reconstructed on A.
- More generally, the recoverable logical algebra on A is the commutant of the compressed complementary-region operator system. Compute its complex dimension by exact rational linear equations [X,M]=0. This is the standard finite-dimensional operator-algebra QEC criterion; the new calculation is its application to the V46 carrier.

Results: all subsets of <=3 nodes hidden; 1104 of 1820 four-node and 192 of 4368 five-node subsets hidden; no hidden subsets of size >=6. Full combined tomography from multiple regions first possible at weight bound 7; full tomography in one region first at 8 (3648 regions). Both complementary halves have full statistical tomography in 768 unordered 8+8 partitions, but neither half has full quantum recovery. Earliest exact full recovery: 192 eleven-node regions. Every region of size >=13 recovers. Earliest noncommutative recoverable algebra is C direct sum M2 at size 9 (192 regions). Eight six-node regions recover C^3, a classical three-outcome algebra. These are properties of the code, not a physical partition into observed and extra spatial dimensions.

The numerical entropy diagnostic uses a maximally entangled logical reference R and the encoded state. I(R:A)=log2(3)+S(A)-S(B); I(R:A)+I(R:B)=2log2(3). Entropy is numerical, all algebra ranks are exact. The data list every orbit, information rank, commutant dimension and reference mutual information.

## Exact discrete logical coordinate control

Choose A={0,1,2,3,4,5,6,8,9,10,12}, B={7,11,13,14,15}. The complementary reduced density matrix is diagonal with 28 nonzero entries; 16 entries are 3/96 and 12 are 4/96. All three logical states have the same reduced state on B; all off-diagonal transition matrices vanish. For each complementary configuration b and each logical label i, the list of A configurations has identical length. All 288 A configurations are distinct. Matching ordered lists yields an explicit permutation U_A supported on A, with 96 disjoint 3-cycles and identity on all other A configurations. It maps each entire orbit state to the next, exactly. A phase operator Z_A assigns exp(2*pi*i*i/3) to each of these configurations (identity elsewhere). On the code U^3=Z^3=I and ZU=exp(2*pi*i/3) UZ. The operator is a chosen logical decoding, not derived from a physical spacetime translation.

The inserted discrete-circle control L=2I-U-U* has exact spectrum (0,3,3) and L^2=3L. This mimics the lowest three circle modes but does not predict the compactification radius or a KK tower. On a genuine continuum circle, eigenvalues are n^2/R^2 with infinitely many integers n. A finite three-dimensional code cannot establish this limit. The choice of cyclic ordering is not selected by V46.

## Falsification checks

All 384 signed geometric automorphisms act trivially on the three orbit codewords. They cannot provide a nontrivial extra translation on this code. Any sum of operators each supported on <=3 nodes has scalar compression; if it preserves the code it cannot split the logical energy levels at all. Leakage/virtual transitions are a different mechanism.

The historical diagnostic exchange T has W*T^2*W = [[16,8,8],[8,24,0],[8,0,24]] with spectrum 8,24,32. Its commutator with the chosen U has squared Frobenius norm 384. It does not select the discrete-circle model. The V48 phase metric has 24G=6I-A2, with spectrum 0(2),6(8),8(6), two disconnected parity components, and is not a derived spacetime Laplacian. The finite spectral dimension scans are included as negative controls; both vanish in the UV/IR endpoints of finite graphs. No compactification or continuum spectral dimension is inferred.

A physical extra-coordinate claim requires a refinement-compatible operator family derived from BQG constraints, physical inner product and relational dynamics, a growing commuting coordinate algebra, locality, a stable KK-like spectrum and physical transition amplitudes. For six additional dimensions one needs an appropriate six-dimensional geometry, not merely six logical directions or rank 14 phase metric. A comparison to AdS/CFT also requires an actual bulk/boundary map and geometry/entropy tests; neither is supplied here.

## Run

Python 3.10+; NumPy for the entropy and compact-coordinate diagnostics only. Run:

```
python access_exact.py
OPENBLAS_NUM_THREADS=1 python recoverable_algebra.py
OPENBLAS_NUM_THREADS=1 python compact_coordinate.py
```

## Related literature (context, not novelty claim)

- Almheiri, Dong, Harlow, *Bulk locality and quantum error correction in AdS/CFT*, https://arxiv.org/abs/1411.7041
- Pastawski, Yoshida, Harlow, Preskill, *Holographic quantum error-correcting codes: Toy models for the bulk/boundary correspondence*, https://arxiv.org/abs/1503.06237
- Historical BQG source: https://github.com/Shtenco/synergy_binary_quantum_theory/tree/research/bqg-v46-exact-kernel
