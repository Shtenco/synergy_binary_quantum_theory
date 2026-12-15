# BQG Reverse Core V2: exact induction, overlap, gluing, and one-row physical lift

## Scope and source

This package proves exact theorems for a defined K5 refinement model and tests its relation to archived BQG operators. It does not prove the complete original BQG Hamiltonian, HDA, physical metric, or Einstein limit. Source of the tensor: https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/five_tetrahedron_vertex_gate.py . Archived finite K5 Euclidean master result: https://github.com/Shtenco/synergy_binary_quantum_theory/blob/785363b61271/K5_ACTUAL_MASTER_PROJECTOR_RESULT_20261115.md . V48 kinematic intersection: https://github.com/Shtenco/synergy_binary_quantum_theory/blob/3ef24222d703/research/relational_ghost_geometry/v48/README.md . The physical meaning of the sorted local port matching is not derived. V12 operator intervals are supplied unchanged in the original ZIP.

## Exact inductive core

Let V be the normalized K5 1-to-4 map, V*V=I. On boundary Hilbert spaces H_n let I_n be the tensor product refinement isometry. For any initial finite-rank projection P_0 set P_{n+1}=I_n P_n I_n*. Then P_{n+1} I_n=I_n P_n. In the Hilbert inductive limit, these define a bounded orthogonal projection P_inf with rank rank(P_0): embedded images of P_n are the very same subspace at all levels. M_n=I-P_n has spectrum contained in {0,1}, and M_{n+1}=I-I_n I_n*+I_n M_n I_n*. Thus M_inf has an exact kernel and unit gap. These are induced constraints, NOT an identification with physical E-KKV-D. This construction does not require imposing simultaneous pure states on overlapping patches.

## Exact cross-branch comparison

Recompute V46 and the V48 three-dimensional invariant balanced orbit kernel (72 orbits, 24 supported parity-balanced orbits). For each of 16 partitions into disjoint open Q4 neighborhoods and one consecutive grouping, compute the full overlap in Q(sqrt(3),i) using fixed sorted local port ordering and the archived Y basis. All 34 comparisons have overlap rank 3 and intersection dimension 0. Exact positive-definite difference H-G certifies no shared state. Upper bounds on squared largest overlaps over all assignments: V46 < 131/25000, V48 < 241/100000. Full-rank overlap allows the unique polar isometry J=QW(W*QW)^(-1/2) from an orthonormal V48 basis W into the tree projector Q. This transports, rather than preserves unchanged, the V48 constraints. It can seed rank-three P_0 above.

The local forbidden-pattern compression V* C_star V in the Y basis equals [[1,sqrt(3)],[sqrt(3),3]]/14, spectrum {0,2/7}. Imposing the four partition stars leaves one line; every remaining star has nonzero forbidden probability, with maximum 9/98 in all 16 partitions. No common state with all sixteen unchanged star constraints. Independently, all 48 pairs of overlapping K5 rank-two parent stars have zero intersection (20 distinct relative port patterns); see exact Gram principal-minor certificates. A rank-one K5 pure patch cannot be imposed simultaneously with another overlapping pure patch either: product-projector norm <=1/2 for one or four shared ports and <=3/7 for two or three shared ports, by Schmidt bounds. Neither assertion is a global no-go for graph-changing BQG.

## Physical row: exact inverse lift

The archived V12 64x64 real B/i enclosure has an exact dyadic rational spectral lower bound >0.0179. Tensoring spectator identity excludes every nonzero undressed all-half Q4 state for that output row. Independently recheck interval A A* >= 0.09 I and norm of X0=-A^+B <0.415. For c=9/50, choose N an isometry onto ker A, dim 64, and X=X0+N(cI-X0*X0)^(1/2). Exactly AX=-B, X*X=cI. D=(I,X)/sqrt(1+c) is isometric on the entire all-half carrier with spectator identities. Thus D J embeds the rank-three reverse core into the exact selected E-KKV output kernel. Its anchor weight is 50/59 and positive volume >=0.5576584800646155 (rounded from archived rigorous lower bound). This uses original operator intervals and support convention, not changed coefficients. It does NOT preserve unchanged V48 star/exchange conditions. The interval matrix arithmetic recheck in dressed_core.py inherits the V12 binary64 rounding contract; the B inverse enclosure in star_gate.py uses integer dyadic arithmetic. No claim that this lift intertwines all refinement levels or other physical rows.

## Pachner amplitude check

For 6 ordered vertices, each 4-simplex is labelled by its omitted vertex, each tetrahedron by two omitted vertices. On each side of the 1-5, 2-4, 3-3 move, contract the shared tetrahedron intertwiner labels using the identity, all triangle spins fixed at 1/2, sorted ports. All internal intertwiner sums and normalized fidelities are exact rational numbers. Fidelities are 91809/91819, 91809/113288, 10201/14400, respectively. None are proportional, so no single scalar amplitude normalization repairs any move. This falsifies the naive fixed-spin, fixed-tensor, identity-glued triangulation-independent amplitude, not HDA or a physical spin-summed/refined model. Exact Pachner invariance of bare amplitudes is not imposed as a general requirement on interacting 4D gravity; the correct physical question concerns matching renormalized boundary observables and regulator consistency.

## Reproduction

Python 3.10+, numpy, scipy, sympy. Unzip the supplied original V12 ZIP into bqg_inputs/bqg_hidden_dimensions_v12_reproducible/ if not already extracted. Run in this order:

```
python bqg_reverse_joint_core.py
python bqg_reverse_star_gate.py
python bqg_reverse_parent_pairs.py
python bqg_reverse_pachner.py
python bqg_reverse_dressed_core.py
```

The previous reverse_core_results.json contains the exact tensor coefficients and previous rank-three check; bqg_reverse_core.py reproduces its original tensor. The five new scripts were executed successfully. Do not rerun reverse_core.py over the supplied previous results without also rerunning its old overlap verifier, since the latter appends the reference Gram used by joint_core.py. All new tests are for explicitly stated carriers. No GitHub changes.
