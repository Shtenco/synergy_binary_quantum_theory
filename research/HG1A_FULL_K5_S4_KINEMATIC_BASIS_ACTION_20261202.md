# HG-1A: Full K5 S4 Kinematic Basis Action

**Date:** 2026-12-02  
**Related PR:** #91  
**Status:** implementation added; numerical execution pending

## 1. Purpose

The graph automorphism group of K5 is S5. Fixing vertex 0 gives the subgroup S4 acting on vertices 1,2,3,4. A local four-valent intertwiner permutation matrix is not by itself the induced action on the full K5 Hilbert space: a graph automorphism also relabels all ten edges, transports all five vertex tensors, and converts representations whenever the canonical orientation of an edge reverses.

This gate implements the finite kinematic basis action for uniform edge-spin sectors. It is deliberately separate from the boundary stabilizer and raw-master covariance probes.

## 2. Full basis map

A sparse Peter-Weyl basis label is
\[
\alpha=(\{s_{uv}\}_{u<v},\{K_v\}_{v=0}^{4}).
\]
For \(p\in S_4\), extended by \(p(0)=0\), edge spins are relabelled by
\[
s'_{\{p(u),p(v)\}}=s_{\{u,v\}}.
\]

At every source vertex \(v\), the source local intertwiner tensor is the production-oriented tensor
\[
I_{v,K}=\operatorname{oriented\_intertwiner}
  (v,(s_{vw})_{w\in NEIG(v)},K).
\]
It is transported to \(p(v)\) by:
1. deriving the exact permutation from source neighbor order to target neighbor order;
2. transposing the four magnetic axes accordingly;
3. applying \(\epsilon_j\) on every leg whose canonical lower-to-higher edge orientation reverses;
4. projecting onto the target vertex's production-oriented intertwiner basis.

The resulting local matrix \(U_v(p)\) is computed by tensor inner products. The full graph action is the tensor product of the five local maps together with the edge-label relabelling.

## 3. Projective local phases and global group law

For half-integer edge spins, \(\epsilon_j^2=-I\). Consequently a local vertex action need not be an ordinary representation on its own: its composition can differ from the direct local action by a scalar phase. The physical graph basis action must be tested globally, not by incorrectly requiring every local factor to have phase +1.

For each ordered pair \(p_1,p_2\), the gate compares
\[
U_{p_2}(p_1v)U_{p_1}(v)
\quad\hbox{with}\quad
U_{p_2p_1}(v)
\]
at all five vertices. It verifies that each local discrepancy is scalar to tolerance and that the product of the five scalar phases is 1. It also checks unitarity of every local map and exact composition of the ten edge labels.

The default matrix of finite tests covers uniform doubled spins \(s_2=1,2,3,4\), including half-integer and integer sectors, plus a deterministic nonuniform integer-spin assignment on all ten edges. The nonuniform case tests actual edge-label transport rather than a uniform-spin special case. The test is finite and does not claim a theorem for all spin assignments.

## 4. Implementation

- \`scripts/bqg_k5_full_s4_basis_action_gate.py\` constructs the five local induced matrices for all 24 elements, checks local unitarity, projective scalar residuals, global phase cancellation, and edge relabelling composition in the uniform and nonuniform sectors.
- \`.github/workflows/bqg-k5-full-s4-basis-action.yml\` runs the finite spin matrix and uploads a JSON artifact.

The script's \`passed\` field refers only to these kinematic representation checks. It is not a Hamiltonian or physical constraint pass.

## 5. What this does not prove

Even a successful result does not establish:
- covariance of \(T\), \(H_{E,v}\), \(H_E\), or the actual master operator;
- covariance between all graph-changing source and target sectors;
- preservation of the physical constraint kernel or rigging-map inner product;
- that the fixed-boundary D8 stabilizer is a physical symmetry;
- continuum or refinement-limit closure.

The next operator-level test must transform both the source and target basis states of every primitive graph-changing sequence, including the volume insertion, path-holonomy Clebsch-Gordan maps, adjoint reversal, orientation conversion, and cutoff boundary. It must compare the actual production \(T\)-sequence with its graph-relabeled counterpart rather than infer operator covariance from basis covariance.

**HG-1A remains OPEN until the workflow artifact is inspected and broader nonuniform spin sectors are covered.**
