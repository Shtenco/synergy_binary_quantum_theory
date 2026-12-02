# Full K5 Automorphism Lift: HG-1 Follow-up

**Date:** 2026-12-02  
**Status:** exact graph-theoretic identification; operator-level covariance remains OPEN  
**Related:** PR #91, `HYPERGATE_AUDIT_S4_PROVENANCE_KERNEL_COMPATIBILITY_20261202.md`

## 1. Exact graph-theoretic fact

The graph used by the Peter-Weyl implementation is the complete graph
[
K_5=(V,E),qquad V=\{0,1,2,3,4\},quad
E=\{\{u,v\}:0\le u<v\le4\}.
]

Its automorphism group is
[
\operatorname{Aut}(K_5)\cong S_5.
]
The subgroup fixing vertex (0) is
[
\operatorname{Stab}_{S_5}(0)\cong S_4,
]
acting by permuting vertices (1,2,3,4). Thus the local four-leg (S_4) is naturally the vertex stabilizer of the full K5 graph. It is not merely an arbitrary permutation group introduced at the node.

This identifies the correct candidate global action for the local symmetry in the multiplicity scan.

## 2. Why the existing local twirl is not yet that global action

The current local multiplicity calculation uses
[
M_0=C_0^\dagger C_0,qquad C_0=H^{sine}_{E,0},
]
with all ten edge spins set equal and neighboring nodes (1,2,3,4) fixed at recoupling label (K=0). It then conjugates the node-0 recoupling matrix by the local four-leg representation and averages over all 24 permutations.

The existing implementation explicitly computes the local representation by
[
(U_0(p))_{K'K}
=\langle \iota_{K'},\operatorname{permuteAxes}_p(\iota_K)\rangle.
]
This is a valid representation on the isolated four-valent intertwiner space. It is not, by itself, the induced action on the full K5 spin-network basis.

For a graph automorphism (g\in\operatorname{Stab}(0)), every edge and every vertex is relabeled:
[
\{u,v\}\mapsto\{g(u),g(v)\}.
]
The local leg permutation at **each** vertex (v) is induced by the map on its neighbor list, not just the permutation at vertex 0. Since the implementation stores edges in canonical order (u<v), orientation reversals also require the corresponding SU(2) duality map. The current code makes this convention explicit through:
- `EDGES = combinations(VERT, 2)`;
- `NEIG[v]` and `LEGIDX[(v,w)]`;
- `epsilon_j(s)`;
- `oriented_intertwiner(v,...)`;
- `hit_mats(...)` and `apply_hit_branch(...)`.

A full graph action must respect all of these conventions.

## 3. Boundary stabilizer obstruction

The local master diagnostic does not use an unconstrained full K5 state space with a symmetry-invariant environment. It fixes the four neighboring node recoupling labels to (K=0).

Under a nontrivial element of (operatorname{Stab}(0)), the four neighboring vertices are permuted and the four legs at each such vertex are also permuted. Therefore the boundary/environment vector must transform by the induced local intertwiner representation at those vertices. It is not valid to assume that the tensor product of four fixed (K=0) labels is invariant.

The correct boundary stabilizer is
[
G_b=\{g\in\operatorname{Stab}(0):U_{env}(g)|b\rangle
=e^{i\theta_g}|b\rangle\}.
]
Until (G_b) is computed, the full (S_4) twirl at fixed boundary data is not justified as a physical symmetry average.

In particular, the following three operations must not be conflated:

1. **Local basis conjugation:** (U_0(p)^\dagger M_0(b)U_0(p)), with the environment frozen.
2. **Covariant full-graph transformation:** (U_{full}(g)^\dagger M_0(b)U_{full}(g)), compared with (M_0(g\cdot b)).
3. **Boundary-sector averaging:** averaging over an orbit or an invariant ensemble of boundary data, only if that averaging has a physical justification.

The equality of (1) and (2) has not been established.


## 3A. Exact local witness: the (K=0) pair-pair state is not fully permutation invariant

At equal spin (j), the normalized (K=0) four-valent intertwiner in the chosen pair-coupling scheme is the product of singlets on pairs ((1,2)) and ((3,4)):
[
|b_{12|34}\rangle=|S_{12}\rangle\otimes|S_{34}\rangle,
\qquad
|S_{ab}\rangle=\frac1{\sqrt{2j+1}}\sum_{m=-j}^{j}
(-1)^{j-m}|j,m\rangle_a|j,-m\rangle_b.
]
A permutation exchanging the second and third legs maps this pairing to the crossed pairing ( |b_{13|24}\rangle). Direct contraction of the four normalized singlet tensors gives
[
\left|\langle b_{12|34}|b_{13|24}\rangle\right|
=\frac1{2j+1}.
]
For the multiplicity scan at (j=2), this overlap is (1/5), strictly less than one. Therefore the (K=0) vector is not an eigenvector (up to phase) of this leg transposition. This is an exact local representation-theoretic obstruction to treating a fixed pair-coupled (K=0) boundary tensor as invariant under arbitrary permutations of its four legs.

This witness does not by itself compute the stabilizer of the **entire** four-node environment under the induced K5 action: the vertex permutation also moves the four neighboring vertices and their local leg orderings. The full boundary stabilizer still has to be calculated from the induced global representation. It does establish that invariance cannot be inferred merely from the fact that all four neighboring labels are written as (K=0).


## 3B. Exhaustive finite K5 recoupling-pattern stabilizer at j=2

A dedicated diagnostic was added at
`scripts/bqg_k5_k0_boundary_stabilizer_gate.py`. It enumerates all 24 permutations in the vertex stabilizer of node 0. For each graph permutation, it derives the induced leg-axis permutation independently at each of the four leaf vertices from the code's canonical neighbor ordering. It then transforms the normalized `K=0` pair-pair tensor at each leaf and computes the overlap of the product environment pattern. The script has two passes: an orientation-free axis relabeling and an orientation-aware pass that applies the repository's `epsilon_j` duality matrix whenever a canonical edge orientation flips, matching the convention in `oriented_intertwiner`.

For doubled spin `s2=4`, i.e. `j=2`, both passes give the same finite stabilizer:

- elements tested: 24;
- recoupling-pattern stabilizer order: 2;
- stabilizer: identity and the transposition ((3\;4));
- distinct absolute product-environment overlaps in both passes: `0.0016`, `0.008`, `0.04`, `0.2`, `1.0`.

The unit-overlap elements are precisely the two listed stabilizer elements. Since the induced action factorizes over the four local recoupling tensors, unit absolute product overlap is the condition that the product boundary pattern is preserved up to phase in the recoupling-label model with the stated local orientation conversion.

### Interpretation boundary

This is stronger than checking only one local leg permutation: all four leaf-node leg permutations are induced from the same graph automorphism and checked simultaneously. It also checks the local edge-orientation conversion using `epsilon_j` as defined by the repository's oriented-intertwiner convention. It is still not the full spin-network boundary stabilizer: global edge-contraction phases and the complete contracted spin-network state have not been independently reconstructed. It also does not test the Hamiltonian or master operator.

Therefore the correct current statement is:

> The fixed `K=0` **recoupling-pattern** at the four leaf vertices has a two-element stabilizer under the induced `S4` relabeling action, and this result is unchanged when the local `epsilon_j` orientation conversions are included. The full physical boundary stabilizer and operator covariance remain OPEN.

This finite result narrows the next implementation step: incorporate the actual orientation convention and verify that the induced action is a unitary representation of the 24-element graph stabilizer before promoting the order-two subgroup to a physical boundary symmetry.


## 3C. Correction: contract the leaf environment before claiming a boundary stabilizer

A methodological correction is required. The earlier script
`bqg_k5_k0_boundary_stabilizer_gate.py` multiplied four local overlap
magnitudes. That quantity is a **product-local diagnostic**, not the overlap
of the full boundary environment: the four leaf tensors share six internal
K4 edges, so their magnetic indices are contracted and are not independent.
The earlier two-element result must not be described as the physical or
contracted boundary stabilizer.

A second implementation was added:
`scripts/bqg_k5_contracted_boundary_stabilizer_gate.py`.

It constructs the four oriented K=0 tensors at vertices 1..4, contracts all
six internal edges of the induced K4, and leaves the four edges (0,v) open.
This gives a rank-four boundary tensor
[
B_{m_1m_2m_3m_4}
=sum_{\text{six internal magnetic indices}}
T^{(1)}T^{(2)}T^{(3)}T^{(4)}.
]
The local tensors use the same Clebsch-Gordan K=0 pair-pair convention and
the same `epsilon_j` orientation rule as
`k5_peter_weyl_safe_hda_column.py`.

For doubled spin (s_2=4), i.e. (j=2), an independent numerical
reproduction of the contracted construction gives:

- all 24 elements of the vertex stabilizer S4 were evaluated;
- the normalized contracted boundary tensor has norm (0.04);
- the contracted-boundary stabilizer has order **8**, not 2;
- the eight elements are the subgroup preserving the two-pair partition
  ({{1,2},{3,4}}), including exchange of the two pairs;
- the remaining 16 permutations have normalized overlap magnitude (1/5=0.2);
- the transported contracted tensor equals the corresponding permutation
  of the four open axes, with maximum covariance residual 0 in the independent
  floating-point reproduction;
- the induced local action satisfies the S4 composition law at integer
  (j=2), with maximum residual 0 in that reproduction.

The previous order-two result therefore arose from multiplying local overlap
magnitudes before accounting for the shared internal contractions. It is
superseded as a statement about the boundary environment. It remains only a
local-product statistic.

### Corrected interpretation

The fixed four-leaf K=0 environment, after contraction over the six internal
K4 edges and with the four node-0 edges left open, has an eight-element
stabilizer in this finite (j=2) model. This is a genuine contracted
boundary-tensor result in the stated basis and orientation convention.

It is **not** yet a physical symmetry theorem: no Hamiltonian/master-operator
covariance, dynamical boundary state, physical inner product, or physical
kernel has been tested. The numerical reproduction was performed independently
of the GitHub-hosted script; CI execution of the new script remains pending.

## 4. Required induced action on the K5 basis

A global basis label in the current sparse-state implementation has the form
[
\alpha=(\{s_{uv}\}_{u<v},\{K_v\}_{v\in V}).
]

For each (g\in S_5), construct (U_{full}(g)) by:

1. Relabeling every edge spin (s_{uv}\mapsto s_{g^{-1}u,g^{-1}v}).
2. At each vertex (v), deriving the permutation from the stored neighbor order `NEIG[v]` to the stored neighbor order `NEIG[g(v)]`.
3. Applying the corresponding four-leg intertwiner transformation matrix at every vertex.
4. Applying `epsilon_j(s)` or its adjoint whenever the canonical edge orientation is reversed.
5. Including any phase required by the chosen intertwiner and edge-orientation conventions.
6. Verifying unitarity and the group law (U_{full}(g_1g_2)=U_{full}(g_1)U_{full}(g_2)) on every tested fixed-spin sector.

The action should be built first on exact finite-spin sectors, where all representation matrices can be checked independently.

## 5. Operator covariance tests

For the local constraint at vertex (v), the correct covariance relation is
[
U_{full}(g)^\dagger H_{E,v}U_{full}(g)
\stackrel{?}{=}H_{E,g^{-1}(v)}
]
(up to the explicitly derived convention for active versus passive relabeling). The test must compare matrix elements on the same full finite K5 domain and must transform the boundary state as well.

For the complete constraint family, verify the transformed sum and its master:
[
H_E=\sum_{v\in V}H_{E,v},qquad
U_{full}(g)^\dagger H_EU_{full}(g)
\stackrel{?}{=}H_E,
]
[
M_{full}=H_E^\dagger H_E,qquad
U_{full}(g)^\dagger M_{full}U_{full}(g)
\stackrel{?}{=}M_{full}.
]

If the actual master is a sum of local squares or contains cross terms, use that exact implementation instead; do not replace it with (H_E^\dagger H_E) by assumption.

The boundary-conditioned local block should be tested separately:
[
M_0(b)=B_b^\dagger M_{full,0}B_b,
]
and covariance should be checked against the transformed boundary (g\cdot b), not presumed at fixed (b).

## 6. New implementation gates proposed

### HG-1A — FULL-K5-AUTOMORPHISM-REPRESENTATION

Pass criteria:
- all 24 stabilizer elements are generated from graph relabelings;
- each induced (U_{full}(g)) is unitary to a declared tolerance;
- group multiplication table is satisfied;
- edge orientation and vertex leg-order conventions are tested;
- the result is independent of arbitrary basis-phase conventions.

**Status: OPEN.** The graph-theoretic group identification is exact; the induced representation is not yet implemented by this audit.

### HG-1B — BOUNDARY-STABILIZER-AND-COVARIANCE

Pass criteria:
- compute (G_b) for the actual fixed boundary/environment vector;
- test local and full operator covariance under (G_b);
- compare transformed boundary blocks (M_0(g\cdot b));
- establish whether full (S_4) twirling is physical, whether only a subgroup is allowed, or whether a boundary-orbit average is required;
- demonstrate preservation of the relevant physical kernel/projector.

**Status: OPEN.** The fixed-(K=0) environment has not been shown invariant under the full vertex stabilizer.

## 7. Immediate conclusions

1. The correct candidate symmetry is known: (S_4=\operatorname{Stab}_{S_5}(0)\subset\operatorname{Aut}(K_5)).
2. The existing node-0 permutation matrices are only local intertwiner-space matrices, not a full graph representation.
3. The environment at nodes (1,dots,4) is fixed in a particular recoupling basis; its stabilizer must be calculated rather than assumed.
4. The exact twirl proves that the **twirled local matrix** is (S_4)-invariant. It does not prove that the full physical K5 master is (S_4)-invariant at the fixed boundary.
5. HG-1 should be split into a graph-representation gate (HG-1A) and a boundary/covariance gate (HG-1B), then HG-6 kernel compatibility should be evaluated using the physically justified operator and symmetry sector.

No numerical run, operator covariance pass, or physical validation is claimed in this document.
