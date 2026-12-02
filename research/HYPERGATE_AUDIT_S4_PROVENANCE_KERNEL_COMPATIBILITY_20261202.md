# Hypergate Audit: S4 Provenance, Physical Kernel, and Multiplicity RG

**Audit date:** 2026-12-02  
**Base:** `main` (branch created from the current `main` ref)  
**Status:** research note; no physical closure claimed  
**Scope:** read-only audit of existing theory, scripts, and finite diagnostic results

## Executive summary

This audit identifies two integration-level obstructions that must be resolved before the finite multiplicity-channel results can be interpreted as a physical renormalization trajectory:

1. **Symmetry provenance:** the current multiplicity master diagnostic constructs a boundary-conditioned local operator and then applies an (S_4) group twirl. The twirl proves invariance of the averaged operator, but does not prove that the averaged operator is the physical BQG operator.
2. **Kernel/channel compatibility:** the lowest eigenchannel of a finite multiplicity matrix is not automatically the zero-mode sector of the full master constraint. The existing channel-selection theorem establishes a spectral selection statement under its assumptions; it does not establish that the selected positive-eigenvalue channel is physically preferred or preserves the global constraint kernel.

These are proposed integration-level hypergates, not claims that the underlying finite representation-theory theorems are false.

No source files, gate registries, or CI workflows were modified on `main`. This note is published on a separate research branch.

## 1. Existing mathematical results versus physical integration

The repository already contains mathematical gates/theorems for:

- (S_4) logical multiplicity;
- isolated multiplicity-channel selection;
- selected-channel intertwiners;
- two-sided habitat refinement residuals;
- scale-free refinement residuals;
- microscopic bilinear refinement.

These should not be duplicated under new names. Their finite-dimensional statements remain distinct from the missing BQG-specific constructions:

- actual full-graph symmetry action, including environment and boundary data;
- actual physical master operator and its kernel;
- actual inter-scale embeddings and graph-changing constraint maps;
- limiting/refinement-compatible physical projectors.

The relevant finite tests must be interpreted according to what they instantiate. Random-matrix tests validate algebraic lemmas and numerical implementations of those lemmas; they do not validate the corresponding BQG operators unless the BQG data are actually supplied.

## 2. Multiplicity theorem and finite scan

For the four-valent equal-spin SU(2)-singlet space
[
\mathcal H_j^{\mathrm{sing}}=\operatorname{Inv}_{SU(2)}(V_j^{\otimes4}),
]
the repository's character-theoretic result gives
[
m_{[2,2]}(j)=\left\lceil\frac{2j}{3}\right\rceil.
]

Consequently, the ([2,2]) multiplicity is one for (j=1/2,1,3/2), two for (j=2,5/2,3), and three for (j=7/2,4). Symmetry alone therefore ceases to select a unique copy from (j=2) onward.

The existing serial local scan reports the following finite spectra for its boundary-conditioned, (S_4)-twirled Euclidean diagnostic:

| (j) | multiplicity | eigenvalues of (A_j) | lowest gap |
|---:|---:|---|---:|
| 2 | 2 | 5.06768098, 5.80771308 | 0.74003209 |
| 2.5 | 2 | 5.76920, 22.49902 | 16.72982 |
| 3 | 2 | 9.00122, 10.26468 | 1.26346 |
| 3.5 | 3 | 7.14084, 9.45967, 36.38127 | 2.31883 |
| 4 | 3 | 7.81934, 14.04043, 16.14027 | 6.22109 |

These are finite local diagnostic values, not a continuum limit, not a global Lorentzian spectrum, and not a proof of physical channel selection. The gaps are non-monotone; the table alone provides no asymptotic stability claim.

For (j=2), the existing result also reports
[
\|[M_{22}^{tw},V_{22}]\|\simeq0.4376577462,
\qquad
\operatorname{Tr}(P_{\mathrm{master}}P_{\mathrm{volume}})\simeq0.08916.
]
Thus the lowest master-channel direction and the volume-selected direction are not interchangeable in this finite diagnostic.

## 3. HG-1 — symmetry provenance and full-system covariance

### Problem

The local diagnostic follows the pattern
[
C_0=H^{sine}_{E,0},\qquad M_0=C_0^\dagger C_0,
]
with the surrounding nodes fixed in a chosen boundary sector, then forms
[
M_0^{tw}=\frac1{24}\sum_{p\in S_4}U_0(p)^\dagger M_0U_0(p).
]

The reported local commutator changes from approximately (1.3042516) before twirling to approximately (5.88\times10^{-15}) after twirling. This verifies invariance of the twirled finite matrix to numerical precision. It does **not** establish covariance of the full physical operator.

### Required distinction

A legitimate full-system symmetry test must define the action on all transformed data:
- the node intertwiner space;
- incident edge and neighboring-node data;
- the graph labels/orientations, if transformed;
- boundary state and boundary frame;
- the complete constraint operator and its domain.

If (U_{full}(p)) is the actual full-system representation, test
[
U_{full}(p)^\dagger M_{full}(b)U_{full}(p)
\stackrel{?}{=}M_{full}(p\cdot b)
]
for transformed boundary/environment data (p\cdot b). Invariance at fixed (b) is a stronger and different claim:
[
U_{full}(p)^\dagger M_{full}(b)U_{full}(p)=M_{full}(b).
]

Only after the physical status of the permutation is derived may one decide whether to:
- demand fixed-boundary invariance;
- compare covariantly transformed boundary sectors;
- or average over a physically justified invariant ensemble.

A group twirl is not, by itself, evidence that the unaveraged operator was unphysical or that the averaged operator is the physical one.

### Acceptance criteria

HG-1 passes only when the repository contains:
1. an explicit full-system (S_4) action with domain/codomain conventions;
2. a derivation that the action is a physical symmetry or a gauge redundancy (not merely a local basis permutation);
3. a covariance/invariance identity for the complete operator, including boundary transformation;
4. numerical or exact tests comparing raw, transformed, and twirled full-system operators;
5. a proof or controlled test that physical kernels and selected sectors are preserved by the justified operation.

**Current status: OPEN.** Existing local twirl tests do not meet these criteria.

### New finite implementation: full K5 kinematic action

The branch now contains \`scripts/bqg_k5_full_s4_basis_action_gate.py\`. Unlike the earlier local node-0 permutation test, it relabels all ten K5 edge-spin labels, transports all five oriented intertwiner tensors, and applies the canonical edge-duality map \(\epsilon_j\) on every orientation reversal. It checks local unitarity and tests all 24×24 ordered group products in uniform doubled-spin sectors \(s_2=1,2,3,4\), plus one deterministic nonuniform integer-spin assignment across all ten edges.

For half-integer spins, a local vertex factor may be projective because \(\epsilon_j^2=-I\). The gate therefore checks that each local composition defect is a scalar phase and that the product of those phases over all five vertices is exactly one. Requiring each local phase to be +1 would be an incorrect test of the full graph action.

The companion workflow is \`.github/workflows/bqg-k5-full-s4-basis-action.yml\`. Its execution artifact has not yet been verified. This is a kinematic basis-action gate only; it does not yet test the graph-changing constraint or master operator. HG-1A remains OPEN.

### One-column operator covariance probe

A second implementation, `scripts/bqg_k5_full_s4_sine_operator_covariance_probe.py`, now tests the actual production `safe_H_sine` action on one finite K5 column. For each of the 24 automorphisms fixing node 0, it compares the fully transported output with the constraint applied to the fully transported input. The reference column has all ten links at j=1/2, all five K labels zero, and link cutoff Jmax=3/2. The workflow is `.github/workflows/bqg-k5-full-s4-sine-operator-covariance.yml`.

This is a finite single-column falsifier/control, not a full matrix identity. A failure is a concrete finite-regulator obstruction; a pass would not establish all-sector covariance, covariance of every primitive term, master-kernel preservation, or physical symmetry. The workflow artifact has not been verified and no numerical result is claimed. HG-1A/1B remain OPEN.

## 4. HG-6 — physical-kernel / selected-channel compatibility

The physical kernel of a positive master operator is defined by
[
P_{phys}=\mathbf1_{\{0\}}(M_{full}).
]

The finite multiplicity matrix (A_j), by contrast, is used to select a low eigenchannel in a symmetry multiplicity space. A strictly positive lowest eigenvalue of (A_j) does not imply that the full physical kernel is empty; the local diagnostic is not the full global master operator. It does, however, show that “lowest multiplicity eigenchannel” and “physical zero-mode channel” must not be identified without a separate theorem.

### Required compatibility statement

Let (\Pi_j) denote the projector onto the selected multiplicity channel and (P_j) the physical projector induced by the full constraint at scale (j). The physical refinement construction must specify and prove an appropriate relation, for example
[
\Pi_j P_j=P_j\Pi_j
]
together with kernel preservation under the actual refinement embedding (\iota_j), or a weaker precisely stated relation if exact commutation is not expected.

A viable result must explain:
- whether the selected channel contains all physical zero modes or only a controlled subspace;
- whether refinement maps physical kernel states into physical kernel states;
- whether the channel is selected by a derived physical principle rather than by “take the lowest eigenvalue” alone;
- whether this conclusion survives replacing the local Euclidean diagnostic by the complete constraint and, ultimately, the Lorentzian construction.

### Acceptance criteria

HG-6 passes only with actual BQG full-constraint data, a kernel/projector construction with certified tolerances or exact arithmetic, and an inter-scale kernel-preservation test. A positive local eigenvalue table is not a substitute.

**Current status: OPEN.**

## 5. Existing gates that should be reused, not duplicated

The following topics already have theorem/test scaffolding and should remain the canonical gates:

| Existing topic | Missing BQG-level evidence |
|---|---|
| Multiplicity-channel selection | actual inter-scale spectral projectors, gap and perturbation bounds |
| Selected-channel intertwiner | actual selected channels at higher multiplicity and actual BQG embeddings |
| Two-sided habitat refinement | actual graph-changing operators and physical domains/codomains |
| Scale-free residual | actual BQG residual function and certified infimum, not only a finite logarithmic grid |
| Bilinear ancilla refinement | dynamical ancilla preparation, Gauss compatibility, leakage and sequential refinement |

Do not relabel finite random-matrix regression as a BQG physical pass.

## 6. Recommended execution order

1. **HG-1:** derive and implement full-system symmetry provenance/covariance.
2. **HG-6:** define the full physical kernel and test compatibility with the selected multiplicity channel.
3. Reuse the existing channel-selection gate for actual inter-scale projectors and compute
   [
   \eta_j=\frac{\|A_{j+1}-\mathcal T_j(A_j)\|}{\gamma_j}
   ]
   only after the transport map (\mathcal T_j) is mathematically specified.
4. Instantiate the existing two-sided habitat gate with real BQG graph-changing maps.
5. Instantiate the existing scale-free residual with actual BQG operators and certified minimization.
6. Integrate the bilinear ancilla construction into a sequential physical refinement history.

## 7. Reproducibility and scope ledger

This document records the audited source-level results and their stated scope. It does not claim that new numerical experiments were run during publication. The finite numerical values above are transcribed from the repository's existing multiplicity result and associated gate work.

No changes are made to:
- `main`;
- `theory_gates.json`;
- `physicalization_gates.json`;
- depth-6 branches or artifacts.

No CI pass, theorem closure, physical validation, or merge is claimed by this note.

## References within this repository

- `BQG_S4_LOGICAL_MULTIPLICITY_THEOREM.md`
- `BQG_J2_CONSTRAINT_MASTER_MULTIPLICITY.md`
- `scripts/bqg_j2_constraint_master_multiplicity_gate.py`
- `scripts/bqg_serial_multiplicity_master_scan.py`
- `scripts/bqg_multiplicity_channel_selection_gate.py`
- `scripts/bqg_canonical_selected_channel_intertwiner_gate.py`
- `scripts/bqg_two_sided_habitat_refinement_gate.py`
- `scripts/bqg_scale_free_refinement_residual_gate.py`
- `BQG_MICROSCOPIC_BILINEAR_REFINEMENT_THEOREM.md`
