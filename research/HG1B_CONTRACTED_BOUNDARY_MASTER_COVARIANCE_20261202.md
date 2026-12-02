# HG-1B: Contracted Boundary Stabilizer versus the Local Master Operator

**Date:** 2026-12-02  
**Branch:** `research/hypergates-s4-provenance-20261202`  
**Status:** finite diagnostic added; numerical execution pending  
**Related PR:** #91

## 1. Question

The contracted K5 boundary calculation fixes the four leaf vertices in the pair-pair \(K=0\) intertwiner and contracts the six internal edges of the leaf subgraph \(K_4\). For doubled spin \(s_2=4\) (\(j=2\)), the resulting open rank-four boundary tensor has an eight-element stabilizer in the vertex stabilizer \(S_4\cong\operatorname{Aut}(K_5)_0\).

The next question is whether this *contracted-boundary stabilizer* also preserves the actual finite node-0 Euclidean constraint quadratic form. This is stronger than checking only the boundary tensor, but weaker than proving covariance of the full graph-changing operator.

## 2. Operator being tested

Use the repository's safe sine-ordered local constraint
\[
C_0=H^{\mathrm{sine}}_{E,0},
\qquad
H^{\mathrm{sine}}_{E,0}
=\sum_{\text{oriented specs}}\frac{\mathrm{sign}}{2i}(T-T^\dagger),
\]
with the same zero-aware volume convention as the existing \(j=2\) multiplicity gate.

For the five node-0 singlet basis states \(K_2\in\{0,2,4,6,8\}\), construct the five actual constraint images \(C_0|K_2\rangle\) with the four leaf nodes fixed to \(K=0\). Form the raw Gram matrix
\[
M_{ab}=\langle C_0 K_a,C_0 K_b\rangle_{\mathcal H_{\mathrm{out}}}
       =\langle K_a,C_0^\dagger C_0 K_b\rangle_{\mathcal H_{\mathrm{in}}}.
\]
No \(S_4\) twirl is applied to \(M\).

For each permutation \(p\in S_4\), let \(U_0(p)\) be the induced representation on the four-valent node-0 singlet basis. The finite fixed-boundary test is
\[
\delta(p)=
\frac{\|U_0(p)^\dagger M U_0(p)-M\|_2}{\|M\|_2}.
\]

The gate reports all 24 values, the maximum over the eight-element contracted-boundary stabilizer, and the maximum over its 16-element complement. It separately checks unitarity of the node-0 representation matrices and positive semidefiniteness of the raw Gram matrix.

## 3. Reproducible implementation

- `scripts/bqg_k5_contracted_boundary_stabilizer_gate.py`: constructs the fully contracted leaf environment and its stabilizer.
- `scripts/bqg_k5_boundary_stabilizer_master_covariance_gate.py`: constructs the actual \(j=2\) constraint Gram matrix and tests its covariance under the boundary stabilizer.
- `.github/workflows/bqg-k5-boundary-master-covariance.yml`: installs the numerical dependencies, runs the gate, and uploads the JSON result.

The gate is deliberately diagnostic: a failure of \(\delta(p)\) for a boundary-stabilizer element is retained as a numerical obstruction and does not cause the workflow to discard its result. Structural failures (wrong stabilizer, malformed group action, or non-unitary basis action) do fail the run.

## 4. Interpretation limits

Even if all eight stabilizer elements satisfy \(\delta(p)\ll1\), this establishes only invariance of this finite, boundary-conditioned quadratic form. It does **not** establish:

1. covariance of each graph-changing \(T\)-term or of \(C_0\) as an operator between the full source and target graph sectors;
2. covariance of the complete K5 master operator with all five vertices dynamical;
3. that the permutations are physical symmetries rather than relabellings or gauge redundancies;
4. invariance of the Lorentzian constraint, physical inner product, or physical kernel;
5. any continuum or refinement-limit statement.

The required next step after this diagnostic is an explicit source/target action on the complete graph-changing Hilbert sectors, including edge relabelling, local leg order, orientation duality maps, and all boundary/environment data. Only then can one test the operator intertwining identity
\[
U_{\mathrm{target}}(p)\,C_0(b)
\stackrel{?}{=}
C_{p\cdot 0}(p\cdot b)\,U_{\mathrm{source}}(p)
\]
with correctly specified domains and codomains.

## 5. Current gate status

**HG-1 remains OPEN.** The contracted stabilizer is now identified for the stated finite boundary tensor. The new raw-master covariance calculation has been committed as an executable diagnostic, but its GitHub Actions result must be inspected before any numerical conclusion is recorded. No physical symmetry, full operator covariance, physical-kernel compatibility, theorem closure, or merge is claimed.
