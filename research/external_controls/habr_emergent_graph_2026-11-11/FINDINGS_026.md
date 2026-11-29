# Findings 026 — commutants, graph symmetries, and what they can select

Date: 2026-11-30  
Scope: compute exact commutant dimensions for the K=6, 10-vertex circulant control model and identify the limits of symmetry-based state selection.

## Executive result

The K=6 graph has a large symmetry commutant. For the scalar adjacency A_6 of the 10-cycle with offsets ±1, ±2, ±3, its distinct eigenvalue multiplicities are 1, 1, 2, 2, 2, 2. Therefore
\[
\dim_\mathbb C\{X:XA_6=A_6X\}=1^2+1^2+4(2^2)=18.
\]
For two-component spinors, A_6⊗I_2 has doubled multiplicities and commutant dimension 72.

For the oriented cyclic shift S, the ten spatial eigenvalues are distinct. Hence the commutant of S is the ten-dimensional algebra of circulant matrices. For S⊗I_2, the commutant has dimension 40: a 2×2 matrix of circulant blocks. Adding spin observables can reduce this commutant, but translation symmetry still leaves the ten Fourier modes distinct and does not itself select one of them.

The scalar graph Laplacian L=6I−A_6 has a one-dimensional kernel because the graph is connected. Thus, **if** the physical state is scalar-valued and the model independently establishes Lψ=0 as a conserved physical constraint, it selects one ray. The article does not establish that constraint as part of TSCO. For two-component spinors the same graph constraint leaves C², not one ray.

## 1. Exact scalar graph spectrum

Let V=Z_10 and let A_6 connect offsets ±1, ±2, ±3. The Fourier vectors
\[
f_k(v)=\exp(2\pi i kv/10),\quad k=0,\ldots,9
\]
diagonalize every circulant operator. The adjacency eigenvalues are
\[
a_k=2\cos(2\pi k/10)+2\cos(4\pi k/10)+2\cos(6\pi k/10).
\]
The distinct values and multiplicities are:
- 6, multiplicity 1 (k=0);
- −2, multiplicity 1 (k=5);
- (1+√5)/2, multiplicity 2 (k=1,9);
- (1−√5)/2, multiplicity 2 (k=2,8);
- (−3+√5)/2, multiplicity 2 (k=4,6);
- (−3−√5)/2, multiplicity 2 (k=3,7).

For a diagonalizable normal matrix with eigenspace multiplicities m_j, its full complex commutant has dimension Σm_j². This gives 18 for A_6.

## 2. Shift versus undirected adjacency

The one-step cyclic shift S has eigenvalues exp(2πik/10), all distinct. Its commutant is exactly the set of polynomials in S, equivalently the circulant matrices, dimension 10.

A_6 is a polynomial in S and S^{-1}, so [S,A_6]=0. The shift therefore resolves the ±k degeneracies of the undirected adjacency, but it does not select a particular Fourier mode. Every Fourier vector is an eigenvector of S and hence a projective fixed point of its induced projective dynamics.

For two-component spinors:
- A_6⊗I_2 has eigenspace multiplicities 2, 2, 4, 4, 4, 4 and commutant dimension 72;
- S⊗I_2 has ten spatial eigenvalues, each with spin multiplicity 2, and commutant dimension 10×2²=40.

## 3. Adding conserved spin observables

If the update is S⊗I_2, then every internal 2×2 matrix commutes with its spin identity factor. The commutant consists of ten independent 2×2 spin matrices, one for each Fourier mode.

Intersecting with the commutant of I_10⊗σ_z leaves diagonal spin matrices in each Fourier mode: dimension 20. Intersecting with both I_10⊗σ_z and I_10⊗σ_x leaves scalar spin matrices in each Fourier mode: dimension 10.

This reduction demonstrates that independent conserved observables can remove internal degeneracy. It does **not** select one spatial Fourier mode: the remaining commutant still has one scalar degree of freedom per mode. To select k=0 one needs a physically justified graph constraint such as Lψ=0, and to select one spin ray one needs a physically justified internal constraint. Both must commute with every part of the complete update.

## 4. Scalar versus spinor state-space ambiguity

This distinction is important for interpreting the article. Its notation Ψ_v does not, in the displayed TSCO formula alone, fully specify whether Ψ_v is scalar, spinor, or a larger internal vector.

- Scalar case: ker L is one-dimensional on a connected graph. A justified Lψ=0 constraint would select the constant ray.
- Two-component case: ker(L⊗I_2)≅C². A further internal selection is necessary.
- d-component case: ker(L⊗I_d)≅C^d. Graph harmonicity leaves all d internal components free.

The one-dimensional scalar kernel is a mathematically valid conditional route, but the premise Lψ=0 must be derived from the physical TSCO action or imposed by a justified physical constraint. It cannot be inferred merely from connectedness of the graph.

## 5. What happens when nonlocal and memory terms are added

A translation-invariant nonlocal operator on Z_10 is circulant and commutes with S. Any scalar convolution kernel on the graph therefore preserves the Fourier decomposition and does not choose one mode. A translation-invariant temporal-memory term acting identically at each vertex also preserves spatial translations.

If the nonlocal weights depend on vertex pairs without translation symmetry, or if the memory kernel couples vertices asymmetrically, the commutant may shrink. But a smaller commutant does not automatically imply a unique physical state. One must:
1. specify the actual operator, not only its schematic form;
2. compute its invariant subspaces and eigenvalue multiplicities;
3. identify a physical conserved quantity or admissibility rule selecting one sector;
4. prove the selection survives the nonlinear meta term.

A generic perturbation may split degeneracies, but it does not canonically designate which eigenvector is physical. Spectral nondegeneracy is not a state-selection principle.

## 6. Nonlinear meta term

For a differentiable meta functional M, phase invariance M(e^{iθ}ψ)=M(ψ) makes its Wirtinger gradient phase-equivariant. Spatial graph symmetries are preserved only if M is invariant under the corresponding graph automorphism action. If M is not graph-invariant, it may break translation symmetry; the resulting fixed points then depend on the explicit functional and cannot be inferred from the article's symbolic −η δM/δψ* term.

The full TSCO commutant is not defined until the local matrices, nonlocal kernel, memory operator, and meta functional are all specified. For a nonlinear map, the relevant object is its symmetry group/equivariant algebra, not automatically the linear commutant of one matrix.

## 7. Exact conclusions and unresolved premises

**Proved for the toy graph:**
- scalar A_6 commutant dimension = 18;
- scalar shift S commutant dimension = 10;
- spinor A_6⊗I_2 commutant dimension = 72;
- spinor S⊗I_2 commutant dimension = 40;
- connected-graph scalar Laplacian kernel dimension = 1;
- spinor Laplacian kernel dimension = 2.

**Not proved for raw article TSCO:**
- that its state is scalar rather than spinorial or multi-component;
- that Lψ=0 is a physical constraint;
- that all nonlocal and memory terms commute with graph translations;
- that M is invariant under the graph automorphism group;
- that any conserved observable selects a unique sector;
- that a selected sector is invariant under the complete nonlinear update.

## 8. Next proof gate

Retrieve the exact source-level definition of Ψ_v, S_uv, p_vk, K(t−τ), and M. Build the full finite-N update matrix (or explicit nonlinear map) for one declared graph instance. Compute its symmetry group and invariant sectors with all terms enabled. Test the scalar and internal-vector cases separately.

Do not infer a physical selector from a large commutant, and do not infer uniqueness from a small commutant. A selection rule must be independently motivated and invariant under the complete dynamics.


## 9. Source cross-check correction (2026-11-30)

The source article's later “Axiom 2. State space” explicitly fixes \(\psi_v\in\mathbb C^2\) and \(\mathcal H_N\cong\mathbb C^{2N}\). Therefore the scalar-versus-spinor question is not unresolved in the article as a whole: its declared finite-N state space is spinorial. The scalar case above is only a comparison/control case; the two-component case is the one matching the declared axiom. See FINDINGS_027.md for the resulting exact fixed-state counterexample and the separate Hermiticity gap in the claimed unitary exponential.
