# Findings 027 — source-backed spinor space, Hamiltonian Hermiticity, and exact fixed-state obstruction

Date: 2026-11-30  
Source: Habr article “Эмерджентная Вселенная как спектральный граф малого мира”, sections “Теорема об операторе TSCO” and “Спектральная теория квантового графового автомата”.  
Scope: reconcile the actual finite-N axioms with the commutant and uniqueness audit.

## Executive result

The source explicitly defines each node state as a two-component spinor, \(\psi_v\in\mathbb C^2\), and the full state space as \(\mathcal H_N\cong\mathbb C^{2N}\). The earlier two-component graph counterexample therefore matches the stated state-space dimension; it was not an arbitrary scalar-to-spinor embellishment.

The source also states a global unitary evolution \(U_N=\exp(-iH_N)\), but identifies edge matrices only as \(S_{uv}\in SL(2,\mathbb C)\). Membership in SL(2,C) does not imply unitarity, Hermiticity, or the block-adjoint relation needed to make the assembled graph Hamiltonian self-adjoint. The displayed Hamiltonian formula is not sufficiently specified to verify that condition.

If a finite-N Hermitian H_N is supplied, then U_N=e^{-iH_N} is unitary. The fixed-vector equation U_Nψ=ψ is equivalent to H_Nψ∈2πZ·ψ (with the exponent convention used in the article); in particular every zero-energy vector is fixed. For the natural graph Hamiltonian H_N=L⊗I_2 on the connected K=6 control graph, the zero eigenspace is C², so there is a CP¹ continuum of normalized fixed rays. This is an explicit finite-N counterexample to unique fixed state under the stated spinor multiplicity, unless extra constraints are supplied.

## 1. Source-level state space is explicit

The article's “Axiom 2. State space” says each vertex carries
\[
\psi_v\in\mathbb C^2,
\qquad
\mathcal H_N=\bigoplus_{v\in V_N}\mathbb C^2\cong\mathbb C^{2N}.
\]
“Axiom 3. Infoton” assigns edge operators
\[
S_{uv}\in SL(2,\mathbb C).
\]
“Axiom 4. Global dynamics” states
\[
U_N=\exp(-iH_N),
\]
and presents H_N through a sum of edge bilinears involving \(\psi_u^\dagger S_{uv}\psi_v\).

This settles the scalar-versus-spinor ambiguity in FINDINGS_026.md: the source's declared state is spinorial.

## 2. SL(2,C) is not a unitarity condition

For a 2×2 matrix S, det(S)=1 does not imply S†S=I. For example,
\[
S=\begin{pmatrix}2&0\\0&1/2\end{pmatrix}
\in SL(2,\mathbb C),
\qquad
S^\dagger S=
\begin{pmatrix}4&0\\0&1/4\end{pmatrix}\ne I.
\]
Therefore the declared edge-matrix group alone does not make edge transport unitary.

For a block operator H on \(\bigoplus_v\mathbb C^2\), self-adjointness requires
\[
H_{uv}=H_{vu}^\dagger
\]
for all vertex pairs (and self-adjoint diagonal blocks). If an oriented edge contributes a block S_uv, the reverse edge must be assigned the adjoint block, or an equivalent Hermitian construction must be stated. The article's displayed membership \(S_{uv}\in SL(2,\mathbb C)\) does not state this.

If H_N is a scalar functional of ψ rather than a linear operator on \(\mathcal H_N\), then writing \(\exp(-iH_N)\) as an operator exponential is also ambiguous. The model must distinguish a Hamiltonian operator from its expectation/action functional.

**Conditional verdict:** the assertion U_N is unitary is valid if H_N is a self-adjoint operator on the stated Hilbert space. The listed SL(2,C) condition alone does not prove self-adjointness.

## 3. Fixed states of a unitary exponential

Let H be self-adjoint on finite-dimensional H-space and U=e^{-iH}. By the spectral theorem, H has real eigenvalues E_j and orthogonal eigenspaces. U has eigenvalues e^{-iE_j}. Thus
\[
\ker(U-I)=\bigoplus_{m\in\mathbb Z}\ker(H-2\pi m I).
\]
So a fixed vector is any vector in the sum of energy eigenspaces whose energies are integer multiples of 2π (in units where the exponent is dimensionless).

If zero is an eigenvalue of multiplicity r, then \(\dim_\mathbb C\ker(H) = r\) contributes an r-dimensional fixed subspace and a projective \(\mathbb{CP}^{r-1}\) family of fixed rays.

This is the relevant test for the article's exact vector fixed-point equation. It is stronger than merely noting that all eigenvectors are projective fixed points: zero-energy eigenvectors are actual fixed vectors of U.

## 4. Explicit graph-Hamiltonian counterexample in the article's state space

Take the finite connected 6-regular circulant graph V=Z_10 with neighbors v±1, v±2, v±3. Let L=6I−A_6 be its combinatorial graph Laplacian and set
\[
H=L\otimes I_2,
\qquad U=e^{-i(L\otimes I_2)}.
\]
H is self-adjoint and U is exactly unitary. Since the graph is connected,
\[
\ker L=\operatorname{span}\{\mathbf1\}.
\]
Consequently,
\[
\ker H=\operatorname{span}\{\mathbf1\}\otimes\mathbb C^2
\cong\mathbb C^2,
\qquad U\psi=\psi\quad(\psi\in\ker H).
\]
For every nonzero spinor c∈C², the constant field ψ_v=c is a fixed state. Modulo global phase, these give
\[
\mathbb P(\ker H)=\mathbb{CP}^1,
\]
a continuum of distinct fixed rays.

This is an exact finite-N counterexample with:
- the article's two-component spinor state at each node;
- a connected K=6 graph;
- a self-adjoint graph Hamiltonian;
- a genuinely unitary exponential update;
- more than one nonzero exact fixed state.

It does not prove that every possible article Hamiltonian has this degeneracy. It proves that the stated state-space and graph axioms alone do not guarantee unique TSCO fixed state.

## 5. Relation to the TSCO decomposition

The article separately writes
\[
\mathcal T=\mathcal T_{loc}+\mathcal T_{nonloc}+\mathcal T_{meta},
\]
with local edge matrices, nonlocal couplings and temporal memory, and a meta-functional gradient. The finite-N axiom \(U_N=e^{-iH_N}\) does not yet specify how these three terms combine into one self-adjoint H_N or how the nonlinear/history-dependent map is reconciled with a fixed unitary operator.

These are distinct possible models:
1. a linear unitary time-step U_N;
2. a nonlinear self-consistency map T[ψ];
3. an augmented-state map on spinor histories;
4. a separate contractive solver whose fixed point is claimed to coincide with a physical solution.

A uniqueness theorem must identify exactly which one is being proved. A nonlinear meta term cannot simply be included in a fixed linear H_N without an explicit construction.

## 6. Required repair conditions

To make the finite-N unitary axiom checkable, the source must specify:
- whether H_N is a linear operator, a state-dependent operator, or an action functional;
- all 2×2 blocks (including orientation/reverse-edge conventions);
- conditions guaranteeing H_N†=H_N;
- dimensionless time/energy normalization in exp(−iH_N);
- how nonlocal and memory terms enter the augmented generator;
- how the nonlinear meta term preserves norm and phase equivariance;
- the physical constraints that reduce the zero/quasi-zero energy eigenspace to a one-dimensional complex subspace, if unique fixed vector/ray is claimed.

## 7. Verdict

- Spinor space C^{2N} is explicitly stated by the article.
- SL(2,C) edge matrices do not by themselves imply unitary transport or a Hermitian graph Hamiltonian.
- A self-adjoint H_N gives a unitary exponential, but uniqueness of U_Nψ=ψ requires the total 2πZ spectral subspace to be one-dimensional (or a further physical constraint).
- The connected K=6 graph Hamiltonian L⊗I₂ is a valid exact counterexample with a C² fixed subspace and CP¹ fixed-ray family.
- The raw article's complete finite-N H_N and its compatibility with nonlinear/history TSCO terms remain unspecified.

**Next gate:** reconstruct the intended block Hamiltonian from the article's code and infoton edge rules; verify Hermiticity exactly, then compute the multiplicity of the 2πZ spectral subspace and test whether nonlocal, memory, and meta terms remove or preserve it.
