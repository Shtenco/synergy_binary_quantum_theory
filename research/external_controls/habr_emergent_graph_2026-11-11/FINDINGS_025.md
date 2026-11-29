# Findings 025 — invariant physical sectors and the residual uniqueness obstruction

Date: 2026-11-30  
Scope: determine what a graph- or symmetry-derived constraint sector can actually establish for unitary TSCO uniqueness.

## Executive result

An invariant constraint sector is mathematically well-defined if its constraints commute with the update, but this alone does not establish a unique physical ray. The restricted update remains unitary. If the physical sector has complex dimension at least two, its projective unitary map has at least two fixed rays.

The K=6, 10-vertex cyclic graph illustrates a concrete residual degeneracy. Its graph Laplacian naturally selects the spatially constant mode, but with a two-component spinor at each vertex this kernel is still two-complex-dimensional. The graph alone does not select one spin polarization. A further commuting spin observable with a nondegenerate selected eigenvalue could reduce the sector to one dimension, but that observable and its physical selection rule are absent from the article's displayed TSCO specification.

Therefore the correct theorem is conditional: constraints must be specified, preserved, and shown to reduce the admissible physical space to a one-dimensional complex subspace (or an independently defined nonlinear physical ray set with a uniqueness theorem). Merely proving invariance is insufficient.

## 1. Constraint-sector theorem

Let H be a finite-dimensional complex Hilbert space, U:H→H unitary, and let Q_1,...,Q_m be self-adjoint constraint operators. Define the common zero-constraint space
\[
H_{phys}=\bigcap_{a=1}^{m}\ker Q_a.
\]

If
\[
[U,Q_a]=0\quad\text{for every }a,
\]
then H_phys is invariant under U. Indeed, for ψ∈H_phys,
\[
Q_a(U\psi)=U(Q_a\psi)=0.
\]
Since U is unitary and H_phys is finite-dimensional, its restriction U_phys=U|_{H_phys} is unitary on H_phys.

The same argument applies to joint eigenspaces Q_aψ=q_aψ when the Q_a commute with U (and the joint sector is well-defined).

**Consequence.** If dim_C H_phys≥2, the finite-dimensional spectral theorem gives an orthonormal eigenbasis of U_phys with at least two distinct rays. Thus the induced projective map on the entire P(H_phys) cannot have a unique fixed ray.

If dim_C H_phys=1, there is exactly one ray in the sector, but this is a one-dimensionality result about the constraints, not a consequence of invariance alone. The model must derive the constraints and prove the dimension claim.

## 2. A more precise distinction: eigenvalue-1 stationarity versus projective fixedness

For a unitary restriction U_phys, the equation
\[
U_{phys}\psi=\psi
\]
selects the eigenvalue-1 eigenspace. This space may be one-dimensional even when dim_C H_phys>1.

However, the projective fixed-point equation is weaker:
\[
[U_{phys}\psi]=[\psi]
\iff U_{phys}\psi=\lambda\psi
\]
for any eigenvalue λ on the unit circle. Every eigenvector is a projective fixed point.

Therefore these two possible uniqueness claims differ:

- **Unique stationary ray at eigenvalue 1:** equivalent to dim_C ker(U_phys−I)=1, provided existence is separately established.
- **Unique fixed ray of projective dynamics:** impossible if dim_C H_phys≥2.

A paper must state which claim it means. It cannot use the first condition as proof of the second.

## 3. Natural graph constraint in the K=6 counterexample

Use V=Z_10 and the 6-regular circulant graph with neighbors v±1, v±2, v±3. Its combinatorial Laplacian is
\[
L=6I-A,
\]
where A is the adjacency operator. The graph is connected, so
\[
\ker L=\operatorname{span}\{\mathbf 1\}
\]
on scalar vertex functions.

For two-component spinors, the graph Laplacian acts as L⊗I_2. Consequently,
\[
\ker(L\otimes I_2)
=\{\psi_v=c\in\mathbb C^2\text{ for all }v\}
\cong\mathbb C^2.
\]

The natural graph-harmonic constraint L⊗I_2=0 therefore selects spatially constant spinors but leaves a two-dimensional internal degeneracy. Its projective space is CP^1, a continuum of distinct rays.

For the cyclic-shift update U=S⊗I_2 used in FINDINGS_023.md, the constant graph-harmonic sector is invariant and U acts as the identity there. Hence every ray in CP^1 is an actual eigenvalue-1 stationary ray. The graph-derived constraint does not restore uniqueness.

## 4. Why an extra spin constraint cannot be silently inserted

One could add a self-adjoint internal observable, for example
\[
Q_{spin}=I_{10}\otimes\sigma_z,
\]
and select its +1 eigenspace. Intersecting this with the graph-harmonic sector gives a one-dimensional complex subspace, hence one ray.

But this does not solve the original TSCO theorem unless all of the following are supplied:

1. The model defines this spin observable independently of the desired answer.
2. It is physically motivated by the stated degrees of freedom and symmetries.
3. The physical constraint value (e.g. +1) follows from a stated selection rule, boundary condition, charge, or preparation condition.
4. The constraint commutes with the full TSCO update, including nonlocal, memory, and meta terms.
5. The same construction works for the intended graph ensemble and not just this counterexample.

For U=S⊗I_2, every internal spin observable commutes with U. This is precisely why the graph dynamics itself cannot distinguish a preferred spin polarization. Choosing σ_z is an extra structure, not a deduction from the graph.

## 5. General construction from conserved observables

A legitimate route, if the raw model supplies it, is to identify self-adjoint conserved observables Q_a satisfying
\[
[U,Q_a]=0.
\]
Their joint eigenspaces define invariant sectors. Within a chosen joint sector H_q, one must then compute the multiplicity of the eigenvalue 1:
\[
m_1(q)=\dim_{\mathbb C}\ker(U|_{H_q}-I).
\]

A unique stationary ray at eigenvalue 1 requires m_1(q)=1. If the intended claim concerns all projective fixed points, then the selected physical space itself must be one-dimensional, or the map must cease to be unitary and be replaced by a distinct nonlinear equilibrium map.

Graph symmetries can help block-diagonalize U into irreducible sectors, but symmetry decomposition alone does not select one block or one vector within a degenerate block. A selection principle must be part of the physical theory.

## 6. TSCO-specific missing inputs

The article's displayed local/nonlocal/meta decomposition does not provide:

- explicit self-adjoint conserved charges or constraint operators;
- commutation relations between those constraints and local edge matrices S_uv;
- compatibility with the nonlocal coupling and temporal memory kernel;
- a spin/polarization selection rule;
- the graph Laplacian or other graph observable used to define physical states;
- proof that the constraint sector is nonempty and has the claimed dimension.

Without these, there is no source-grounded way to derive a one-dimensional physical sector from the article.

## 7. Verdict and next gate

- Invariance of a constraint sector: sufficient for restricting unitary dynamics, not for uniqueness.
- Any finite-dimensional invariant sector of dimension ≥2: has multiple projective fixed rays under the restricted unitary update.
- K=6 graph-harmonic constraint: leaves C² spin degeneracy and CP¹ of eigenvalue-1 stationary rays.
- Adding a spin constraint can select one ray in this toy model, but is an extra postulate unless derived from the TSCO action/symmetries.
- A unique eigenvalue-1 stationary ray requires a proved simple eigenvalue in a physically selected invariant sector.
- A unique projective fixed ray of full unitary dynamics requires a one-dimensional physical state space; otherwise impossible in finite dimension.

**Next gate:** recover the exact TSCO degrees of freedom and all symmetries of its local, nonlocal, memory, and meta terms; derive the full commutant of the update and test whether its conserved observables contain a non-arbitrary sector-selection rule. If no such rule exists, the unitary uniqueness route is closed for the stated finite-dimensional model and the separate contractive-equilibrium route must be pursued.
