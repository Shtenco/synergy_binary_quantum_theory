# Findings 024 — projective fixed points of unitary TSCO

Date: 2026-11-30  
Scope: determine whether quotienting global phase can restore uniqueness for a finite-dimensional unitary TSCO update.

## Executive result

Quotienting by global U(1) removes the trivial phase orbit of a fixed vector, but it does **not** make a finite-dimensional unitary update have a unique fixed ray.

For a complex unitary operator U on an n-dimensional Hilbert space, every eigenvector defines a fixed point of the induced projective map [x] ↦ [Ux]. By the finite-dimensional spectral theorem, U has an orthonormal eigenbasis. Therefore, if n≥2, the projective map has at least two distinct fixed rays (in fact at least n rays from an orthonormal eigenbasis). Moreover, the induced map preserves Fubini–Study distance, so it cannot be a strict contraction on a projective space containing distinct points.

This closes a potential loophole in the phase-quotient repair proposed in FINDINGS_023.md: a unitary physical update can have a unique ray in its eigenvalue-1 eigenspace only if one separately restricts attention to eigenvalue 1. That is not the fixed-point condition of the projective update itself.

## 1. Exact projective fixed-point criterion

Let H be a finite-dimensional complex Hilbert space and U:H→H be unitary. Let P(H) denote the projective space of one-dimensional complex subspaces, so [x]=[y] iff y=cx for some nonzero complex scalar c.

The induced map is
\[
\widehat U:P(H)\to P(H),\qquad [x]\mapsto[Ux].
\]

A projective point [x] is fixed precisely when
\[
[Ux]=[x]
\iff Ux=\lambda x
\]
for some nonzero scalar λ. Since U is unitary, |λ|=1. Thus:

**Theorem 1.** The fixed points of \(\widehat U\) are exactly the projective classes of eigenvectors of U, across *all* eigenvalues on the unit circle.

Proof: equality of projective classes is exactly linear dependence of Ux and x, which is the eigenvector equation. Unitarity gives norm preservation, hence |λ|=1. ∎

## 2. Finite-dimensional multiplicity obstruction

By the spectral theorem, a finite-dimensional unitary operator has an orthonormal basis \(e_1,\ldots,e_n\) of eigenvectors. For each j,
\[
\widehat U([e_j])=[\lambda_j e_j]=[e_j].
\]
Distinct orthogonal basis vectors define distinct projective rays. Consequently:

**Corollary 1.** If dim_C H=n≥2, the induced projective unitary map has at least n distinct fixed rays. It cannot have a unique projective fixed point on the full projective state space.

This conclusion does not depend on degeneracy of eigenvalues. Degeneracy only enlarges the projective fixed-point sets inside the corresponding eigenspaces.

### Important distinction

The condition
\[
\dim_{\mathbb C}\ker(U-I)=1
\]
does imply that the eigenvalue-1 eigenspace determines exactly one ray. But it does **not** imply that the projective map has exactly one fixed ray: eigenvectors belonging to every other eigenvalue are projective fixed points too.

A claim of unique eigenvalue-1 ray is therefore a *selected-sector* statement, not global projective fixed-point uniqueness. The model must specify the spectral/constraint sector and prove that physical admissibility excludes all other eigenvectors.

## 3. Projective unitarity remains an isometry

The Fubini–Study distance between rays can be written
\[
d_{FS}([x],[y])
=\arccos\frac{|\langle x,y\rangle|}{\|x\|\,\|y\|}.
\]
For unitary U,
\[
\langle Ux,Uy\rangle=\langle x,y\rangle,
\qquad \|Ux\|=\|x\|,
\]
and hence
\[
d_{FS}(\widehat U[x],\widehat U[y])
=d_{FS}([x],[y]).
\]
Thus quotienting global phase removes phase redundancy but does not introduce contraction or asymptotic attraction.

If P(H) contains two distinct points, a distance-preserving map cannot satisfy a strict contraction estimate with constant q<1.

## 4. Explicit two-dimensional check

Take
\[
U=\begin{pmatrix}1&0\\0&e^{i\varphi}\end{pmatrix},
\qquad \varphi\not\equiv0\pmod{2\pi}.
\]
The two coordinate rays [ (1,0) ] and [ (0,1) ] are distinct projective fixed points. The first has eigenvalue 1 and the second has eigenvalue \(e^{i\varphi}\). A rule that only counts eigenvalue-1 fixed vectors would see one ray, but the induced projective dynamics has at least these two fixed rays.

For the K=6 cyclic-shift construction in FINDINGS_023.md, the constant spinor subspace is two-complex-dimensional. Its eigenvalue-1 part alone already gives a continuum of distinct projective fixed rays, namely \(\mathbb{CP}^{1}\). The full shift operator has further eigenmodes and therefore further projective fixed rays.

## 5. What can still be proved

Three mathematically distinct targets must not be conflated:

1. **Unique vector:** incompatible with a nonzero fixed state under global phase equivariance.
2. **Unique projective fixed point of a unitary update on the full finite-dimensional state space:** impossible when dim_C H≥2.
3. **Unique admissible ray in a constrained physical sector:** possible in principle, but requires an explicitly defined invariant/admissible sector, proof that it is preserved, and a spectral argument excluding all other eigenrays in that sector.

Alternatively, a nonlinear phase-equivariant self-consistency map on projective space may be contractive and have a unique ray. Phase equivariance alone does not prevent this. But such a map is not a unitary projective update; its contraction and physical interpretation must be established independently.

## 6. Required TSCO repair

Before claiming uniqueness, specify:

- whether TSCO is the physical unitary time-step or a separate nonlinear equilibrium map;
- the exact complex state/history space and its dimension;
- whether physical states are rays, and which gauge group is quotiented;
- any admissibility constraints or invariant spectral sector;
- whether uniqueness means a unique vector, ray, eigenvalue-1 ray, or constrained equilibrium;
- the stability notion and metric.

For a unitary TSCO, a defensible finite-dimensional theorem can at most claim a unique eigenvalue-1 ray **inside a separately specified invariant sector** if the eigenvalue-1 eigenspace there is one-dimensional. It cannot claim a unique fixed ray of the full projective unitary map in dimension at least two.

## 7. Verdict

- Global-phase quotient removes phase copies but not the other eigenrays.
- Every eigenvector of U is a projective fixed point of [x]↦[Ux].
- Finite-dimensional unitary projective dynamics has at least n fixed rays when dim_C H=n.
- Fubini–Study distances are preserved; strict contraction and asymptotic attraction do not follow.
- Unique admissible ray remains possible only after a mathematically specified restriction/constraint or by replacing unitary dynamics with a distinct nonlinear equilibrium solver.
- Raw article TSCO still lacks the definitions needed to select either route.

This is an exact finite-dimensional theorem and does not depend on numerical fitting or the article's empirical constants.
