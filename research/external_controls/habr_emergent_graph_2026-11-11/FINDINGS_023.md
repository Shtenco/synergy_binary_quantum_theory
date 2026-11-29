# Findings 023 — TSCO uniqueness versus unitary norm preservation

Date: 2026-11-30  
Scope: exact logical consequences of the article's simultaneous claims of a unique TSCO fixed state, norm-preserving/unitary evolution, and stability.

## Executive result

The article does not provide hypotheses sufficient to establish TSCO uniqueness. More strongly, if its update is interpreted as a complex-linear unitary operator on the stated Hilbert space, then a **unique nonzero fixed vector is impossible** without first quotienting at least the global phase. If stability is intended to mean asymptotic attraction, unitary evolution is also incompatible with it.

This is a conditional obstruction, not a claim that every nonlinear interpretation of TSCO is impossible. It identifies a missing definition that must be resolved before the uniqueness theorem can be stated.

## 1. Fixed-space theorem for a unitary update

Let H be a complex Hilbert space and U:H→H be unitary. The fixed-point set is

\[
\operatorname{Fix}(U)=\ker(U-I).
\]

It is a closed complex-linear subspace. Therefore:

1. If \(\ker(U-I)=\{0\}\), the only fixed vector is zero.
2. If a nonzero \(\psi_*\) is fixed, then every \(e^{i\theta}\psi_*\) is also fixed.
3. If \(\dim_{\mathbb C}\ker(U-I)\ge2\), there are additional linearly independent fixed directions.

Thus a unitary complex-linear TSCO cannot have exactly one nonzero fixed vector. At best, it can have a one-dimensional fixed eigenspace and hence one fixed ray after quotienting global phase. The article does not define this quotient or show that the fixed eigenspace is one-dimensional.

## 2. The stronger phase-symmetry obstruction (nonlinear case)

The obstruction does not require linearity or unitarity if the intended TSCO respects global phase.

Assume the unspecified meta-functional is phase invariant,

\[
\mathcal M[e^{i\theta}\Psi]=\mathcal M[\Psi],
\]

and the graph, link matrices and memory kernel do not depend on the global phase. The local and history terms are then U(1)-equivariant. By the chain rule for the Wirtinger derivative, phase invariance also gives

\[
\frac{\delta\mathcal M}{\delta\Psi^*}
[e^{i\theta}\Psi]
=
e^{i\theta}
\frac{\delta\mathcal M}{\delta\Psi^*}[\Psi].
\]

Consequently

\[
\mathcal T[e^{i\theta}\Psi]
=
e^{i\theta}\mathcal T[\Psi].
\]

If a nonzero \(\Psi_*\) satisfies \(\mathcal T[\Psi_*]=\Psi_*\), then every \(e^{i\theta}\Psi_*\) is also a fixed point. Thus **exact-vector uniqueness fails for any phase-equivariant TSCO**, including nonlinear TSCO maps. A unique physical ray may still exist after quotienting by global U(1), but the article must define that quotient and prove uniqueness on it.

This is the more general statement relevant to a variational/meta term. The article does not explicitly state phase invariance of \(\mathcal M\), so the conclusion is conditional on that natural symmetry rather than an unconditional assertion about every possible choice of the missing functional.

## 3. Unitarity forbids contraction and asymptotic attraction

For all x,y∈H,

\[
\|Ux-Uy\|=\|x-y\|.
\]

Consequently:

- U is not a strict contraction unless H is trivial.
- Distances between trajectories do not decay.
- A nonzero perturbation of a fixed state does not converge back to that state under U.

Lyapunov stability (small perturbations remain small) can hold for a unitary map, but asymptotic stability/attraction cannot follow from unitary evolution. The article uses the word “stable” without specifying which notion is meant.

The repaired proximal theorem is compatible with physical unitarity only because it assigns contraction to a distinct equilibrium solver, not to the unitary time-step map itself.

## 4. Explicit K=6 graph counterexample within the displayed operator class

Take the finite 6-regular graph on \(V=\mathbb Z_{10}\) with local neighbors

\[
N(v)=\{v\pm1,v\pm2,v\pm3\}\pmod {10}.
\]

Choose one permitted directed local channel, v→v+1, with \(S_{v,v+1}=I_2\), and set the other local channel matrices to zero. Set the unspecified nonlocal channel matrices, memory kernel and meta-functional contribution to zero. Then the displayed local TSCO map is

\[
(U\Psi)_v=\Psi_{v+1\pmod {10}}.
\]

This is a cyclic permutation of the ten two-component spinors, hence a unitary operator on \(\mathbb C^{20}\). Its fixed space is

\[
\operatorname{Fix}(U)
=\{\Psi_v=c\in\mathbb C^2\text{ for every }v\},
\]

which has complex dimension two. In particular, two independent constant spinors are fixed, and every global phase multiple is fixed. Norm preservation is exact, but uniqueness and attraction fail.

The example uses a degenerate choice of unused channel matrices. That is intentional: the article states no lower bound, nondegeneracy condition, or normalization rule that excludes it. If the intended model requires every local and nonlocal channel to be active, those conditions must be written down and used in a new theorem.

## 5. Why the article's displayed formula does not define a unique map

The article specifies only a schematic decomposition

\[
\mathcal T=\mathcal T_{loc}+\mathcal T_{nonloc}+\mathcal T_{meta},
\]

with \(\mathcal T_{meta}\) involving an unspecified functional \(\mathcal M[\Psi]\), a history kernel \(K(t-\tau)\), and unspecified edge matrices \(S_{uv}\). It does not fix:

- the domain and codomain of \(\mathcal T\);
- whether the update is linear, nonlinear, unitary, or merely norm-preserving;
- the history space and kernel summability/causality conditions;
- the functional \(\mathcal M\), its differentiability, convexity, or gauge invariance;
- the graph realization and boundary conditions;
- the equivalence relation for global phase and local gauge;
- the meaning of stability.

Different admissible choices produce different fixed-point sets. A uniqueness claim cannot be deduced from the displayed schematic expression alone.

## 6. Minimum repair needed for a valid theorem

The author must choose one of two mathematically distinct claims.

### Route A — physical unitary dynamics

Specify U, prove unitarity, define the physical state space modulo global phase and gauge, and prove

\[
\dim_{\mathbb C}\ker(U-I)=1
\]

(or the corresponding one-ray statement on the quotient). State stability as Lyapunov stability, not attraction. Existence of a nonzero fixed state must be proved separately.

### Route B — contractive equilibrium solver

Define a distinct map T on a complete state/history space, prove it is a self-map, and establish a strict contraction or a valid strong-monotonicity/convexity alternative. Do not call T the unitary physical time step. The proximal theorem already supplies one precise sufficient construction, but equivalence to the article's raw operator remains to be proved.

## 7. Verdict

- Unique nonzero fixed vector + complex-linear unitary update: **NO-GO**, unless uniqueness is weakened to a unique ray/quotient class.
- Unitary update + asymptotic attraction: **NO-GO**.
- Unitary update + Lyapunov stability: possible, but does not establish uniqueness.
- Raw article TSCO uniqueness: **NOT PROVED**; the schematic operator is under-specified.
- Explicit finite K=6 unitary graph realization: **multiple fixed states**, verified by the companion regression.

This finding narrows the missing theorem to a precise choice between physical unitary dynamics and a separate contractive self-consistency solver.
