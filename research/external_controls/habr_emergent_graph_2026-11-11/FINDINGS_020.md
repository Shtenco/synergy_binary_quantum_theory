# Findings 020 — a rigorous repaired finite-graph TSCO theorem

## Scope and logical boundary

The article's original TSCO formula still lacks a specified complete state space, bounded history realization, explicit variational functional, and a verifiable stability condition. Those omissions cannot be repaired by declaring a contraction. In particular, exact unitary propagation is an isometry and cannot simultaneously be a strict contraction in the same Hilbert norm.

A mathematically sound finite-graph equilibrium version has now been formulated in `TSCO_REPAIRED_EXISTENCE_UNIQUENESS_THEOREM.md`. It preserves the architecture at the level of operator channels—local propagation, shortcut coupling, augmented finite memory, and a variational/meta term—but makes the equilibrium update implicit through a proximal map.

## Theorem added

For a finite-dimensional augmented state space H, bounded block operator C, source f, and proper lower-semicontinuous mu-strongly convex functional Phi, define

    T(X) = prox_{gamma Phi}(C X + f).

The proximal map satisfies

    ||prox_{gamma Phi}(u)-prox_{gamma Phi}(v)||
      <= ||u-v||/(1+gamma mu).

Therefore if

    ||C|| < 1+gamma mu,

then T is a contraction with q=||C||/(1+gamma mu)<1. Banach's theorem gives one and only one fixed point and geometric convergence of Picard iteration. The theorem also gives an explicit source-sensitivity estimate.

The proof is exact and finite-dimensional. A finite-memory kernel is included in the augmented state, not hidden inside an instantaneous map. Infinite-memory kernels require a separate weighted sequence-space proof.

## What this does and does not establish

- **PROVED:** existence and uniqueness for the repaired finite-N proximal TSCO under explicit hypotheses.
- **PROVED:** geometric convergence of the associated fixed-point solver.
- **NOT PROVED:** uniqueness for the article's raw explicit operator as printed.
- **NOT PROVED:** that the article's unspecified meta-functional is strongly convex.
- **NOT PROVED:** that the actual graph/memory block satisfies the required norm inequality.
- **NOT PROVED:** continuum convergence, Lorentzian signature, Einstein equations, or particle-mass predictions.

The proximal equilibrium solver and physical unitary propagation are distinct maps. This resolves the contraction/unitarity contradiction without falsely asserting that dissipative fixed-point iteration is unitary physical time evolution.

## Regression check

Added `test_tsco_repaired_theorem.py`, a dependency-free algebraic test for the scalar quadratic proximal model. It checks the exact fixed point, iteration convergence, contraction factor, source sensitivity, and compatibility with a unitary scalar phase as input to the proximal map. This is a regression test of the theorem's formulas, not evidence for the article's physical claims.

## Required next gates

1. Transcribe the exact article operator and identify every coefficient and normalization.
2. Obtain the actual graph edge weights and finite-memory kernel from the frozen source revision.
3. Construct the augmented block matrix C and compute certified upper bounds on its operator norm.
4. Specify and prove strong convexity of the meta-functional; if it fails, test monotonicity or coercivity alternatives rather than assuming it.
5. Test discrete continuity with the exact adjoint edge pairing.
6. Prove or refute continuum and metric claims independently.

No article-specific physical theorem is promoted to PASS by this repair.
