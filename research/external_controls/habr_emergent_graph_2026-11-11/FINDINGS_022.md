# Findings 022 — historical uniqueness-claim crosswalk

Date: 2026-11-30  
Scope: locate earlier BQG uniqueness work that could be mistaken for the article's TSCO uniqueness theorem.

## Executive result

The historical BQG material contains several genuine, claim-specific uniqueness results. The material inspected so far does **not** establish that the raw TSCO operator from the Habr article has a unique fixed point. These are different mathematical objects and must not be conflated.

This is a bounded provenance result, not a claim that every historical branch, deleted ref, or private repository has been exhaustively recovered.

## 1. Results found and their actual scopes

### 1.1 Strictly convex scalar variational functional

Current audit artifact: `FINDINGS_010.md`.

The source functional is one-dimensional:
[
F(x)=\varepsilon x+\gamma x^2-Tx\ln(1/x)+\frac{\beta}{\ln(K+\lambda xN_c)}.
]
For the script's positive parameters and (x>0), the audit derives (F''(x)>0), with (F'(x)\to-\infty) as (x\downarrow0) and (F'(x)\to+\infty) as (x\to\infty). Thus the specified scalar functional has exactly one stationary point and one global minimizer.

**Classification:** proved uniqueness of a minimizer of this chosen scalar functional. It is not a proof of uniqueness for a graph-history TSCO fixed-point operator. In particular, the exponent (2/3) and functional coefficients are inputs, not outputs of this minimization.

### 1.2 Binary/HDA conditional uniqueness chain

Historical file: `BINARY_HDA_UNIQUENESS_CHAIN.md`, introduced by commit `0b303434914262b503286fd0f5eee8a6fd40cb8b` (2026-08-09).

The document derives a conditional chain from a qubit carrier with full isotropy to (D=3), then to the DeWitt coefficient, relativistic tensor-cone normalization, and two tensor modes. Its own status says the microscopic dynamical hypotheses are not yet proved.

**Classification:** conditional uniqueness/selection in a binary-to-geometry/HDA chain. It does not define or analyze the TSCO map (T), its fixed-point space, or uniqueness of (Psi=T(\Psi)).

### 1.3 S4 logical multiplicity result and uniqueness no-go

Historical file: `BQG_S4_LOGICAL_MULTIPLICITY_THEOREM.md`, commit `f52f328a8dc5bd033f4af3a3f26c4fb6427a5198` (2026-10-09).

The theorem states
[
m_{[2,2]}(j)=\left\lceil\frac{2j}{3}\right\rceil
]
for the equal-spin four-valent singlet sector and concludes that (S_4) symmetry alone does not select one unique ([2,2]) copy for (j\ge2).

**Classification:** a representation-theoretic multiplicity theorem and a no-go for naive all-scale carrier uniqueness. This is evidence that BQG has studied uniqueness carefully, but it is not a TSCO fixed-point theorem.

### 1.4 Earlier Hermitian-projection uniqueness gate

Prior project history records a Hermitian projection result on branch `research/bcqg-core-candidate-v1`, head reported as `236c6e69bc802a5bfd94201a1a0d2e904229d45e`: the Hilbert–Schmidt nearest-point projection
[
S=\operatorname{Herm}(-iL_{\rm raw})
]
is described as the unique real-linear projection onto Hermitian operators with anti-Hermitian kernel.

The earlier record did not preserve a verifiable repository full name or file path. Therefore this is retained as a lead, not treated as independently re-fetched source evidence.

**Classification:** uniqueness of a linear projection under a specified inner product and kernel condition. It does not imply uniqueness of a nonlinear TSCO fixed point.

### 1.5 Operator-first route-kernel/Sylvester theorem

Historical source: `ROUTE_OPERATOR_KERNEL_SAFETY.md`, verified at commit `236c6e69bc802a5bfd94201a1a0d2e904229d45e` on `research/bcqg-core-candidate-v1` (blob SHA `39a21d209646c93da610bcbf9781edfb98cc1e9a`). Companion gate: `scripts/operator_route_kernel_safety_gate.py`; frozen result `verification_results/OPERATOR_ROUTE_KERNEL_SAFETY.json`.

For the positive operator symbol

\[
A(p)=\sum_i B_i(p)^\dagger B_i(p)\ge0,
\]

the theorem proves

\[
\ker A=\bigcap_i\ker B_i,
\qquad
P_0(\partial_c A)P_0=0.
\]

This makes the Sylvester equation

\[
\sqrt A\,X_c+X_c\sqrt A=\partial_c A
\]

solvable even when \(A\) is singular. The finite gate reports 33 reached sectors, 25 momentum modes, 24 singular cases and maximum Sylvester residual \(1.76\times10^{-13}\).

**Classification:** kernel compatibility and solvability of an operator-derivative equation on the frozen finite route support. The source explicitly notes that the Sylvester solution itself need not be unique inside the kernel. It is not a fixed-point theorem for \(\Psi=\mathcal T[\Psi]\).

### 1.6 Relational group-average projector

Prior project history records a finite construction
[
P_{\rm rel}=\frac18\sum_{\tau=0}^{7}G^\tau,
\qquad P_{\rm rel}^2=P_{\rm rel},
]
and an isometry (V) with (V^\dagger V=I), (VV^\dagger=P_{\rm rel}).

**Classification:** exact projector/isometry identities for a finite relational sector. Idempotence and range characterization do not by themselves establish uniqueness of a TSCO fixed point.


### 1.7 q=2 causal-volume dimension fixed point

Historical file: `Q2_DIMENSION3_FIXED_POINT_CLOSURE.md`.

The frozen route rewrite has the exact recurrence
[
N_g=2+B\frac{(2B)^g-1}{2B-1},\qquad B=2^q.
]
For the independently selected integer (q=2), (B=4), and the one-step causal-volume exponent satisfies
[
d_g=\log_2(N_g/N_{g-1})\nearrow \log_2(8)=3.
]
The source explicitly limits the result to the asymptotic causal-volume exponent of the frozen q=2 route rewrite.

**Classification:** a unique asymptotic scalar exponent/fixed point of a specified recursion. This is a real fixed-point result, but it is not a fixed point of the article's TSCO map on graph/spinor/history states.

### 1.8 BQG refinement-projector stability

Historical file: `BQG_REFINEMENT_PROJECTOR_STABILITY_THEOREM.md`, verified in branch `audit/rg-refinement-strict-20261110` (blob SHA `809f477ca9dc19c8d53e1e970e8f9618500b283f`).

For finite-dimensional positive master operators (M_d,M_{d+1}), an isometric embedding (iota_d), and physical projectors (P_d=\mathbf1_{\{0\}}(M_d)), the theorem bounds
[
\|P_{d+1}\iota_d-\iota_dP_d\|
\le
\frac{\|M_{d+1}\iota_d-\iota_dM_d\|}
{\min(\Delta_d,\Delta_{d+1})}.
]
Under coherent embeddings and summable residual-to-gap bounds, it states that the induced projector sequence converges to a unique bounded projector on the inductive-limit Hilbert space.

**Classification:** uniqueness of a limiting physical projector under explicit finite-dimensional residual/gap and coherence assumptions. It is stronger than a mere numerical fit, but it is not TSCO uniqueness: its objects are master kernels and refinement embeddings, not the article's nonlinear self-consistency operator. A bridge would require proving that the TSCO fixed-point equation is equivalent to this master-kernel/projector construction.

## 2. Branch and commit search performed in this pass

- The active Habr audit branch head is still `7e81d2cc470eff2334910283f161c76b75f238d6`.
- The repository's paginated branch listing returned 279 branch heads across three pages. In addition to the active Habr audit branch, recursive trees were inspected for `research/operator-micro-dynamics`, `research/physical-scalar-kernel-dynamics`, `research/physical-history-causality-20261112`, `research/consolidated-bqg-audit-20261111`, `research/canonical-frontier-v2`, `research/bcqg-core-candidate-v1`, `audit/bqg-independent-proof-20261108`, `audit/bqg-evidence-map-2026-11-07`, `integration/bqg-proof-index-mirror-spectral-20261119`, `audit/physicalization-truth-v3`, and `audit/rg-refinement-strict-20261110`. These trees expose several rigorous but differently scoped uniqueness theorems (Hermitian projection, charged-volume ansatz, refinement-projector limit, q=2 scalar dimension recursion); no TSCO-specific source was identified in those inspected trees. This is still not a full content scan of all 279 branch histories or deleted refs.
- Commit search for TSCO in `Shtenco/synergy_binary_quantum_theory` returned only the two commits adding the current public-source TSCO audit on 2026-11-30. Search for the phrase `self consistency` did not surface a prior TSCO theorem.
- The old repository path `Shtenco/binary_quantum_theory` responds with GitHub's “Moved Permanently” notice pointing to repository id `1293271223`; the canonical repository used for this audit is `Shtenco/synergy_binary_quantum_theory`.

## 3. What would count as the missing TSCO proof

To classify an earlier result as the requested TSCO uniqueness proof, its source must identify at least:

1. the precise state space (including finite/infinite history and graph variables);
2. the actual TSCO map (T), including dependence on (N), graph, memory, and boundary/source data;
3. the admissible domain and invariance/self-map property;
4. the uniqueness mechanism (e.g. strict convexity/strong monotonicity, contraction, monotone operator, or a valid alternative);
5. constants and estimates that make the mechanism hold for the stated parameter range;
6. treatment of gauge equivalence and zero modes, if relevant;
7. a link from the proved operator to the raw operator in the Habr article.

A theorem for a related projection, scalar energy, HDA coefficient, or finite group average is not a substitute for these items.

## 4. Consequence for the current audit

The repaired proximal theorem in `TSCO_REPAIRED_EXISTENCE_UNIQUENESS_THEOREM.md` remains a valid conditional finite-dimensional existence/uniqueness theorem. It must not be presented as rediscovery of the earlier BQG result, nor as a proof of the article's unmodified TSCO.

**Status:** historical uniqueness claims cross-referenced; raw TSCO uniqueness remains unverified pending a source-level theorem or exact prior artifact.
