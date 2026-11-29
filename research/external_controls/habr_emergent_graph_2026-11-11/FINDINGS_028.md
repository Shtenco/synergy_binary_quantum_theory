# Findings 028 — public implementation mismatch: TSCO iteration versus unitary graph dynamics

Date: 2026-11-30  
External repository: https://github.com/homoastricus/emergent_graph_theory  
Inspected commit: cef073201bb087d02f292243a9fe8400dc6d6e57  
Scope: compare the public TSCO simulation code with the article's finite-N spinor/unitary axioms.

## Executive result

The inspected public code contains two materially different implementations:

1. `draft/tsco.py` and `draft/tsco_6.py` implement a real scalar field of shape (time_steps, N), with a normalized spatial memory kernel, cubic nonlinearity, damping, and a final tanh soft limiter. This is not a unitary evolution on the article's declared spinor Hilbert space C^(2N), and it does not preserve the norm.
2. `draft/dynamic.py` implements a complex scalar state in C^N and a separate linear unitary step U=exp(−iHΔt), with a real symmetric graph Hamiltonian H=αA+βD+γI. It does not implement the TSCO memory, nonlinear meta term, or the article's C² spinor at every vertex.

Thus the inspected files do not provide one implementation satisfying all of the article's declared finite-N axioms and its displayed TSCO decomposition. This is a source-level compatibility finding, not proof that no other implementation exists in the repository or elsewhere.

## 1. TSCO files use a different state space

At the inspected commit:
- `draft/tsco.py` initializes `self.psi = np.zeros((self.time_steps, self.N))` without a complex dtype;
- `draft/tsco_6.py` does the same;
- the field is a real scalar per vertex, not a C² spinor per vertex;
- the code has no edge-block array of 2×2 infoton matrices S_uv.

This differs from the article's explicit axiom \(\psi_v\in\mathbb C^2\) and \(\mathcal H_N\cong\mathbb C^{2N}\).

## 2. The TSCO update is dissipative, not unitary

In both TSCO files, the update contains:
\[
\psi_{new}=(1-d)\psi_{prev}+d\,\widetilde\psi,
\qquad d=0.1,
\]
followed by the componentwise real soft limiter
\[
\psi\mapsto \psi\,\frac{\tanh|\psi|}{\max(|\psi|,10^{-12})}.
\]
For any nonzero real component x, \(|\tanh x|<|x|\), so the final limiter strictly reduces that component's magnitude. It is not norm-preserving.

The spatial kernel is built from graph distances and row-normalized:
\[
K_{ij}\leftarrow W_{ij}/\sum_jW_{ij}.
\]
It is a row-stochastic averaging kernel, not a unitary matrix. On an irregular graph, row normalization of a symmetric distance kernel does not generally preserve symmetry either.

The TSCO function also uses a cubic real nonlinearity
\[
F(\psi)=\beta_t\psi-\gamma_t\psi^3
\]
after clipping. No proof is supplied that this nonlinear map is norm-preserving.

## 3. The iteration is not the same as the time evolution

Inside `evolve_TSCO`, the history integral is evaluated using already stored states `self.psi[tau_idx]`. It does not depend on the current Picard iterate `psi_prev`. With the metric g frozen during this inner loop, the only dependence of the new iterate on `psi_prev` is
\[
\psi_{k+1}
=\bigl((1-d)+d\lambda g\Delta t\bigr)\psi_k
+d\,b_t,
\]
where \(b_t\) contains the initial field and the already-computed history integral.

Therefore the inner iteration derivative is the scalar multiplier
\[
q_v=(1-d)+d\lambda g_v\Delta t.
\]
For d=0.1, λ=0.05, Δt=0.005 and g_v∈[0.7,1.3], this gives
\[
0.9000175\le q_v\le0.9000325.
\]
This explains the observed approximately 0.900025 inner-iteration contraction. It is a property of a damped numerical solver, not a contraction theorem for the physical unitary evolution.

The source also sets time values with `np.linspace(0, time_steps*dt, time_steps)`, whose actual spacing is \(time\_steps\cdot dt/(time\_steps-1)\), not the declared dt.

## 4. Separate unitary demo is not the TSCO implementation

`draft/dynamic.py` defines a scalar complex state \(\psi\in\mathbb C^N\) and a real symmetric matrix
\[
H=\alpha A+\beta D+\gamma I,
\]
then evolves by
\[
\psi\leftarrow\exp(-iH\Delta t)\psi.
\]
For a real symmetric H this matrix exponential is unitary, so this separate demo preserves the Euclidean norm up to numerical matrix-exponential error.

But it does not contain the TSCO code's:
- normalized graph-distance memory kernel;
- history integral;
- cubic nonlinearity;
- damping/Picard loop;
- tanh soft limiter;
- metric coupling.

It also uses C^N, not the article's C^(2N) spinor state space. The unitary demo therefore cannot be cited as a proof that the TSCO implementation is unitary.

## 5. Mathematical incompatibility if these are asserted to be the same map

A nonzero strict contraction cannot be unitary in the same Hilbert norm: a unitary map preserves every norm, while a strict contraction reduces the distance between distinct states. The TSCO code's damping and tanh limiter are explicitly dissipative; the separate dynamic demo is unitary. They are different maps.

It is possible to have a unitary physical evolution and a separate contractive numerical fixed-point solver, but then the theory must define both maps and prove that the solver's fixed points coincide with the physical self-consistent states. The inspected code does not establish that equivalence.

## 6. Reproducibility and scope

Inspected immutable source paths:
- `draft/tsco.py`, blob `9758ff5949e127ada8b1a951e8fd41e15f00bdda`;
- `draft/tsco_6.py`, blob `c78ebdf44de60e7827be8bff81b54cdee6465a5b`;
- `draft/dynamic.py`, blob `103d94fccf93fe94e3d644d094088fcb4c045376`.

The two TSCO implementations have the same core update structure and differ in other configuration details. This finding is bounded to these inspected files at the stated commit. It does not claim a complete scan of all branches, deleted files, or later commits.

## 7. Required source/model reconciliation

The author-side implementation needs one explicit declaration of which model is intended:

A. **Physical unitary model:** complex spinors C^(2N), self-adjoint block Hamiltonian, exact unitary step. Then the damping and tanh limiter must be removed from that physical step or placed in a separately justified measurement/open-system channel.

B. **Dissipative self-consistency solver:** real/complex state with history, nonlinear term and damping. Then it is not a unitary closed-system update; the norm law and information-current conservation need a new derivation appropriate to the dissipative dynamics.

C. **Two-map construction:** unitary physical evolution plus a contractive solver. Then define a map \(U\), a solver \(T\), their domains, and prove \(\operatorname{Fix}(T)\) corresponds exactly to the admissible physical states of U.

Until this reconciliation is supplied, the uniqueness theorem cannot transfer between the two code paths.

## 8. Verdict

- Public TSCO code inspected: real scalar, history-dependent, damped, nonlinear, tanh-limited, non-unitary.
- Separate public unitary demo: complex scalar C^N, linear graph Hamiltonian, no TSCO history/meta/damping.
- Article axiom: complex two-component spinor per vertex, C^(2N), edge matrices in SL(2,C), declared unitary global evolution.
- The inspected code paths do not implement the same mathematical object.
- The observed q≈0.900025 is an inner numerical iteration factor, not proof of physical TSCO contraction or unitary uniqueness.

**Next gate:** search the complete public repository for any later/current implementation of the spinor block Hamiltonian and the TSCO meta/history terms. If none is present, freeze this as an implementation-theory mismatch and formulate the missing two-map equivalence theorem as a separate research obligation.
