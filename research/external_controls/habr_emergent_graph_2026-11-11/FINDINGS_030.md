# Findings 030 — exact exponential versus normalized Euler dynamics; repository-wide indexed search boundary

Date: 2026-11-30  
External repository: `homoastricus/emergent_graph_theory`  
Inspected commit: `cef073201bb087d02f292243a9fe8400dc6d6e57`

## 1. The two update methods in dynamic.py are mathematically different

The source builds
\[
H=\alpha A+\beta D+\gamma I.
\]
For the undirected Watts–Strogatz graph, A is real symmetric and D is real diagonal, so H is real symmetric and hence Hermitian.

### Exact exponential method

The method `evolve_unitary` computes
\[
U=e^{-iH\Delta t},\qquad \psi' = U\psi.
\]
For Hermitian H, U†U=I exactly. This is a valid unitary update, up to floating-point error in the matrix exponential and multiplication.

### Normalized explicit Euler method

The method `evolve_differential` instead computes
\[
\widetilde\psi=(I-iH\Delta t)\psi,
\qquad
\psi'=\frac{\widetilde\psi}{\|\widetilde\psi\|}.
\]
Before normalization,
\[
(I-iH\Delta t)^\dagger(I-iH\Delta t)
=I+\Delta t^2H^2,
\]
which is not I unless Hψ=0 on the state under consideration (or dt=0). Normalization restores the norm of that particular state, but it does not turn the update into a linear unitary operator. The normalization factor depends on ψ, so the resulting map is nonlinear and does not preserve general inner products or superposition.

For an energy eigenvector with Hψ=Eψ, the normalized Euler step changes its phase by
\[
-\arctan(E\Delta t),
\]
whereas the exact exponential changes it by
\[
-E\Delta t.
\]
For a superposition of energy eigenvectors, these are different relative phases. For example, with energies 0 and 10 and dt=0.01, the per-step relative-phase discrepancy is
\[
0.1-\arctan(0.1)\approx3.313475\times10^{-4}\text{ rad}.
\]
After 100 steps the discrepancy is about 0.03313 rad. This is not a floating-point issue; it is the method's mathematical truncation/normalization effect.

## 2. Indexed source search: what was and was not found

At the inspected repository snapshot, GitHub's indexed default-branch code search returned:
- `evolve_TSCO`: exactly `draft/tsco.py` and `draft/tsco_6.py`;
- `ScientificEmergentSpacetime`: those same two files;
- `kernel_matrix`: those same two files;
- `unitary`: `draft/dynamic.py`;
- `linear_schrodinger`: `ouip/ouip.py` and `quantum_graph/quantum_graph_with_constants.py`;
- searches for `SL(2,C)`, `SL2`, `spinor`, `psi_v`, and `Hamiltonian` returned no indexed code matches.

This is a bounded statement about the indexed default branch and these search terms. It is not an exhaustive proof about every historical branch, deleted file, unindexed file, or external publication artifact.

The result strengthens the prior mismatch finding: the visible TSCO implementation and the visible exact-exponential demo are separate code paths, and the additional differential solver is normalized Euler rather than exact unitary evolution.

## 3. Implications for the theorem

The implementation now contains at least three distinct update semantics:
1. **TSCO outer update:** history-dependent, real-valued, damped, nonlinear and tanh-limited.
2. **Exact graph exponential:** complex scalar state in C^N, linear unitary update.
3. **Normalized Euler:** complex scalar state in C^N, state-normalized nonlinear approximation to Schrödinger flow.

No theorem can be transferred among these maps without an explicit equivalence or convergence result. In particular:
- norm normalization is not proof of unitarity;
- the exact exponential demo does not make the TSCO map unitary;
- a contraction estimate for the TSCO inner affine solver does not prove contraction of the physical unitary map;
- a fixed point of one update need not be a stationary state of another.

## 4. Required next proof

For a declared Hermitian H, compare the exact propagator \(e^{-iH\Delta t}\) against the normalized Euler map over a controlled spectrum. Establish an error bound on rays/projective states, not merely on norms. Then keep that approximation theorem separate from the TSCO memory/meta dynamics until an explicit coupling between the two is defined.
