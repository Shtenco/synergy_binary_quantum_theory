# Reverse refinement: exact V18 history reconstruction and V15 continuum spectrum

12 December 2026. The unchanged archived V18 finite Euclidean K5 matrices and V15 reference dynamics are used. The infinite-volume continuation retains the V15 symbol and pair potential. Neither the Lorentzian Peter–Weyl constraints nor the production Hamiltonians are modified.

## 1. Exact reconstruction of every finite coherent word

In a finite carrier with positive coordinate Gram G, let the columns of B be a total basis of labelled coherent histories generated from specified seeds. Set S=B* G B, K_A=B* G A B. Since B is invertible, S>0 and S^-1 B* G=B^-1. Thus B(S^-1 K_A)=AB. By multiplication, all finite mixed words are intertwined exactly, as are finite-dimensional exponentials. A second total carrier with equal labelled Gram and insertion moments is unitarily equivalent for these operators. If the proposed second carrier is larger, the absence of leakage is an additional necessary condition.

For an isometric refinement I and Hermitian operators A,A', first insertion equality I* A' I=A gives the exact defect identity
```
||(A'I-IA)b||² = <Ib,(A')² Ib> - <b,A² b>.
```
Second insertion equality on a spanning basis therefore certifies intertwining. Compatible isometries and such identities at all refinements define an algebraic directed-limit representation. Domain, closure and continuum convergence are separate conditions for unbounded generators. This is a criterion, not an assumption that all original graph refinements obey it.

### Actual V18 computation

19 archived manifest entries were verified. In the weighted coordinates, J=4G^-1(R+R^T) is integral, H=J/sqrt(2), with R the archived transition numerator. The orthonormal H agrees with the archived matrix to 1.07e-14. The local singlet-tensor construction also recovers six reference flux-Gram observables as integral matrices at scale 120, with orthonormal numerical discrepancy at most 2.23e-16.

Three zero-based seeds (0,1,108) give reachable ranks 3,9,36,113,139,140. Four seeds (0,1,69,108) give 4,15,63,131,140. The latter gives a total basis of depth <=4; its Gram and single-insertion moments use at most 8 and 9 Hamiltonian letters. The original five Hamiltonians have a three-dimensional common kernel; fewer than three seeds cannot span all three kernel directions using these H alone.

The integer fingerprint consists of 1,489,600 entries: the 140x140 Gram and the insertion matrices for 5 H, 6 flux components and 64 graph-mask projectors. Two independent modular determinants certify invertibility. Exact rational verification, clearing the 1195-digit denominator of the Gram inverse, checks all 75 intertwining identities; two prime-field regressions independently check 150 generator identities and 216 held-out words up to length 128. Arbitrary-length equivalence follows analytically by multiplication.

In the original unnormalized coordinates the (7,8) entry of [Q_01,Q_02] equals 3/100. These flux observables are noncommuting, but have not thereby been identified with the physical inverse dynamical metric. The master M=sum H_v² has 3 zero eigenvalues and 29 distinct eigenvalue intervals. Its positive gap is in [6773255/25928,4725709/18090], approximately 261.2332227729, multiplicity 5. This is a finite constraint-violation gap, not a particle rest mass.

## 2. V15: no massive bound state in the reference continuum

The archived V15 symbol at k!=0 is K(k)=|k| I_7+Delta diag(I_6-TT(k),0), with Delta>0. The scalar and two TT modes have E(k)=|k| and invariant mass zero. The four spectator offsets obey E²-|k|²=Delta²+2Delta|k|, not a constant invariant mass. The density pair interaction annihilates the vacuum and every one-excitation state exactly.

Take the infinite-volume continuation of the same V15 reference model with fixed finite n>=2, lambda=.6, r0=.45 and pair profile f(r)=(1-r²/r0²)_+². At total momentum P the scalar kinetic energy is T_P(p)=sum_i |P/n+p_i| with sum_i p_i=0. V=lambda sum_{i<j}f(r_ij) is bounded. Hence H_P=T_P+V is self-adjoint on D(T_P). Let relative dilations U_t act by U_t* p U_t=e^t p and U_t* x U_t=e^-t x. These preserve the domain since T_P(e^t p)<=e^t T_P(p)+|1-e^t||P|. The derivative in t exists almost everywhere and is dominated on this domain by a multiple of T_P+|P|. The derivative of the bounded potential exists strongly and equals

    D_V=sum_{i<j} 4 lambda (r_ij/r0)^2 (1-r_ij²/r0²)_+ >= 0.

For a normalized eigenstate psi, <psi,[H_P,U_t]psi>=0. Use [H_P,U_t]=U_t(U_t*H_P U_t-H_P), divide by t and take the strong derivative on D(T_P). No domain assumption on the unbounded dilation generator is required. This yields 0=<psi,(D_T+D_V)psi>.

By convexity of F(s)=sum_i|P/n+s p_i|, D_T=F'(1)>=F(1)-F(0)=T_P-|P|>=0 almost everywhere. Equality T_P=|P| requires all individual momenta to be nonnegative parallel to P (all zero if P=0), a set of measure zero in the relative momentum space for n>=2. Thus D_T>0 almost everywhere, contradicting the virial identity for any normalized L² state.

**There is no normalizable eigenstate in the scalar relative fiber for any finite n>=2 and any P.** At P=0 the proof applies to all seven channels: the bounded TT spectator multiplier is invariant under positive momentum scaling, so its dilation derivative vanishes. At P!=0 we do not assert this stronger tensor result.

## 3. Full spectral set in each reference fiber

Positivity gives H_P>=|P| in every channel. Every E>=|P| is attained by a free scalar momentum configuration: start with k_i=P/n and add r,-r to two momenta; the sum of norms is continuous and unbounded. Multiply the plane wave by a normalized smooth compactly supported relative-coordinate envelope of size L. Translate its center to mutually separated positions much farther apart than L+r0; the potential action is then zero. The free residual tends to zero by Lipschitz continuity of T_P and the shrinking momentum spread. Symmetrize over disjoint permuted envelopes and let their centers escape to infinity. This constructs a bosonic Weyl sequence in the scalar sector of the full seven-channel model. Consequently every E in [|P|,infinity) is in the essential spectrum and there is no spectrum below |P|. We do not infer a particular continuous spectral type, nor exclude resonances or nonzero-P tensor embedded eigenstates.

At rest, no finite-n>=2 normalizable massive eigenstate or isolated bound-state pole exists in this continuation. This is stronger than the previously derived two-particle threshold. It is not a no-go theorem for other vacua, number-changing interactions or the full BQG graph dynamics.

The numerical controls used 6000 kinetic derivative comparisons (max relative defect 5.12e-9), nonnegative potential derivative comparisons (max defect 2.47e-6), and 1000 TT dilation comparisons (max 8.89e-16). Two-scalar packet residuals at E=2 were 5.57923, 2.39030, 1.06544, 0.51102 for relative boxes 8,16,32,64; the interaction action was exactly zero. The analytic proof does not depend on extrapolation of these numerical controls.

## 4. Absolute masses: non-identifiability and the precise missing mechanism

For the chosen binary SM embedding and a fixed v>0, the allowed invariant flavor tensors include Y_f=(sqrt(2)/v) diag(a_1,a_2,a_3) for arbitrary nonnegative a_i. This yields the selected tree-level masses a_i, without changing the gauge generators or their anomaly cancellation. This is an exact nonuniqueness witness, not a predicted mass table. The V10 local potential freedom likewise leaves its regulated HH commutator unchanged. The V18 constraint gap is not a physical four-momentum Casimir. The unchanged V15 pair dynamics cannot generate the nonzero stable rest masses under discussion, and no energy calibration in eV has been derived.

The positive statements are complete finite V18 history equivalence for the stated 75 operators and a complete spectral-set result for the V15 reference continuation, with absence of rest bound eigenstates. Neither fixes the observed SM mass spectrum or establishes full Lorentzian graph-to-continuum HDA. Do not fit empirical masses and call that a derivation.

## 5. Reproduction

The local proof bundle BQG_V18_REVERSE_REFINEMENT_AND_V15_SPECTRUM.zip contains the unchanged V18 and V15 archives, exact integer fingerprint, rational reconstruction, mass spectrum checks, results and SHA-256 manifest. The principal monolith remains unchanged. Python 3 with NumPy and SymPy; run verify.py, reconstruct_exact.py and mass_spectrum.py from the extracted proof directory. Not all historic V1–V29 verifiers were rerun.
