# Reverse Core V29: internal commuting relational clock observables

2026-12-12. Consolidated reverse pass on the unchanged fixed-Q4 Peter-Weyl E+KKV candidate of V19 and the actual selected KKV return-map certificate of V26. No new independent clock Hilbert space, no modification of H_v. Exact existence and calibration of commuting internal clock observables on the original kinematic spin carrier; exact relational chart for selected first-order histories. NOT a full common physical kernel, not a physical proper-time identification, not off-shell continuum HDA. All inherited V19/V26 amplitude, covariance and interval hypotheses apply.

## 1. Audit and source data

All 11 accessible original Reverse V18-V28 ZIPs passed their internal CRC and all 89 internal SHA256 manifest entries. V4-V17 checked against pinned main README updates (86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9); original complete local archives for V1-V17 not available in this runtime. V1-V3 not independently recovered. Audit table in AUDIT.md. Re-ran V26 return certificate on a copy of the original verifier and sparse archived interval center. The original selected interval B block is from hidden-dimensions V12 ZIP, blob bbc4ecc182fab5419316612438b850054f444b76. Its interval and spectral lower bound are inherited, not reconstructed by fresh PW amplitudes. No repository writes.

## 2. The actual dual frame

Let A=P0 H be the original all-half spin carrier, d=65536, T the orthogonal sum of 96 selected KKV output sectors, dim T=96d. Write B:A^16 -> T, B(x)=sum_v P_T Hbar_v x_v. V26 proved B=R* and K=B*B >= k I, k=(179/10000)^2/3=32041/300000000. Thus B is injective and the canonical dual L=B K^-1 satisfies L*B=I, L*L=K^-1 <= cI, c=1/k. Each original selected active block has Frobenius norm <b=813/1000 (check rounded center and inherited interval error). Each target has two endpoints and each root has 12 targets. Cauchy-Schwarz therefore gives ||B|| <= sqrt(24)b.

The signed root representation is X=A tensor R^16_sign, with Hbar transforming by sign(axis permutation) and permutation of roots. Let E=A tensor (R^16_perm minus its constant direction). Both are finite group representations, dim X=16d, dim E=15d. B intertwines X into T, hence L does too.

## 3. Exact representation reserve, including covariance

The group G=F2^4 semidirect S4 has 384 elements. V26 computed chi_A from the exact four-half-spin singlet character [2,2] on the cycles of the vertex action. Write chi_X(g)=sgn(pi) fix(g) chi_A(g), chi_E(g)=(fix(g)-1)chi_A(g). The off-identity sums of absolute characters, independently enumerated in verify.py, are 27776 for A, 51200 for X and 53376 for E. The selected target orbit is transitive, stabilizer order 4, fiber character values [65536,0,256,256]. Thus T is induced from this fiber representation, and its off-identity absolute-character sum is <=96*(0+256+256)=49152. (Use the induced-character formula and sum absolute values over all nonidentity elements.)

The virtual representation T-2X-E has character at identity 49d=3211264 and off-identity absolute sum <=49152+2*51200+53376=204928. For any irreducible character chi of dimension r, its multiplicity in this virtual representation is the character inner product, >=r*(3211264-204928)/384>0 because |chi(g)|<=r. Since the virtual character is an integral difference of actual representations, all multiplicities are nonnegative integers. Therefore T contains 2X+E equivariantly. In particular the complement of ran B contains an equivariant isometric copy Q of X and a further orthogonal equivariant isometric copy Z of E. Define L'=L+Q(cI-K^-1)^(1/2). Exactly L'^*B=I, L'^*L'=cI. No unknown matrix entries are assumed zero; the construction uses a certified bound on the entire selected B and representation multiplicities. The choice of Q,Z is not unique and is not established as dynamically preferred. No explicit 6.29M-dimensional numerical basis constructed.

## 4. Sixteen globally commuting internal clock observables

Use an auxiliary *coordinate description* of a subspace, not an extra physical tensor factor. Label 32 basis vectors e_(v,+),e_(v,-), v=1..16. Group acts by signed root permutation on these labels. The uniform unit vector u has trivial character, the 16 odd directions o_v=(e_(v,+)-e_(v,-))/sqrt(2) carry the signed root representation, and the 15 even directions orthogonal to u carry the ordinary root permutation representation minus the trivial one. Tensor this coordinate description with A. Define isometric F into A direct_sum T by

    F(u tensor a)=a,
    F(o_v tensor a)=-i L'_v a/sqrt(c),
    F on remaining even directions=Z.

All ranges are orthogonal, so F*F=I. F intertwines the signed-label group action. Define diagonal M_v in the coordinate description with eigenvalues +alpha and -alpha on labels (v,+),(v,-), zero elsewhere, alpha=2 hbar sqrt(c). Then T_v=F M_v F* extended by zero on the orthogonal complement of ran F in the ORIGINAL spin Hilbert space is bounded self-adjoint and all T_v commute exactly, with T_v T_w=0 if v != w. The clock carrier dim is 32d=2097152, and clock operators have norm alpha. They are covariant under all 384 signed automorphisms. They use original spin-sector superpositions and may have nonlocal action across the selected sectors; they are not a local proper-time field derived by gauge fixing.

Because M_v u=(alpha/4)o_v, T_v P0=-i hbar L'_v/2. Thus for original (unmodified) Hbar_w, on finite-spin domain,

    P0 [T_v,Hbar_w] P0 = i hbar delta_vw P0,
    P0 T_v P0=0,
    P0 T_v T_w P0=(hbar^2 c/4) delta_vw P0.

Proof: P0 T_v Hbar_w P0=(i hbar/2)L'_v* B_w, and P0 Hbar_w T_v P0=(-i hbar/2)B_w* L'_v. The remaining Hbar output blocks do not enter these sandwiched terms because T_v P0 has support in T. This exact local calibration holds for EVERY original all-half state, not merely an invariant one. It makes the initial expectation Jacobian of all 16 clocks the identity under the actual Hbar tangents. There is no assertion of global CCR for bounded observables. In particular on an actual normalizable common kernel state in the common domain the expectation of this commutator is zero (T_v has finite spin support); the calibration is off shell at the anchor, not a contradictory on-shell CCR.

## 5. Exact relational chart and evolving scalar geometry for selected first-order history

For normalized a in A set B_tau a=B(tau tensor a) with real tau in R^16 and r^2=||B_tau a||^2/hbar^2. Define selected normalized history psi(tau,a)=(a-i B_tau a/hbar)/sqrt(1+r^2). This is the original selected first-order tangent history, NOT the exact solution of the full microscopic dynamics or a physical constraint solution. Its tangent is the actual selected Hbar amplitude. Since Z is orthogonal to ran B and the diagonal clock matrices map odd directions to even directions, <B_tau a,T_v B_tau a>=0. Consequently the expectation clock coordinates t_v satisfy exactly

    t_v=<psi,T_v psi>=tau_v/(1+r^2).

On each ray this is strictly monotone for r<1. The map gives an injective local chart, uniformly for ||tau||<=hbar/(2 sqrt(24)b). For fixed a define q(t)=||B(t tensor a)||^2/hbar^2. Its inverse on the small branch is tau=z t with z=2/(1+sqrt(1-4q(t))). By V26 the original scalar flux observable gbar has sharp values 1 and 23/16 on the two cuts. Thus the exact relational scalar expectation on this same history is

    gbar(t)=1+(7/32)(1-sqrt(1-4q(t))).

The actual B Gram gives k||t||^2/hbar^2 <= q(t) <=24 b^2||t||^2/hbar^2. The relational geometry therefore increases strictly along every nonzero radial direction of this local chart, with gbar(t)-1 >=(7/16) k||t||^2/hbar^2. This is a nonconstant positive scalar flux response of selected histories, not a proof that a full tensor spatial metric or its inverse generates the spacetime HDA. Coordinate t is an expectation, not a continuous clock eigenvalue. Full all-order original histories, physical clock choice and physical metric relation not inferred from the tangent chart.

## 6. Why the original two open statements are still distinct

V26 bounds B for one selected return layer; the operator B used in V28's full correction criterion has a different domain and all output rows. Its required dominance AW W* A* <= C B_full B_full* has not been established for the entire original operator. The clock frame above does not supply that domination. V61's weighted projection limit, or V28's compact resolvent limit, can be zero although each finite inverse exists. V17's optical proof uses a common smooth metric; V21/V27's exact differential HDA lifts use supplied geometry or new clock constraints. Neither follows merely from the present internal clocks. Kernel membership and off-shell HDA on the original refined family are independent claims. No full physical equivalence has been proved and the no-go on fixed node evaluation of smooth lapses is not used against dynamic histories.

This is an exact new structural theorem about internal clocks and the selected relational geometry. It eliminates the necessity of an external clock register for local calibration. It does not complete the unconditional proof requested by the user; no claim of full anchor positivity, convergence of the original V61 corrections, full HDA or Einstein dynamics.

## Reproduce

Run `OPENBLAS_NUM_THREADS=1 python verify_v26_return.py` (rename results.json to v26_return_results.json before running next verifier), then `OPENBLAS_NUM_THREADS=1 python verify.py` alongside the preceding 11 ZIP archives in the parent directory. The V29 exact theorem is the analytic construction above. verify.py checks 384 group elements and the representation margin, original ZIP manifests, and a finite algebra regression using two independent copies of the archived 64x64 center, not a numerical simulation of the full Q4 system. No new production KKV amplitudes. The numerical control checks isometry, exact clock commutator (numerically zero), sandwiched calibration, chart inverse and scalar geometry.

Pinned sources:
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/907c6950a1/research/hidden_dimensions/v12/bqg_v12/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/bf8b6781fd/research/hidden_dimensions/v16/bqg_v16/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/26cb442d9d4641f/research/relational_ghost_geometry/v60/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/7b727a734f/research/relational_ghost_geometry/v61/README.md
- Local Reverse V19,V24,V25,V26,V27,V28.
