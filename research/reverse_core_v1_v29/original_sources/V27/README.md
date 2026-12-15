# BQG Reverse Core V27 — convergent all-spin relational-clock completion

2026-12-12. **Theorem for an explicitly modified extension, not a proof of the original BQG Hamiltonian kernel or physical continuum HDA.** The user permitted additional coefficients and degrees of freedom. We keep the original fixed-Q4 Peter–Weyl E+KKV word operators and their certified low-spin amplitudes, but use a spin-dependent sandwich and add 16 periodic clock coordinates. The adaptive version reproduces every finite order of the original history words at the reference slice on the entire finite-spin domain. The resulting clock constraints are self-adjoint and have an exactly identified infinite-dimensional common kernel. This construction does not prove that the new clock degrees of freedom emerge from the original BQG constraints. It does not prove convergence of V61's original anchored zero-mode recursion.

## 1. All-spin norm bound from the declared words

Let H be the Hilbert direct sum of the finite-dimensional Gauss spin sectors on the fixed 32-edge Q4 graph. Let P_m project to max doubled spin m, w_m=max(1,m), P_<=L=sum_{m<=L}P_m. The finite-spin algebraic domain is dense. H_v denotes the orientation-corrected, formally symmetric V19 word operator, H_v=tau(v)[-2E_v/3+16i(L_v-L_v^*)/9], with the V15 absolute symmetric volume. All estimates below apply to the declared exact words with Gauss restriction at the end; no arbitrary intermediate truncation is substituted.

The signed volume polynomial has 24 terms with absolute coefficient 1/4. On spins <=m, each angular-momentum component has norm <=m/2, so ||Q||<=6(m/2)^3 and ||V||=||sqrt(|Q|)||<=m^(3/2). Matrix entries of a fundamental holonomy or a product along a path have multiplication-operator norm <=1; full auxiliary holonomy matrices are unitary. The V50 E sequence has 4*3*8*4*2=768 terms of absolute coefficient 1/2, each with six fundamental holonomies and one volume. Hence its word bound is 384 Vmax. The commutator K=[V,E] gives 768 Vmax^2. Each C_a(K)=K-U_a K U_a^* has bound 1536 Vmax^2, and C_a(V) has bound 2 Vmax. There are 24 signed auxiliary traces in L, each trace costing at most a factor 2. Including the Hermitian completion and the Euclidean part gives coefficient 805306624 < 10^9 for Vmax^5 when Vmax>=1. The longest word has 2*(6+2)+2=18 elementary holonomies. Intermediate doubled spins cannot exceed m+18. Therefore, with C=10^9, r=18,

    P_n H_v P_m=0 when |n-m|>18,
    ||P_n H_v P_m|| <= C(m+18)^(15/2).

The constants are conservative analytic upper bounds, not measured norms of a large matrix. They use the declared V19/V60 word conventions. The bound is independent of shell dimension. Holonomy spin-shift and volume degree agree with the earlier V60 domain theorem.

Define H_p={a: sum_m w_m^(2p)||P_m a||^2<infinity}, norm ||a||_p=||D_p a||, D_p=sum w_m^p P_m. For p=8, H_v D_p^-1 is bounded: decompose into the 37 shell diagonals, use m+18<=19w_m, and bound each diagonal by C19^8. Thus H_p is contained in the domain of the closed minimal original H_v, by finite-spin truncation in graph norm. This is a statement about operator domains, not a claim that H_v annihilates the constructed vectors.

## 2. Explicit coefficients and norm-convergent spin refinement

For any M>=19 put

    f_M(m)=min(1,(M/w_m)^4),
    h_v(M)=f_M H_v f_M.

The sandwich is symmetric on finite-spin states. For |n-m|<=18 the ratio w_n/w_m is between 1/19 and 19. In the weighted space its shell block is bounded by

    ||P_n D_p h_v(M) D_p^-1 P_m||
      <= C M^8 19^(|p-4|+15/2) / sqrt(w_m).

Indeed f_M(m)<=M^4/w_m^4, and the weight factor is (w_n/w_m)^(p-4) M^8/w_m^8. Summing the norms of the 37 shell diagonals gives the explicit bound

    K_p(M)=37 C M^8 19^(|p-4|+8),
    ||h_v(M)||_(H_p -> H_p) <= K_p(M),
    ||h_v(M)-P_<=L h_v(M) P_<=L||_(H_p -> H_p)
        <= K_p(M)/sqrt(L-18),  L>=19.

Each finite shell has finite dimension, so the modified operator is compact and bounded in the unweighted Hilbert space, with a unique bounded self-adjoint realization. The weighted estimate also holds for p=8. No arbitrary extrapolation of the 64x64 amplitude is used. The full high-spin operators need not be assembled to prove these bounds.

For a finite-spin vector initially supported at m<=m0, EVERY ordered word of k original H_v's is preserved exactly by h_v(M) when M>=m0+18k. This follows by induction on the maximal shell reached after each factor. In particular M=19 preserves the complete one-step action on the all-half anchor, not merely the archived KKV block. It is not claimed that f_M H_v f_M has the original kernel; row-finite injective positive sandwiching alone cannot create a nonzero weak zero mode of H_v, because h_v(M)a=0 implies H_v(f_M a)=0 row by row. Clock extension is an additional change, not a way to evade this fact.

## 3. A single adaptive choice preserves all reference-slice history orders

Let theta lie on the 16-torus with normalized Haar measure. Write t_v=sin(theta_v), rho=(sum t_v^2)^(1/2), and for rho>0 choose

    M(rho)=19+log(1+1/rho),
    A(theta)=sum_v t_v h_v(M(rho)),
    W(theta)=exp(-i A(theta)/hbar).

At rho=0 define A=0, W=I. This choice of clock normalization, topology, and high-spin coefficients is an explicit extra model input. It is not determined uniquely by the original BQG. At each nonzero rho the exponent is bounded self-adjoint. On H_p its norm is bounded by 4 rho K_p(M), using Cauchy-Schwarz in 16 dimensions. For rho<=1, M<=20+log(1/rho), and rho M^8<=20^8 since exp(-u)(20+u)^8 decreases for u>=0. For 1<=rho<=4, rho M^8<=4*20^8. Also rho M^8->0 at rho=0. Therefore A is uniformly bounded on H_p, and continuous, including at all rho=0 points. Away from those points continuity follows from finite-spin truncation and the uniform tail estimate locally in M. W acts unitarily on H and boundedly on H_p.

Define A_L=P_<=L A P_<=L, W_L=exp(-i A_L/hbar) on the full H (identity on the complement). The same uniform estimate gives ||A_L-A||_p <= sup_theta(4 rho K_p(M))/sqrt(L-18). The bounded-operator Duhamel identity yields uniform convergence W_L->W in H_p operator norm, with the same L^(-1/2) rate times a finite exponential constant. For finite-spin a, convergence of W_L a in H_8 entails convergence in the graph norms of all sixteen original H_v. This is a controlled infinite-spin refinement, not a continuum spatial-graph refinement.

For any fixed k and initial finite support m0, eventually M(rho)>=m0+18k. All terms through total degree k of the exponential power series on a then agree exactly with the original noncommuting words. The remaining weighted-norm error is bounded by

    ||a||_p exp(x) x^(k+1)/(k+1)!,
    x=4 rho K_p(M(rho))/|hbar|=O(rho log(1/rho)^8).

For every fixed k this is o(rho^k). Thus this **one** adaptive extension matches the full formal original history expansion, order by order in the Peano asymptotic sense, on every finite-spin seed. In particular i*hbar partial_theta_v W(0)a=H_v a on the entire algebraic domain. This is not a claim that the original undamped series converges at any nonzero clock value or that its resummation is unique. The cutoff-dependent coefficients remain changed at each nonzero rho. No assertion of global smoothness of W in operator norm or global differentiability of the piecewise plateau f_M is needed for the next theorem.

## 4. Exact all-output physical kernel for the added clock constraints

Use K=L^2(T^16,dtheta) tensor H. Multiplication by W defines a unitary U on K. Let p_v=-i*hbar partial_theta_v on its usual periodic Sobolev domain, strongly commuting self-adjoint momentum operators. Define the new constraints by unitary conjugation,

    C_v=U p_v U^*,  Dom(C_v)=U Dom(p_v).

They are self-adjoint, strongly commute, and possess a common core U times trigonometric polynomials with finite-spin vector coefficients. Their positive master operator M_clock=U(sum p_v^2)U^* is self-adjoint. Its exact gap above the kernel is hbar^2 (for the chosen 2pi-periodic, dimensionless clocks). Its kernel is

    ker M_clock = {theta -> W(theta) a : a in H}.

The map J:a->W(theta)a is an isometry and J^*J=I by Haar normalization. Every C_v J a=0, all output components, on the stated common domain. This is the entire joint kernel because the only zero Fourier mode of all p_v is the constant one. On differentiable patches C_v=-i*hbar partial_v+B_v with B_v=i*hbar (partial_v W) W^*. Where a derivative exists, the Maurer-Cartan identity is exact. The unitary-conjugation definition, not an unproved globally bounded differential potential, controls the domains. At the reference slice the vertical generator has the original H_v action on all finite-spin seeds by section 3. The clock is an added degree of freedom, not yet a calibrated physical proper time derived from the old spin observable.

For a in H_8 the same history lies in the domains of all original H_v on each clock slice, and J_L:a->W_L(theta)a converges uniformly in those graph norms. The new finite-spin clock constraints C_v,L=U_L p_v U_L^* satisfy C_v,L J_L=0 exactly, not only projected onto the first output layer. This is a genuinely convergent sequence of solutions of the EXPLICITLY MODIFIED clock constraints. It is different from V61's anchored recursion H_v F=0 on the original Hilbert space.

V19 covariance transforms H_v by the sign of the axis permutation and the permutation of roots. Let the corresponding group act on the added clock coordinates by that same signed permutation. The function rho and f_M are invariant; W(g theta)=U_g W(theta) U_g^*. Hence J is exactly equivariant for all 384 graph automorphisms, and an invariant anchor gives an invariant history under the combined graph/clock action. All 243 invariant all-half directions counted in V26 embed isometrically as independent normalizable exact solutions of the extended constraints. No claim that they solve the original H_v constraints at a fixed clock. In fact H_v a is nonzero for every nonzero all-half a by the selected KKV lower bound, so this distinction cannot be erased.

## 5. Nontrivial conditional spin geometry from the original KKV transition

Let T be the 96 selected KKV output spin sectors of V19/V26, disjoint from the all-half anchor P0. The spin-label observable Tspin=sum_e s_e has values 32 and 40 on the two cuts. Define the original scalar flux observable

    gbar=(1/48) sum_v sum_{e incident to v} j_e(j_e+1)
        =(1/96) sum_e s_e(s_e+2).

Then P0 gbar P0=P0, and P_T gbar P_T=(23/16)P_T, exactly for all 96 sectors. The script enumerates all 192 root-sector transitions. Unlike V26's arbitrary nullspace padding, here the actual clock evolution creates the amplitude of the second cut from the first. For any normalized all-half a and a single small clock t=sin(theta_v), the original root-0/transported 12 selected KKV blocks have singular lower bound s=179/10000 (inherited V12/V16 enclosure with V19 covariance). Consequently

    ||P_T H_v a|| >= sqrt(12) s,
    P_T W(theta)a = -i(t/hbar) P_T H_v a + o(|t|),
    Prob(T | theta) >= 3 s^2 (t/hbar)^2

for sufficiently small nonzero t. The anchor probability is also positive by continuity. The lower bound coefficient is exactly 96123/100000000. Both conditional scalar geometry outcomes are therefore realized on the same normalizable extended physical history with nonzero probabilities. This is a dynamical generation of the selected spin branches; it does not say that the full unconditional expectation of gbar is increasing, that Tspin is monotone, or that the full tensor metric is determined by gbar. No omitted outputs are set to zero in this proof. The quantitative small-t neighborhood is not a calibrated physical interval. On the selected branches the prior V26 nondegeneracy of the directional mean flux at the marked roots is unchanged (the local spin assignments are the same). This does not imply global physical metric nondegeneracy at all clocks.

## 6. Relation to V21 hypersurface algebra

On the supplied reference space of smooth spacelike embeddings in a common Lorentzian geometry, V21 proves the exact deformation derivation identities on local jet functionals. Let Q_A=-i*hbar delta_A on that reference algebra, including the metric-dependent shift as the corresponding vector field. Define its conjugate on sections W(t(X))F[X] by Qtilde_A(W F)=W Q_A F. The three HH/DD/DH identities are preserved identically on this transported algebraic domain, since multiplication by the reference inverse metric commutes with W. Unlike V21's formal original-word exponential, W is now a genuine convergent all-spin unitary; its reference-slice vertical part on a finite-spin seed is the unchanged H_v. This is a well-defined algebraic lift of an externally specified embedding algebra, not a self-adjoint representation of physical continuum gravity on a derived metric Hilbert space. The spin flux metric is an independent, generally noncommuting operator. Its identification with that reference embedding metric, physical continuum spatial D, continuum graph refinement, and a derivation of HDA from the original constraints remain open. Abelian clock constraints alone are not HDA.

## 7. Why the original V61 convergence cannot be inferred: exact symmetric counterexample

Take a bounded self-adjoint Jacobi operator on l2(N0), off-diagonal coefficients a_n>0, no diagonal. Hx=0 and x_0=1 imply x_1=0 and x_(2k+2)=-(a_(2k)/a_(2k+1))x_(2k), all odd coordinates zero. Make the first 24 bonds identical, a_0=...=a_23=1. Beyond this choose a_(2k)=r, a_(2k+1)=1. For r=1/2 the unique solution is square summable even with any polynomial weight; its ordinary squared norm is 12+1/(1-r^2)=40/3. For r=1 or 2 it is not square summable. The first anchor return map is surjective in every case, and an arbitrarily long identical finite prefix can be used. This is a strict example even with bounded symmetric, banded operators, not a no-go for the actual BQG tail. Finite row certificates plus finite shift width and upper bounds do not provide a uniform right-inverse lower bound on the whole V61 sequence. The original V61 weighted summability condition must be separately established on the unchanged operators, or a modified physical theory must be explicitly accepted. This example explains why a finite number of additional inverse passes cannot be asserted to close the original proof without a tail theorem.

## 8. Reproduction and scope

Run `OPENBLAS_NUM_THREADS=1 python verify.py` with NumPy/SciPy. The verifier uses the 216-entry dyadic sparse center from V26, checks its exact integer checksums and inherited radius bound, verifies 56,430 rational damping inequalities over the tested shells, the word-count constant and shift bound, 256 arithmetic matching thresholds (not 256 actual full-PW products), 192 selected target assignments, and the finite Jacobi counterexamples. The exact all-order results are analytic proofs above, not extrapolations of these tests. On a 128-dimensional two-sector control built from the actual recovered 64x64 KKV center and its transported endpoint amplitude, it evaluates single-clock transition probabilities and a two-clock noncommuting history. Numerically the original selected block's smallest singular value is 0.0219095131; the restricted generator commutator Frobenius norm is 0.1579892363, unitarity error 1.58e-15, two clock-constraint vector residuals 2.78e-18 and 1.04e-17, finite-difference connection curvature defect 2.48e-10. These are restricted regressions, not full PW amplitudes or physical HDA checks. The inherited singular bound 0.0179 and interval/covariance assumptions are not independently re-certified here. Original full output amplitudes outside the selected blocks were not computed. All 58 entries of the local V19–V26 SHA manifests verified; no GitHub changes.

Sources (pinned repository sources and local predecessors):
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/26cb442d9d4641faf1019f49658b37ca7b724a10/research/relational_ghost_geometry/v60/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/7b727a734fdcf6d05aa31604762eb53a376119f1/research/relational_ghost_geometry/v61/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/ed57e80355/research/hidden_dimensions/v4/deps/bqg_v50/reconstruct_open_E.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/ed57e80355/research/hidden_dimensions/v4/deps/bqg_v55/factor_open.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/ed57e80355/research/hidden_dimensions/v4/deps/bqg_v56/targeted_mixed_B.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/tree/4020aab0ae/research/hidden_dimensions/original_archives (V12 original ZIP blob bbc4ecc182fab5419316612438b850054f444b76; compact derived sparse center included, not the full original ZIP)
- Local Reverse V19, V21, V22, V26.
