# BQG Reverse Core V24 - coherent KKV geometry instead of incompatible individual history isometries

Research date 2026-12-12. This pass audits Reverse Core V1-V23, not the differently numbered Hidden Dimensions series. It retains the declared fixed-Q4 V41/V42 Peter-Weyl E+KKV words, coefficients and V15 absolute volume. It does not prove equivalence to a production graph-changing Hamiltonian, a physical common kernel, or continuum quantum HDA.

## 1. Audit trail and scope

Main README pinned at 86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9 (Reverse Core V17). V4-V17 reports were re-read; their original experiments were not all rerun. V2/V3 are recovered from prior conversation summaries only, with original artifacts unavailable. V1's original proof could not be located in available GitHub history or file library. V18-V23 local original manifests contain 52 entries in total, all rechecked. The historical V2 and V3 archives were named bqg_reverse_core_v2_certificate.zip and bqg_reverse_v3_exact_certificate.zip in prior reports, not retrieved here.

| Version | Scope and result | Remaining limitation | Git commit where established report is available |
|---|---|---|---|
| V1 | Original proof not recovered | Unknown | Not established |
| V2 | Infinite kernel of reverse isometric construction, historical report | Original archive not recovered, not full PW | Not established |
| V3 | Common Pachner fixed point t=1/6, two-dimensional symmetric carrier | Original archive not recovered | Not established |
| V4 | Original finite SO(5) K5 Euclidean constraint kernel dimension 39; unique nondegenerate direction | Different regulator from full PW | 18aa6d058bcfd2988ba58b37ab1dc9461a13bcd3 |
| V5 | Specific finite SO(5) E-KKV obstruction; two degenerate zero modes | Not general PW no-go | 98f5722600a029691ad9be630b0d6510e38907c9 |
| V6 | Modified local constraints, 3D exact kernel | Correction chosen by inverse design | 4c6f1aeafeaa8787e33ab566b30fcd0f98833056 |
| V7 | Chosen isometric refinement and infinite kernel, classical ADM continuation | Physical selection of refinement/continuation | b02c8aa8ca7268fc349b0ccaab74d6bd5efe48e9 |
| V8 | Chosen hard-core coherent Fock carrier, canonical metric dictionary | No full nonlinear quantum HDA | 7465ac7ea145d506c8e4ae537897e1355b59612e |
| V9 | Exact DD transport, formal prequantization | Not polarized physical nonlinear quantization | 9b20a15effefeb510af2fe9b2e7ad854ddc50a70 |
| V10 | Finite Weyl normal-bracket identities | Lattice and continuum domains | 331f096bd49cc9f6b987ad376bf05e2130b9d0bc |
| V11 | Free-field CCR deformation algebra | Not full dynamical metric | 5cfcc3bbce02796bb5a52082c22d96e953060f24 |
| V12 | Nonlinear spatial metric covariance at fixed smoothing | Normal dynamics and physical identification | 808212722c9c9d8724a3e8a47ec1fa989dbdac2f |
| V13 | Inverse HH criterion and regulator obstruction | No original physical normal operator | 0dc11d409f3094c706f7858decaeb220a323ba90 |
| V14 | Observer scales and free-field buffer | Chosen reference dynamics | 7c6cb6100fa0b5806868f1a759a43ad00dc50252 |
| V15 | Collective reference network and shared-cone criterion | Physical nonlinear dynamics open | 3483c23038245627bda0749a0155249364234902 |
| V16 | Reference vacuum and spatial nonlinear Ward tests | HH and physical interactions open | e30a5c487e9dfdadf39ede2adfc81741ad21647b |
| V17 | Optical rank 19, Einstein condition given common smooth metric, radial affine clocks | Common physical geometry not derived | 86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9 |
| V18 | Actual finite SO(5) inverse obstruction, route extension leading HH | Different regulator, extension not derived | Local archive |
| V19 | Exact covariance/locality and HH edge-current decomposition for declared Q4 PW words | No physical D identification | Local archive |
| V20 | Fixed-node DH no-go, DD/DH on movable carrier | Extended normal transport missing | Local archive |
| V21 | Formal embedding HDA by pure-gauge multitime lift | Given classical embedding, not physical equivalence | Local archive |
| V22 | At least 15 local history tangents on sharp anchor; exact all-j candidate flux spectrum | Positive information metric not spacetime metric; null normalization chosen | Local archive |
| V23 | Polar compatibility within interval bounds; exact full-form rank obstruction | Only internal orientation transport near flat; raw metric not transported | Local archive |

No transitive proof of original BQG can be formed merely by combining these reports: different extensions and distinct physical/kinematic carriers must be identified by actual intertwining maps.

## 2. New strict full-history no-go using both polar factors

Actual V12 interval-center matrix B (64 x 64, common factor i stripped) retrieved from the original archive at pinned commit 4020aab0aeff5caf987b2dce18304704a8673e00, blob bbc4ecc182fab5419316612438b850054f444b76. Original ZIP/NPZ CRC checks passed. Archive V12/V16 lower singular bound s=179/10000 and Frobenius upper bound b=813/1000 are inherited. For two roots on the shared edge (0,4) the other amplitude is B_w=R_t B R_s^T with the declared V19 orientation-corrected convention. Define S=B_w^{-1} B=P_w^{-1} U_w^* U_v P_v. Construct all three channels by axis covariance, embedded on the common eight active vertices (dimension 256). Numerically the three pair-product traces are 504.26859757108, pair commutator Frobenius norms 65.95586989989. The one-channel involution defects near 1e-13 and joint difference rank 192 are NUMERICAL only; no exact involution or common 64D invariant space asserted.

The new exact dyadic trace check (scale D=2^40) obtains 504 < Tr(S_hat1 S_hat2) < 505. Norms of the active approximate S are <13. Exact integer matrix residual ||B_w_hat S_hat-B_hat||F <1e-8 (actual 1.6649e-12). Radius bound <3.2e-9, center quantization <=64/D, 12288 radical matrix entries enclosed to 1/D. Thus exact B differs from dyadic center by <3.3e-9; exact B_w differs from dyadic triple product by <3.5e-9. Invertibility gives ||S-S_hat||F <(3.3e-9+13*3.5e-9+1e-8)/s <4e-6. For rotated channel add <.01e-6 by exact orthogonal recoupling. Embedding with two spectator qubits doubles Frobenius norms and errors. By Cauchy-Schwarz the trace error is < (8e-6)*26+(26+8e-6)*8.02e-6 <.001. Therefore Tr(S_1 S_2)>503.999, and spectral radius >503.999/256=1.96874609375. By covariance of the channels the same obstruction transfers to the other pairs.

If there were a common positive definite source inner product M and any positive output metrics M_c (independent for each target), with B_v^*M_c B_v = B_w^*M_c B_w = M for every channel, then S_c^*M S_c=M for each channel. S_1 S_2 would be similar to a unitary and |Tr|<=256. Contradiction. Even scalar normalization of the relative transitions cannot help: |det S_c|=1 from covariance, and preservation of positive M would force the scalar to have unit modulus. This excludes the full raw-channel-isometry ansatz, not physical unitarity of a coherent sum, not the full BQG theory. Raw H blocks are not themselves time evolution operators. Relative matrices must not be naively interpreted as geometric parallel transport.

## 3. Constructive exact repair: retain all channels coherently

At a fixed root v, let B_c (c=1,...,12) be the full certified 65536-dimensional KKV blocks from the sharp all-half input to its twelve distinct output sectors, including all spectator factors. The output labels are fixed by the microscopic support, not fitted. Define A=direct_sum_c B_c, M=A^*A=sum_c B_c^*B_c=sum_c P_c^2. By covariance and the certified bound, 12s^2 I <= M <=12b^2 I. In particular M is positive definite. The canonical history isometry is J=A M^{-1/2}, with J^*J=I. Both factors retained: on output branch c, the isometry is U_c P_c M^{-1/2}. This is an exact normalized coherent amplitude embedding; it is not an independently derived physical time-evolution operator or all-root common-kernel solution.

The local flux form on each outgoing branch is the actual Gauss flux Gram G_c, a positive operator on the four direction labels tensored with the local intertwiner and spectators. Common direction u=(1,1,1,1)/2 is in its kernel by Gauss closure. Use the common three-dimensional quotient u^perp (a choice of orthonormal chart only, not a physical embedding). At the root all twelve output branches have spin labels that permute (3,2,2,1) in doubled spins. On u^perp tensor C^2, G_c has rank five and a unique normalized null vector k_c, with Schmidt rank two. Its nonzero eigenvalues all belong to (1/4,7), exactly certified by Sturm counts for polynomial (4x^2-26x+27)(4x^3-42x^2+103x-24)/16. The three branches per shared edge have distinct two-dimensional direction-support planes. Write n_j for unit normal to the jth plane in u^perp. Exact CG calculation establishes ||(n_j^T tensor I) k_i||^2=5/153 for all i != j of the three branches. This is independent of basis gauge on each spin state.

Set F_c=(I tensor B_c)^* G_c (I tensor B_c) on u^perp tensor anchor. Let K_c=ker F_c and P_c^ker its orthogonal projection. B_c invertible implies any z in K_i is (I tensor B_i^{-1})(k_i tensor eta), where eta is a spectator vector. For i!=j, projection on n_j commutes with the inverse in the state factor, and its norm is at least sqrt(5/153)||eta||/b >= (s/b)sqrt(5/153)||z||. Since projection on n_j annihilates K_j, the angle bound holds between K_i,K_j. Also F_c >= (s^2/4)(I-P_c^ker): distance of B_c z to the output kernel is >=s times distance of z to K_c. For a pair, ||P_i^ker P_j^ker|| <=sqrt(1-eps^2) with eps^2=(s/b)^2*5/153. The sum of complementary projections is >= (1-sqrt(1-eps^2)) I >= eps^2 I/2, from the standard two-projection Gram bound. Thus F_i+F_j >= ell I, ell=s^2 eps^2/8=1026625681/1618052112000000000 > 6.3448e-10. Sum all three pairs in each shared-edge group, then all four groups: sum_c F_c >=6 ell I. Normalize with M^{-1/2} in the state factor. The exact coherent compressed spatial form is

    G_eff = (I tensor M^-1/2) (sum_c F_c) (I tensor M^-1/2).

It is positive definite, with ell/(2b^2) I <= G_eff <=7 I. Explicit lower bound 1026625681/2138964572833056000 = 4.799638544925667e-10, independent of unknown detailed phases of these invertible blocks. This is a local unscaled finite-carrier bound, not uniform normalized physical refinement. The same proof works at all 16 roots, by covariance. The direction-space dimension is 3*65536=196608, with no kernel. The 192 root/target checks pass. This repairs the degeneracy of the full local candidate flux form via a coherent compression, rather than trying to perform impossible invertible congruences on separate branches. No individual spin sector or amplitude has been thrown away within the selected twelve channels.

## 4. Local Lorentzian form with explicit branch clock alignment

Under the V22/V23 *candidate* null convention Q_c=G_c-r_c r_c^T tensor I, r_{c,i}=sqrt(j_i(j_i+1)), define the unique shear preserving spatial quotient and normalizing r_c^T L_c(t,x)=t:

    L_c(t,x)=x+u (t-r_c^T x)/(r_c^T u), x in u^perp.

Gauss closure makes u a kernel of G_c. Hence (L_c tensor I)^* Q_c (L_c tensor I) = (-I) direct_sum G_c|u^perp. The coherent pullback by J after these specified branch-dependent clock shears yields (-I) direct_sum G_eff, inertia (196608 positive,65536 negative,0 zero), and any normalized anchor state gives a nondegenerate mean form of signature (-+++). This is an exact local quantum response form on the sharp all-half anchor from the declared flux and KKV data. The branch clock normalization is algebraic; equality with an actual common relational physical time, inter-root shape matching and continuum physical metric are NOT proved. The sum is over selected output blocks, not all words of H, so it is not a physical kernel proof. The physical inner product is not established by the kinematic normalization J. Do not replace the original H by a generator defined solely to close HDA.

## 5. What is now the specific physical proof obligation?

Use the *same* phase-sensitive coherent history embedding on a nested sequence of graphs and on the dressed common physical carrier of the original full E+KKV+D. Include all output preimages, and calculate independent tangential action on reconstructed geometry, not D defined from HH. Compare the microscopic normal/tangential action with the compressed one. For any isometry J and projector P=JJ*, the exact commutator identity on a common domain is

    [J* H_N J, J* H_M J] = J*[H_N,H_M]J - J*H_N(1-P)H_M J + J*H_M(1-P)H_N J.

This separates geometric normalization from leakage. Require both the appropriate microscopic structural-function residual and leakage bounds to vanish under physical refinement; the identity alone does not establish either. Need a common graph-changing family, normalizable common kernel and physical clock, uniform estimates in physical units, actual HH/DD/DH on a common off-shell domain. This is a route combining the V61 weighted anchored correction approach, V19 covariance, V24 coherent response and V17 optical theorem; these are distinct results, and their compatibility is still a research problem. There is no unconditional proof of full BQG in V24.

## Reproduction

1. `python verify_coherent_metric.py` (SymPy) was executed locally and passed, including exact CG null planes, polynomial root counts, all 192 root/channel assignments and rational gap.
2. `python verify_full_transport.py /path/to/bqg_hidden_dimensions_v12_reproducible.zip` reproduces the trace gate with NumPy and exact Python integers. It was syntax checked; the actual original ZIP was not mountable in the local environment. The actual matrix computations and BigInt gates were executed through the GitHub connector/JS runtime. See full_transport_results.json. Archived amplitude intervals and V19 word convention inherited, not recalculated from scratch.
3. Predecessor integrity log confirms 52 manifest entries. V1 missing, V2-V3 historical reports only. V4-V17 README audit, not independent complete reruns. No GitHub mutation performed.

Pinned source archive: https://github.com/Shtenco/synergy_binary_quantum_theory/tree/4020aab0ae/research/hidden_dimensions/original_archives
Pinned Reverse V17: https://github.com/Shtenco/synergy_binary_quantum_theory/blob/86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9/README.md
V12 amplitude report: https://github.com/Shtenco/synergy_binary_quantum_theory/blob/907c6950a1/research/hidden_dimensions/v12/bqg_v12/README.md
V16 bound: https://github.com/Shtenco/synergy_binary_quantum_theory/blob/bf8b6781fd/research/hidden_dimensions/v16/bqg_v16/README.md
V61 kernel recurrence: https://github.com/Shtenco/synergy_binary_quantum_theory/blob/7b727a734f/research/relational_ghost_geometry/v61/README.md
