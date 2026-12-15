# BQG Reverse Core V26 — full anchor-return surjectivity and conditional spin-clock geometry

2026-12-12. Actual fixed-Q4 Peter-Weyl E+KKV V41/V42 declared words, V15 symmetric absolute volume, orientation-corrected Hbar from Reverse V19. No modification of microscopic coefficients. This version proves exact solvability of the **entire first anchor-output layer**, with arbitrary prescribed anchor, and conditional regular evolving flux geometry on a common partially constrained carrier. It does **not** solve all outgoing constraints, prove physical proper time, derive a continuum D, or establish unconditional quantum HDA/GR. Uses the inherited interval enclosure of the V12 amplitude and sigma_min bound in V16, and the exact covariance convention of V19. No new production PW amplitudes outside the archived block.

## 1. Actual block data and the new two-root certificate

Use d=2^16, P0 the all-half spin sector and T the direct sum of 96 distinct overlapping-square targets, with 192 root-target blocks. Every target is reached from P0 by exactly two Hbar roots, the endpoints of its unique shared edge (V19/V22 exact parity check). There are three channels per edge. Each block B_cv is invertible, with singular lower bound s=179/10000 and ten spectator qubits. The active block has dimension 64. The sparse file `kkv_center_sparse.txt` contains all 216 nonzero entries of the 2^-40 rounded center of the original `kkv_interval_matrix.npz` extracted from the pinned V12 ZIP via the GitHub connector, whose blob SHA is bbc4ecc182fab5419316612438b850054f444b76. ZIP and nested NPZ CRC verified during extraction. Integer weighted checksum and sum of squares are independently checked by the verifier; the original ZIP is not included. Radius ceiling squared sum 11676179 and archived sigma_min are inherited inputs. Thus the difference from the true block in Frobenius norm is <3.3e-9. This is an auditable compact derived data file, not the entire original interval matrix.

For the representative edge (0,4) in active order (0,1,2,4,5,6), signed covariance gives B_w=U_t B_v U_s^dagger. In the V19 Hbar convention the translation has sign +1. The source and target recouplings are verified independently in the exact magnetic CG basis. Set S=B_w^-1 B_v. The recovered numerical S almost factorizes as a two-root operator L on qubits (0,4), identity on all others. Crucially we need not assert exact factorization. The rational L is constructed from a partial trace of the numerical solve and rounded to 2^-40. The exact integer residual of B_w L_big-B_v is <1e-8 (measured ~7.09e-12 for the dyadic arrays), and ||L_big||_F<13. The two full recouplings are enclosed entrywise within 2^-40 by signed-radical square comparisons. The bound for the exact B_w versus rounded array is <3.5e-9. Consequently

    ||S-L_big||_F <= (3.3e-9+13*3.5e-9+1e-8)/s < 4e-6.

The other two channels are obtained by swapping axes 2<->8 and 1<->8, fixing both roots. Write the respective two-root source recouplings as A_1,A_2, and let D=(S_0-S_1,S_0-S_2)^T. The dyadic 4D reference D0 is formed with L and rounded exact A_i. For b=(sqrt(3),1,-1,sqrt(3))/sqrt(8) and P=|b><b|, exact positive leading principal minors verify

    D0^dag D0 + (5/2) P_rounded - (12/5) I > 0.

Their decimal values are 1.55049475828, .54036682008, 1.60603529932, .19187001749. The radical rounding and actual relative-block errors give ||D-D0 tensor I||<1.3e-5, ||D0||<10, and ||P-P_rounded||<=4/2^40. Hence, by the norm perturbation inequality, on the full anchor Hilbert space,

    D^dag D+(5/2)P >= (239/100) I.                   (1)

Here P acts on the two root factors only and is a **reference projector in a rigorous inequality**, not a claim that the actual full-block difference kernel is exactly its range. The certificate verifies 8240 signed-radical enclosures and exact integer/rational inequalities, in addition to exact CG and group character checks. By covariance (1) holds for each directed edge with an appropriately transported maximally entangled pair projector. Swapping endpoints is covered by a Q4 translation. These are full relative maps B_w^-1 B_v, not just polar unitaries.

## 2. Monogamy gives exact full row rank without a million-dimensional dense matrix

Let R:T -> (P0 H)^16 be R y=(P0 Hbar_v y)_v. On an input x=(x_v)_v to its adjoint, (R^dag x)_c=B_cv x_v+B_cw x_w=:y_c. For the directed edge v->w, put z_c=B_cw^-1 y_c=S_c x_v+x_w. The difference stack D_vw x_v=(z_0-z_1,z_0-z_2) satisfies

    ||D_vw x_v||^2 <= 3 sum_{c on e} ||z_c||^2
                    <= (3/s^2) sum_{c on e} ||y_c||^2.

The constant 3 is the squared norm of the two-row star difference matrix. For any two distinct neighbours w,u of a root v, the two maximally entangled pair projectors satisfy P_vw P_vu P_vw=P_vw/4, since the reduced density of the shared qubit is I/2. This holds for arbitrary local frames and with spectators. Therefore ||P_vw+P_vu||<=3/2 (standard two-projection inequality). Pair the four neighbours into two pairs: sum_w P_vw <=3I. Summing (1) at a root gives

    sum_w ||D_vw x_v||^2 >= (4*239/100 - (5/2)*3)||x_v||^2
                           = (103/50)||x_v||^2 >= 2||x_v||^2.

Summing over all roots counts each target in the upper bound twice. Thus

    2||x||^2 <= (6/s^2)||R^dag x||^2,
    R R^dag >= (s^2/3) I = 32041/300000000 I.

This proves the exact rank 16d=1,048,576 and nullity (96-16)d=5,242,880 of the selected anchor-return map. The right inverse R^+=R^dag(R R^dag)^-1 has norm <=sqrt(3)/s=96.762614947982. This result uses only the archived original amplitude enclosure and covariance, not an explicitly assembled 6.29M matrix. No claim of an exact zero mode of the full Hbar family.

A new corollary improves V22's history tangent rank: set x_v=c_v psi for an arbitrary normalized all-half psi. Then the Gram of the 16 projected local Hamiltonian tangents, and hence the full centered quantum geometric tensor, is >= (s^2/(3 hbar^2)) I. It has rank 16, not merely >=15. These are local lapse directions, not 16 spacetime coordinates.

## 3. First genuinely anchored layer of the V61 recurrence

For ANY prescribed anchor a in P0 H define C0 a=(P0 Hbar_v a)_v. On the finite-spin domain the outputs are well-defined. Then

    y=-R^+ C0 a,  psi=a+y,
    P0 psi=a,  P0 Hbar_v psi=0 for every root v.

All the first anchor-output rows are solved simultaneously, including the unknown full original anchor-anchor contribution C0. We need not compute C0 to establish solvability; we have not computed the actual correction coordinates. Norm ||y||<=96.762615||C0 a||. For the V61 weight W_s=max(1,max_e s_e)^(13/2), the selected input sectors have max doubled spin 3, so ||W_s y||<=3^(13/2) sqrt(3)/s ||C0 a|| <122179||C0 a||. This is a finite first-step cost estimate for every anchor, not a uniform bound on the infinite tail.

Exact covariance means R is equivariant for the graph group of 384 elements, with sign-twisted root codomain. Its surjectivity persists on invariant parts by averaging; R^+ also intertwines. Compute the invariant anchor multiplicity by the exact S4 [2,2] character of the half-spin singlet and vertex permutation cycles: 243. The invariant twisted row dimension is exactly 2864. The transitive target orbit has stabilizer of size four with exact characters 65536,0,256,256 (computed by local CG recouplings on cycles), so dim T^G=16512 and dim ker(R) intersect T^G=13648. This improves V25's lower bound and proves all these invariant row constraints are independent as well.

Choose an isometric L0:P0^G -> ker(R) intersect T^G (possible since 13648>243). Set F0=I on anchor, F1=-R^+ C0+L0. The summands of F1 are orthogonal, so F1^dag F1>=I. The combined F=(F0,F1) solves every P0 Hbar row exactly, has nonzero components at both cuts for every nonzero reference vector, and is invariant. J=F(F^dag F)^-1/2 is a single isometry with the same projected constraints. This is an existence/construction formula, not an explicit basis for the 243 columns. It is not an off-shell intertwiner for a continuum diffeomorphism generator.

## 4. Relational spin-clock candidate and nonconstant geometry on that same carrier

Use the actual gauge- and graph-invariant observable Tspin=sum_e s_e (doubled spins), with eigenvalues 32 on P0 and 40 on the selected T. This is an internal clock *candidate*; its eigenvalues are not assumed to be proper time. For actual Hbar,

    P_T [Tspin,Hbar_v] P0 = 8 P_T Hbar_v P0.

By the V19 block lower bounds the stacked projected commutator norm is >=sqrt(1537968/390625)=1.98423740515 on a normalized all-half seed. This shows the clock observable does not commute with the microscopic generator, before imposing all constraints. The invariant conditional means of the spatial flux Gram in the common three-direction quotient are exactly I_3 at 32 and (23/16) I_3 at 40. Proof: on either invariant conditioned cut, translation and vertex stabilizer force isotropic compression and Gauss closure; the coefficient is (1/48) times the total vertex Casimir sum (48 and 69). Both conditional probabilities are nonzero for the F,J above. The metric changes by 7/16. This is not physical clock calibration and is not a derivation of Lorentzian propagation.

One can also condition on the spin-sector label at Tspin=40, which relationally marks the unique doubled-spin-3 edge and its two root vertices. Since the 96 sectors are transitive and the T component invariant and nonzero, every sector has equal nonzero probability. The two roots each carry the local spins (3,2,2,1) up to permutation. On the common spatial quotient, G has five positive eigenvalues >1/4 and one zero direction as an operator on direction tensor intertwiner. The normalized null vector reshaped as a 4x2 matrix K has exact squared Schmidt coefficients 17/27,10/27 (three choices of pattern verified directly in `verify_clock.py`). For ANY product of a unit spatial test direction and an arbitrary pure local intertwiner state, squared overlap with this null vector is <=17/27. By convexity the same holds for arbitrary mixed local states, including spectator entanglement. Therefore the **conditional mean spatial form**, not the full operator on direction tensor state, is bounded below by

    (1/4)(1-17/27) I_3 = (5/54) I_3.

Furthermore its trace on the quotient is 17/2 from the four Casimirs. For the largest-spin leg, the diagonal differs from the isotropic value by 15/4-17/8=13/8, and the squared projection of its unit direction to the spatial quotient is 3/4. Its tracefree anisotropy operator norm is >=13/6. Thus resolving a history branch produces a strictly regular anisotropic relative geometry even though the unconditional group-invariant means are isotropic. Neither branch reference labels nor clock eigenvalues are independent continuum coordinates; no physical dynamics/shape matching across adjacent roots is asserted.

## 5. Reverse stepwise completion and the unresolved infinite problem

The first stage of the V61 weighted affine recursion is now feasible for arbitrary anchored columns, with an explicit bound. For subsequent stages enumerate complete output-spin row batches (all input preimages, since each fixed holonomy word has finite spin bandwidth). In weighted coordinates phi=W_s psi, impose anchor P0 phi=a and all rows accumulated so far. Let phi_n be minimum-norm solution, P_n projector to the homogeneous previous-row-and-anchor kernel, T_{n+1} the new weighted row operator, d_n=T_{n+1} phi_n. The exact minimal correction is

    phi_(n+1)=phi_n-P_n T_(n+1)^dag (T_(n+1)P_n T_(n+1)^dag)^+ d_n.

The next stage is feasible iff d_n lies in the range of that Gram; norm-square increase is d_n^dag Gram^+ d_n. All stages feasible plus finite sum of increases is necessary and sufficient for the weighted anchored weak solution; under the V61 moment-13 domain proof the H_v equations then hold in the specified closed minimal domain. The new certificate proves the first complete anchor batch, but does not estimate subsequent projected Grams after removing previous rows. A bound for an unprojected first batch does not bound these later Schur complements. Independent continuum D rows and compatible metric action are still missing; the finite graph invariant condition cannot replace them.

Do not infer a physical clock simply from the spin increment. On a fully constrained normalizable vector psi in the common operator domain, the expectation of [H_v,P] vanishes for a finite spin-cut projector P, since both terms pair with H_v psi=0 and P psi belongs to the finite-spin domain. Thus a net monotonic probability current across every cut is not a consequence of the stationary constraints. Conditional histories can still have nontrivial phases and relational observables (V17/V21 and the repository's C8 clock example). Physical positive-frequency selection/inner product and clock normalization need to be derived. The conditional metric results here do not replace the off-shell HH, DH and DD identities on a common domain. No continuum HDA or Einstein theorem claimed.

## 6. Reproduction and provenance

Run `OPENBLAS_NUM_THREADS=1 python verify_return.py`, then `python verify_clock.py` (Python, NumPy, SymPy). Both completed successfully. `explore.py` is a numerical diagnostic, not used as a rank certificate (SciPy optional). `results.json`, `clock_results.json` and logs record the certified inequalities, characters and exact local regressions. 48 SHA entries of V19-V25 verified separately. Original archive interval radius sum and lower singular bound retained as premises; no new full KKV calculation, no full-outgoing physical basis, no production refinement or GitHub write. Only the derived sparse dyadic center is bundled.

- https://github.com/Shtenco/synergy_binary_quantum_theory/tree/4020aab0ae/research/hidden_dimensions/original_archives
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/907c6950a1/research/hidden_dimensions/v12/bqg_v12/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/bf8b6781fd/research/hidden_dimensions/v16/bqg_v16/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/7b727a734f/research/relational_ghost_geometry/v61/README.md
- Local Reverse V19,V22,V23,V24,V25; main Reverse V17: https://github.com/Shtenco/synergy_binary_quantum_theory/blob/86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9/README.md
