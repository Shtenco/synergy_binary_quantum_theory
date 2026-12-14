# OMEGA II — exact common constraint master and Q4 spectral obstruction

14 December 2026. Baseline main a89c5fb61c8dd48ec0cccd8d08145068fb52015c. Original V18 finite SO(5) K5 diagnostic and V19/V26/V28/V29 fixed-Q4 Peter–Weyl word model remain distinct. No coefficients, scales, or physical inputs are fitted. The compactification is a weighted constraint-equation reformulation, not a physical energy Hamiltonian. No claim of continuum HDA, physical SM gauge dynamics, masses, or Lorentz-restoring interacting RG.

## 1. Reproduction and exact finite common kernel of V18

Extract the eleven archived V18–V28 ZIPs from the existing published monolith using its embedded AST literal, verifying the SHA256 of each blob, CRC and all 89 internal manifest records. Seven embedded V29 source/text hashes are verified separately. No execution of the monolith is necessary. The V18 archive and V26 sparse center are unchanged. Both new computational results reproduced byte-for-byte from these embedded inputs.

Write D for the positive diagonal Gauss metric, A_v=D^{-1}(raw_v+raw_v^T) for the original rational nodes; the orthonormal H_v is 2 sqrt(2) times the corresponding A_v. Define M=sum_v A_v^2, and L the stack of all A_v. The identity D M=L^T diag(D,...,D)L proves positivity and equality of kernels. Exact QQ rank gives rank M=137, joint kernel dimension 3, unlike the kernel dimension 22 of one uniform sum. The D-orthogonal kernel projector K is computed from a rational nullspace basis. S=(M+K)^(-1)-K satisfies MS=SM=I-K, SK=KS=0. Exact infinity norm yields the nonzero M spectral lower bound 161472/8761. This is a master-constraint gap in scaled squared units, not an energy gap.

For original Q dimension 108 and P dimension 32, partition M into Q block D_Qmaster, P block A, and off-diagonal blocks B,C. The Q block has rank 106 and nullity 2; its inverse on its range has row-norm bound 8761/161472. Positivity implies that its nullspace decouples from P; explicitly verify K_Q B=0 and C K_Q=0. The exact Schur complement P M P-C S_Q B has rank 31 and kernel dimension 1. Lifting by (-S_Q B x,x) and adjoining the two Q kernel vectors recovers the whole common kernel. Its compressed projector on P is an exact rank-one projector (trace 1), and the other two joint vectors are in Q. Minimal simultaneous reducing hull of P under the five D-self-adjoint nodes has dimensions 32,72,106,122,133,138,138; the orthogonal complement of the final 138D hull has dimension 2. All ranks are exact rational computations. This rules out identifying a 16D physical SM spinor as a subspace of this particular three-dimensional joint kernel; it says nothing by itself about other carriers.

## 2. Stronger local block lower bound for the original Q4 word

Use the unchanged V26 64x64 dyadic rounded center N/2^40 with 216 nonzero entries. The exact integer checksum and squared norm agree with V26. Fraction-free Bareiss elimination verifies all 64 leading principal minors of 10^6 N^T N-441*2^80 I strictly positive. Independently compare its determinant using exact DomainMatrix elimination. Therefore sigma_min(center)>21/1000. The archived squared Frobenius radius bound 11676179/2^80 is less than (4e-9)^2. By the singular value perturbation inequality, sigma_min(true block)>s=2099/100000. This improves the old conservative bound 179/10000, conditional on the inherited interval enclosure and exact word/basis identification. No fresh computation of every underlying KKV amplitude is claimed. Exact covariance transports this bound to any equivalent selected pair of overlapping squares.

## 3. Infinite rank of the actual weighted Q4 operator

Use the unchanged V19 orientation-corrected H_v, with the V28 weighted compact operator A=(F H_v D^{-1})_v, D=w^(13/2), F=w^(-2), w_m=max(1,m) at shell m=max doubled spin. V27's longest declared word uses at most 18 fundamental holonomies, so each edge's doubled spin changes by at most 18. V19's support is the union of six square boundaries at the root; only incident-edge fluxes are nonmultiplicative. For root 0 choose squares along axes (1,2) and (1,4), sharing edge (0,1), whose six vertices are {0,1,2,3,4,5}. The selected target raises the shared edge by 2 and the six other edges by 1. The square pair is uniquely fixed by those shifts, as in V19. Other edges have no endpoint spin shift; possible spur operations occur at root incident edges. The face F with vertices {12,13,14,15} is disjoint from the six vertices and its four edges are outside the entire root word support.

For any integer n>=3 set doubled spins on the four F edges equal to n and every other edge equal to 1. All vertices still have two-dimensional Gauss intertwiner spaces: at the four changed vertices, the two equal high spins couple to channels 0 and 1 in ordinary spin, exactly the same two channels as the pair of spin-half legs. At all other vertices the four half-spin singlet multiplicity is 2. The source sector therefore has dimension 2^16=65536. The selected original block of H_0 is the same true B on the six active intertwiner factors tensored with the identity on ten spectator factors: the specified spin shifts select the same square pair, and the modified face changes neither its active vertex labels nor any root-incident spur. This conclusion follows from the original word locality and spectator factorization premises, not from extrapolating numerical high-spin amplitudes.

Both the source and selected output have shell n. Projection of A onto its root-0 selected output is thus n^(-17/2) B⊗I_1024 (including covariance convention). The chosen outputs for different n are orthogonal, and other input n cannot contribute there since H_0 preserves the four remote edge spins. The min-max characterization of singular values consequently gives, for every integer N>=3,

    lambda_{65536(N-2)}(A* A) >= s^2/N^17 > 0

where positive eigenvalues are ordered decreasingly with multiplicity. Thus A has infinite rank. V28's already proved compactness implies infinitely many positive eigenvalues of A*A tend to zero. The same applies after restricting the input to the orthogonal complement of the all-half anchor (all these sources have n>=3).

## 4. The no-gap result also holds in the Q4-invariant sector

The original automorphism group has order 384. The orbit of a face has 24 members, stabilizer order 16. Enumerating these stabilizer permutations gives vertex-cycle counts: identity 16; 3 elements with 12 cycles, 2 with 10, 6 with 8, 4 with 4. The Gauss fiber is a tensor of sixteen two-dimensional spaces. Each stabilizer action is a vertex permutation followed by local unitary recouplings and phases. The trace absolute value on a permutation cycle is at most 2, since a product of 2x2 unitaries has trace absolute value at most 2. Hence total off-identity trace bound is 3*2^12+2*2^10+6*2^8+4*2^4=15936. Averaging the characters proves at least (65536-15936)/16=3100 invariant fiber directions per n, independent of the uncomputed local phases. By transport to the 24 disjoint face assignments, these become invariant states with component norm 1/sqrt(24) in the original face.

For n>=23, the selected target with high spins on F cannot be reached from another high face F': an edge of F absent from F' would have to change from doubled spin 1 to n, exceeding the 18-holonomy shift bound. For the same face H_0 preserves its spins. Distinct n give orthogonal selected output sectors. Therefore the positive compact master restricted to the original graph-invariant domain satisfies

    lambda_{3100(N-22)} >= s^2/(24*N^17) > 0, N>=23.

The compact master commutes with the invariant projection by V19 covariance and the invariant weights. Hence even the invariant sector, including after removal of the finite-dimensional all-half anchor, has infinite positive rank with eigenvalues accumulating at zero. This is a new analytic obstruction with exact combinatorial and dyadic checks, subject to the stated original amplitude/covariance/compactness premises. The bounds certify existence, not the actual eigenvalues or their asymptotic rate.

## 5. Consequence for Feshbach and the next research gate

For M=A*A or its invariant restriction, removing any finite-dimensional subspace P changes the compact master by finite rank. The Q compression remains infinite rank, so even after deleting its exact zero modes it has no bounded inverse at zero. A uniform positive gap for all nonzero weighted modes is impossible. This statement does NOT establish the spectrum of an unweighted physical Hamiltonian, nor exclude a physical energy gap. A cutoff-dependent reduction or regularized inverse is still possible.

Write W for the original anchor isometry, C=A W, B=A restricted to W^perp. For eta>0 the Schur complement of A*A+eta I on the anchor is exactly eta[I+C*(BB*+eta I)^(-1)C], by the resolvent push-through identity. Thus eta W*(A*A+eta I)^(-1)W=[I+C*(BB*+eta I)^(-1)C]^(-1). The relevant remaining criterion is a uniform bound on the finite-anchor compressed inverse moment, not a uniform inverse for all B. If C C* <= K B B* then the Douglas factorization lemma gives C=B X with ||X||^2<=K, and the anchor projection onto ker A is >= I/(1+K). Conversely an all-anchor regular solution implies such a bounded factorization. The inequality for the full original B is not proved here. No spectral data from an uncomputed PW block are set to zero. This identifies a precise research gate for the V28/V29 regular kernel, after the global gap route has been ruled out.

## Reproduce

From repository root run:

    python research/reverse_core_v1_v29/feshbach_pass2/extract_inputs.py BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py /tmp/bqg_input
    OPENBLAS_NUM_THREADS=1 python research/reverse_core_v1_v29/feshbach_pass2/verify_common_master.py /tmp/bqg_input/V18_INPUT.zip --output V18_COMMON_MASTER.json
    python research/reverse_core_v1_v29/feshbach_pass2/verify_q4_spectator.py /tmp/bqg_input/kkv_center_sparse.txt --output Q4_SPECTATOR.json

Requires Python 3, NumPy, SymPy. All three commands executed and the two reports reproduced byte-for-byte. New Lean source CommonMaster.lean contains algebraic Schur/master lemmas and scalar certificates, not the infinite-dimensional spectral theorem or original full matrix formalization. Separate CI verification is required. Original physical HDA, common Lorentzian spacetime/gauge/mass dynamics, physical scale and full anchor positivity remain open.


Publication note: this report's local reproducibility scripts and original inputs are in BQG_OMEGA_PASS_II_COMMON_MASTER.zip; they are not all mirrored by this commit. The formal module subsequently passed CI 49340493631.
