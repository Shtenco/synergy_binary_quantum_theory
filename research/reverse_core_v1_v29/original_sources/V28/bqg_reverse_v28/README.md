# BQG Reverse Core V28 — exact compact reformulation of the unchanged V61 constraints

2026-12-12. **Unchanged fixed-Q4 Peter–Weyl E+KKV candidate. No physical equivalence of the V27 clock extension, no proof of a nonzero original regular kernel, and no unconditional physical HDA claimed.** This note proves an exact computational reduction, with a convergent finite-matrix scheme, for the infinite original weighted anchor problem. It distinguishes convergence of the method from positivity of its limit. The model conventions and inherited certificates are those of V19, V26, V27 and historical V60–V61. We do not claim that all of the optimized historical blocks have been independently rederived from the complete production words.

## 1. Contradiction to direct initial-slice equivalence

Let P0 be the all-half sector. In V27 every a in H yields the extended solution J a(theta)=W(theta)a; W(0)=I. In the unchanged original equations the 12 certified blocks per root have disjoint target spin assignments and singular lower bound s=179/10000. For a in P0 H, each root thus satisfies ||H_v a||^2 >= 12 s^2 ||a||^2 and the sum over 16 roots is >=192 s^2 ||a||^2=96123/1562500 ||a||^2. This uses the archived interval bound and V19 signed covariance as inherited premises. If evaluating the V27 physical state at theta=0 were an intertwiner into the original kernel, a would be annihilated by all H_v, a contradiction for every nonzero a in P0 H. In particular, any identification preserving that sharp initial all-half measurement for such states fails. This rules out the proposed slice identification, not every possible nonlocal physical equivalence or a separately derived relational reduction. The V27 clocks have not been shown to be original gauge or matter degrees of freedom.

## 2. An exact compact reformulation, not a new Hamiltonian

Write H=direct sum H_m where m is maximal doubled spin, each shell finite dimensional. Set w_m=max(1,m), D=w^(13/2), F=w^(-2). In the whole Hilbert direct sum define the 16-component map A by A_v=F H_v D^(-1) initially on finite-spin vectors, and extend as below. H_v are the unchanged formally symmetric word operators. This multiplication is solely preconditioning of the constraint equations, not an interpretation of A_v as a self-adjoint Hamiltonian. D^-1:H->H_13/2 is an isometric isomorphism for the specified weighted norm. F is injective. Row finiteness makes each coefficient of A phi well-defined and identical to the weighted original row. Hence A phi=0 iff psi=D^-1 phi satisfies EVERY original weak row. V60's cutoff/domain proof (reviewed below) puts any such psi in the kernels of the closed minimal original H_v. Conversely a solution of all closed minimal H_v in H_13/2 gives A phi=0. Thus ker A is exactly equivalent to the original regular common kernel, with the weighted norm; this is NOT a classification of original zero modes outside that weighted class. It is not a unitary equivalence in the original unweighted physical scalar product.

The domain point is essential: for a Lipschitz spin cutoff f_R equal to 1 on m<=R and 0 on m>=2R, the finite bandwidth and O(m^15/2) shell bound give ||[H_v,f_R]psi|| <= C' R^13/2 ||P_[R-18,2R+18] psi||. The moment-13 assumption makes this tend to zero, and f_R psi tends to psi. Since H_v psi vanishes rowwise, H_v f_R psi tends to zero in the original Hilbert norm; closure of the minimal operator then contains psi with H_v psi=0. We do not assume H_v psi exists for arbitrary psi in the weighted space before imposing the rows.

The V27 word estimate is ||P_n H_v P_m|| <= C(m+18)^15/2, C=10^9, zero if |m-n|>18. For w=w_m,z=w_n, the A_v block norm is at most C z^-2 w^-13/2 (m+18)^15/2 <= C 19^10/w. Indeed m+18<=19w and z>=w/19. A shell diagonal has norm the supremum of its blocks. Summation of 37 shell diagonals and stacking 16 roots gives ||A||<=K=148 C 19^10=907397806154548000000000. Let Q_L be the projection in the 16-component output onto shells n<=L. If n>L, m>L-18. For L>=54, m>=37, n>=m/2 and m+18<=3m/2, so each tail block norm <=4 C (3/2)^15/2/m <104 C/m. Therefore

    ||A-Q_L A|| <= 15392000000000/(L-18), L>=54.

Q_L A is finite rank and depends only on input shells <=L+18, with ALL preimages retained. Thus A is compact. This is an analytic coefficient bound for the actual declared words, conservative and not a measured high-spin decay law. It applies without truncating intermediate holonomy states. No damping term is added to the original equations. The moment-13 class is exactly V61's class.

## 3. Exact monotone finite matrix sequence for the V61 limit

Let W:C^d->P0 H be any isometric anchor (d=3 for the V46 code or d=243 for the invariant anchor, or the whole all-half sector). D^-1 W=W. Put A_L=Q_L A, M_L=A_L^* A_L, M=A^* A. For lambda>0 define

    R_L(lambda)=(I+lambda M_L)^-1,
    G_L(lambda)=W^* R_L(lambda) W.

This is a finite-matrix computation on inputs <=L+18; its extension on higher shells is the identity. M_L increases in positive order with L and converges in norm to M. For fixed lambda R_L decreases to R(lambda)=(I+lambda M)^-1 in norm. As lambda increases, R(lambda) decreases strongly to P_ker A by spectral calculus. Because W has finite rank, the compressed limit is in matrix norm. For ANY monotonically increasing L_k,lambda_k both tending to infinity,

    G_Lk(lambda_k) decreases to G=W^* P_ker A W.

Proof: each member dominates G, and for each fixed L,lambda every sufficiently late member is <=G_L(lambda). Take first L->infinity and then lambda->infinity in the quadratic forms. Finite anchor dimension converts pointwise monotone convergence to norm convergence. This proof does not require a spectral gap, a uniform smallest singular value, or an interchange of uncontrolled limits.

Quantitative finite-L error at fixed lambda: form the bounded self-adjoint dilation S(A)=[[0,A^*],[A,0]] on input plus output. The input diagonal block of (I+i sqrt(lambda) S(A))^-1 is R(lambda). Both resolvents have norm <=1. The resolvent identity and ||S(A)-S(A_L)||=||A-A_L|| imply

    0 <= G_L(lambda)-G(lambda),
    ||G_L(lambda)-G(lambda)|| <= sqrt(lambda) 15392000000000/(L-18).

The second inequality is an upper bound on the finite-cutoff error for the regularized matrix, not the error to G. For example lambda=L gives asymptotic O(L^-1/2) control of that part. Constants are very large, so this does not make the full finite matrices computationally small.

The exact solution of the original weighted anchor problem is now an iff: all d regular anchor directions survive iff lambda_min(G)>0, equivalently inf_k lambda_min(G_Lk(lambda_k))>0. Since the finite matrices are upper bounds on the limit, a finite positive eigenvalue is NOT evidence of a certified positive lower bound. This is the same original question as V61, now a monotone compact spectral calculation with controlled full-input truncation. The infinite row matrices have NOT been computed in this pass. No claim of convergence of the original correction *vectors* unless the anchor limit is positive.

## 4. Exact regularized reverse correction and spectral tail theorem

For any finite L and lambda the minimum of ||phi||^2+lambda||A_L phi||^2 subject to W^*phi=a is uniquely attained at

    phi_L,lambda=R_L(lambda) W G_L(lambda)^-1 a,
    minimum cost=a^* G_L(lambda)^-1 a.

Proof by the weighted normal equations: (I+lambda M_L) phi is in range W, solve the anchor equation. The inverse exists because R_L is strictly positive. If G>0, these minimum costs are uniformly bounded by a^*G^-1 a. The minimizers converge strongly to the minimum-norm exact solution P_ker(A) W G^-1 a: strong monotone convergence of the resolvents (deduced by the same order sandwich on all vectors) and norm convergence of G_L^-1 suffice. If G is singular, the costs diverge for any anchor having a component outside range G, by Cauchy-Schwarz with a null vector of G. Thus no artificial choice of a regularization can turn a zero limit into a regular anchored solution. This is also an exact reverse construction of the minimum solution if the original convergence is established.

A more local spectral criterion avoids insisting on uniform inverses of an infinite compact map. Write phi=W a+y, y orthogonal to W, B=A restricted to W^perp, b=A W a. The remaining equation is B y=-b. Let K_B=B B^*, mu_a(E)=<b,E_KB(E)b>. By polar decomposition and spectral calculus, the minimum norm y exists exactly when

    mu_a({0})=0 and integral_(0,infinity) t^-1 d mu_a(t)<infinity.

Indeed a solution of B y=-b gives a solution of K_B^(1/2) z=-b with minimum norm, and conversely polar transport gives y. The norm-square of the minimum correction is that inverse moment. Tikhonov y_epsilon=-B^*(K_B+epsilon I)^-1 b gives norm-square integral t/(t+epsilon)^2 d mu_a(t), and residual norm-square integral epsilon^2/(t+epsilon)^2 d mu_a(t). These formulas separate feasibility from normalizability. They apply to the entire unchanged weighted family, not only the 192 blocks. In particular, an explicit sufficient estimate for all anchor directions would be

    mu_a([0,t]) <= C0 ||a||^2 t^(1+alpha), 0<t<=t0, alpha>0.

On dyadic intervals (t0 2^(-k-1),t0 2^-k] the inverse moment is bounded by 2 C0 ||a||^2 t0^alpha 2^(-alpha k). Sum the geometric series and add the contribution above t0 (<=||b||^2/t0). This proves the sufficient finite cost bound, including zero atom exclusion. No such spectral estimate for the actual full original B is established by the available archived blocks. It is not enough to fit a power law to finite truncations. If the estimate were proved, it would bound all subsequent V61 orthogonal corrections at once. No independent continuum D operator is manufactured here.

## 5. Actual original amplitude witness and two explicit finite controls

The 216-entry sparse 2^-40 rounded center is copied unchanged from V27/V26; the original V12 archive blob is bbc4ecc182fab5419316612438b850054f444b76. Checksum/radius and sigma_min premises retained; no new full production amplitude calculations. For any a in the all-half sector, ||A a||^2 >=192 s^2/81 ||a||^2=32041/42187500 ||a||^2 from the selected outputs (m=3, output weight 1/9). If phi in ker A, writing phi=a+y with a=P0 phi gives ||y||>=sqrt(32041/42187500)||a||/K. Consequently W^*P_ker A W <= (1+(32041/42187500)/K^2)^-1 I, strictly below I. The deficit is extremely small (~9.224e-52) with the conservative bound, not a proof that G vanishes or a useful practical normalization estimate. This demonstrates that even in the exactly equivalent weighted reformulation the anchor cannot remain an undressed solution.

To test the spectral algorithm, explicitly restrict to a 128D two-sector control, using the actual B and its translated endpoint Bw from the original archived block, and add a separate deliberately constructed 192D three-sector control with a compensating copy of each same B_v. Let H_v^(2)=[[0,B_v^*],[B_v,0]], and H_v^(3)=[[0,B_v^*,0],[B_v,0,B_v],[0,B_v^*,0]]. The second introduces a new input sector of weight 2. They have exactly the same first action on the anchor; the two-sector control has no kernel, while the three-sector control has exact vectors (a,0,-a). These are NOT two completions verified to meet all BQG graph, spin, or production constraints; they only illustrate the logical insufficiency of knowing the original selected amplitudes to infer the full spectral limit.

For weighted preconditioning, set Z=(B^*B+Bw^*Bw)/81, with numerical eigenvalues in [1.97541878464e-5,7.32559290092e-4]. The two compressed resolvents have scalar spectral functions 1/(1+lambda z) and p+(1-p)/(1+lambda(1+2^-13)z), respectively, p=1/8193. Their limits are 0 and exactly p. Direct finite matrix calculations agree to 1.34e-15; the minimum cost identity also passes. These regression values are about the specified controls only; they do not measure the limit G of the actual full theory. A finite low-spin certificate and all-order formal history agreement do not decide an infinite kernel.

## 6. Consequence for HDA and honest stopping point

Even proving G>0 for the unchanged constraints would solve only the regular anchored normal kernel. Constraints vanish on physical vectors, so their commutators on a common invariant physical kernel cannot determine the off-shell structure functions of HDA. The nondegenerate conditional geometry from V24/V26 and the nine-direction optical theorem V17 would still require physical metric transport, a continuum D on a common domain, and controlled off-shell HH,DH,DD brackets. No arbitrary reference metric, new clock variables, or altered high-spin dynamics are used to declare those obligations complete.

The new result closes the mathematical convergence of a finite computation of the original anchor projection, not the sign of its limit. No finite collection of prior lower-spin certificates, norm upper bounds, or contradiction argument using those alone has established positivity of G. In particular, V27's original-slice equivalence is false. A genuine unconditional proof of the whole BQG theory is not obtained.

Reproduce: `OPENBLAS_NUM_THREADS=1 python verify.py` (NumPy). 150086 exact integer scalar inequality checks plus 10 exact geometric-series checks and six finite control solves. Prior manifests V19–V27: 64 entries verified. No GitHub writes. Sources:
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/26cb442d9d4641faf1019f49658b37ca7b724a10/research/relational_ghost_geometry/v60/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/7b727a734fdcf6d05aa31604762eb53a376119f1/research/relational_ghost_geometry/v61/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/tree/4020aab0ae/research/hidden_dimensions/original_archives
- Local V19, V26, V27 proofs and interval premises; V17 main optical result: https://github.com/Shtenco/synergy_binary_quantum_theory/blob/86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9/README.md
