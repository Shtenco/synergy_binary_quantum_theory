# BQG Reverse Core V7 — exact local cubic inductive limit and canonical continuum reconstruction

## Scope and inputs

V6 is the reconstructed finite SO(5) vector-link K5 model, not the original full Peter–Weyl operator. V7 introduces explicit graph gluing and refinement maps. The continuum reconstruction in section 5 introduces canonical smooth metric and field variables separately; it is not a theorem identifying these variables with the graph inductive limit. The full microscopic quantum HDA and physical graviton pole are not established. All finite matrix calculations below use the actual local two-mode spectral-filter variant of V6. No numerical eigenvalue threshold is used for rank or gap.

## 1. Cell master

Let H be the 140-dimensional Hilbert space with the V6 positive diagonal metric D (the rational matrices of G are skew-adjoint after removal of the common imaginary factor). Define M=sum_v G_v^* G_v. Exact rational calculation gives rank M=137 and K=ker M=span{Z,d1,d2}, with normalized basis understood. The unnormalized basis Gram is diag(57344/9,1,928); the spin masks of the three vectors are pairwise disjoint. Write P_K, P_Z and P_d=P_K-P_Z for the orthogonal projectors. Each of the five original active-volume projectors V_v satisfies V_v P_K=P_K V_v=P_Z; their sum restricted to K is 5 P_Z. This dimensionless volume diagnostic is not a continuum volume operator. An independent fraction-free Sylvester test on D(M+P_K-10^-6 I) verifies all 140 leading principal minors positive. Therefore M restricted to K-perp is strictly greater than 10^-6 I.

## 2. Gluing and infinite-volume theorem

For any finite graph Gamma take H_Gamma=H^(tensor |Gamma|), and define

    M_Gamma=sum_i M_i + sum_{ij in E(Gamma)} P_d,i P_d,j.

These positive terms commute: M P_d=P_d M=0. Their common eigenbasis is a product of cell eigenvectors, chosen to include the three basis vectors of K. Zero energy requires each cell in K and no adjacent pair of d labels. Thus the kernel has an orthonormal basis of independent sets S of Gamma with two labels at each occupied vertex and Z elsewhere. Its dimension is sum_S 2^|S|; the smallest nonzero eigenvalue is at least min(1,10^-6). For a path of n cells the recurrence is D_n=D_(n-1)+2D_(n-2), D_0=1,D_1=3, giving (2^(n+2)-(-1)^n)/3. Exact counts: 177 on Q3, 15937 on Q4. For a perfect matching, on every matched edge at least one cell is Z, so sum of all five-node active-volume indicators is at least (5/2)|Gamma| on the physical subspace.

For an infinite locally finite graph, use the incomplete tensor product with reference Z. The orthonormal basis consists of finite departures from Z in a simultaneous eigenbasis of M,P_d. The master is the self-adjoint multiplication operator by the sum of nonnegative cell and edge eigenvalues, with domain of square-summable energy-weighted coefficients. It is densely defined; every finite-departure basis vector has finite energy by local finiteness. Its kernel is the closed span of the finite labeled independent sets. The gap remains at least 10^-6 and the kernel is infinite-dimensional on any infinite graph. Finite exhaustions with Z padding intertwine the master and projectors when all previously present edges are retained.

## 3. Exact refinements

First, for normalized Z and x orthogonal to Z, define J_4 Z=Z^4 and J_4 x=(1/2) sum_{a=1}^4 Z^(a-1) tensor x tensor Z^(4-a). Orthogonality of the excitation positions gives J_4^*J_4=I. For any A with AZ=A^*Z=0, sum_a A_a J_4=J_4 A. This applies to the five G_v, M and P_d. Four descendants form a clique; coarse adjacent blocks are joined by all 16 cross edges. All intra-block penalties annihilate the image, and the cross sum intertwines with P_d tensor P_d. Thus M_fine J=J M_coarse exactly. This first graph refinement has growing degree and is superseded below.

### Bounded-degree local 1->27 cubic refinement

Take an ordinary open cubic grid with even side L, and replace each site by a 3x3x3 cube, giving the ordinary grid of side 3L. Retain all internal edges and all nine cross-face edges for each adjacent pair of old sites. The six face-center ports are mutually nonadjacent. Let the internal center be c. Define an isometry on the orthogonal decomposition H=span Z plus span{d1,d2} plus K-perp:

    J_27 Z = Z^(tensor 27)
    J_27 d_a = product with d_a at the six ports and Z at the other 21 sites
    J_27 x = product with x at c and Z at the other 26 sites, x in K-perp.

The map is linear on superpositions, not copying an unknown quantum state. Images of the mutually orthogonal input sectors are mutually orthogonal and normalized; on K-perp it preserves every inner product. Since G_v and M annihilate K and preserve K-perp, the sum of the 27 copies intertwines exactly with each cell operator. At every port p, P_d,p J_27=J_27 P_d. At every nonport, P_d,p J_27=0. Hence all 54 internal edge terms annihilate the image. Across each old edge, exactly one of the nine cross-face edges has two port endpoints. Their sum therefore intertwines with the old edge penalty P_d tensor P_d on all inputs, not just physical states. Tensoring the cell maps yields the exact full identity

    M_(3L) J_L = J_L M_L,
    P_(3L) J_L = J_L P_L.

Verification: all five cell operators and M; 216 internal-edge sector tests; 96 cross-face sector-pair tests across six directions; graph sizes L=2,6,18 with 8,216,5832 sites and 12,540,16524 edges. Max degree <=6 at all levels. Perfect matchings exist along one coordinate. All states with arbitrary Z,d1,d2 labels on one checkerboard sublattice and Z on the other are physical, so rank P_L >=3^(L^3/2).

Because M_(3L) is self-adjoint and J_L intertwines, J_L H_L and its orthogonal complement reduce M_(3L). The inductive-limit Hilbert space is the orthogonal direct sum of the initial space and successive complements. Define the positive self-adjoint limit master as the direct sum of the corresponding finite self-adjoint restrictions (domain sum of squared norms of their actions finite). Its kernel is the closure of the union of the embedded kernels. This proves existence, infinite dimension, positive inner product and the uniform gap of the local cubic reconstructed model. No assumption about convergence of unknown high-spin compensation terms is used.

## 4. Reference geometry and dynamical obstruction

Embed grid center i in [0,1]^3 at (i+1/2)/L in each coordinate; refinement sends i to 3i+1. The scaled shortest-path metric is exactly the L1 distance. The embedding is isometric, the union is dense, and the metric completion is the unit cube, with Hausdorff dimension 3 and bi-Lipschitz equivalence to Euclidean distance with constants 1 and sqrt(3). The verifier independently checks 928 center-to-center distances. This is a local reference spatial geometry introduced by the chosen refinement, not an emergent dynamical operator q. Matching gives a lower bound 1/2 on normalized active-volume density, and upper bound 1.

A genuine remaining obstruction: all spin-mask-preserving cell operators compress diagonally on K, since Z,d1,d2 have disjoint spin-mask supports. Consequently their compressed commutators vanish and they alone cannot give nondegenerate canonical metric/momentum pairs. For the cubic refinement, sum child P_d compresses to 6 P_d; normalized defect density therefore decreases by 6/27=2/9 each level. For any finite-level embedded physical state the normalized total active volume tends to 1. Since the volume operators are uniformly bounded, this convergence extends in expectation to all inductive-limit physical states by density. Thus this particular volume observable becomes scalar; metric dynamics cannot be inferred from its nondegeneracy. Additional physical collective observables and their symplectic/constraint map must be constructed.

For the actual V6 corrected G matrices, every one of ten off-shell commutators has exact active-edge-number-changing entries (2500 to 2872). E.g., in the rational coordinates [G0,G1] has entry -256 from mask 303 to mask 54 (different edge counts). Therefore a shift consisting exclusively of graph permutations with edge-number-preserving metric coefficients cannot reproduce these brackets. This is a necessary obstruction to that restricted D ansatz, not a no-go for general HDA.

## 5. Reverse canonical continuum completion with the V6 internal potential

Here the smooth 3-manifold, positive dynamical canonical metric q_ij, its momentum pi^ij, and canonical cotangent fields phi^A on CP^139 are explicitly introduced. The target metric h_AB is the Fubini–Study metric of the local V6 Hilbert space. Use a positive scale mu and the actual internal potential U([psi])=mu^2 <psi,(M+P_d)psi>/<psi,psi>. The extra P_d selects the nondegenerate vacuum [Z]. It is a new potential term, not a modification silently ascribed to the original microscopic constraints. M+P_d has rank 139, with unique zero line Z. In a normalized affine chart psi=Z+t x, x perpendicular to Z, U(t)=mu^2 t^2 <x,(M+P_d)x>/(1+t^2<x,x>). The Hessian is positive in every nonzero tangent direction with lower bound 2 mu^2 10^-6 in unit FS convention at Z. Exact rank and symbolic Hessian checked.

Define the matter constraints (compact support or no boundary):

    H_phi[N]=int N [ h^AB p_A p_B/(2 sqrt(q))
                    + sqrt(q)/2 q^ij h_AB partial_i phi^A partial_j phi^B
                    + sqrt(q) U(phi) ]
    D_phi[xi]=int xi^i p_A partial_i phi^A.

Only the derivative-of-lapse terms survive antisymmetrization of the Poisson bracket of two scalar constraints. Functional derivative with respect to p_A is N h^AB p_B/sqrt(q); derivative-of-lapse term of delta H/delta phi^A is -partial_i(N sqrt(q) q^ij h_AB partial_j phi^B). Contracting h_AB h^BC=delta_A^C gives exactly

    {H_phi[N],H_phi[M]}=D_phi[q^ij(N partial_j M-M partial_j N)].

Potential and all undifferentiated-lapse terms cancel. A symbolic arbitrary symmetric 3D inverse metric and arbitrary 2-coordinate target metric verifies the three coefficients; the algebraic argument is dimension independent. D_phi generates Lie transport. Add the canonical metric sector from the registered local two-derivative ADM family with independent coefficient A,B,c. Its earlier exact bracket (see BCQG_IR_UNIVERSALITY_CLOSURE_THEOREM.md at 2b2c9f623544) requires c=1/2, A B=1. The cross brackets between the two sectors cancel in the HH antisymmetrization because H_phi contains no metric momenta or spatial derivatives of q, and the derivative of H_grav with respect to metric momenta is ultralocal in the lapse. The total D generates Lie transport of all fields. Thus the complete classical DD,DH,HH HDA holds off shell in this continuum completion. This is not quantum HDA of the original graph operators.

For A=16 pi G>0, B=(16 pi G)^-1, the metric sector is Einstein–Hilbert plus Lambda, and the internal field has the ordinary covariant sigma-model action with potential U. The constant vacuum [Z] with p=0 has U=0, dU=0 and vanishing stress tensor. The resulting classical metric equation in that vacuum is G_mu_nu+Lambda g_mu_nu=0. In metric TT perturbations the Legendre transform yields (dot h^2-A B (grad h)^2)/(4A), verified symbolically; AB=1 gives two massless metric polarizations in the chosen local ADM model. G and Lambda are not numerically determined. None of this shows that canonical q,pi or the cotangent field dynamics arise from the physical graph limit; that identification, the quantum constraint domains, clock/retarded response and microscopic HDA remain the substantive bridge.

## 6. Reproducibility

Place the included V6 archive next to the four scripts and run:

    python verify_extension.py
    python verify_refinement.py
    python verify_cubic.py
    python verify_continuum.py

All four ran successfully. Source matrices remain in the included original V6 archive; JSON and logs contain the new exact checks. The continuum symbolic check is a verification of the explicitly given continuum construction, not an independent proof of the microscopic limit. SHA256SUMS authenticates the files in this package.
