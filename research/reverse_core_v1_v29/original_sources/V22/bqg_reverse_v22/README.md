# BQG Reverse V22 — history-response rank and exact quantum flux geometry at all equal spins

2026-12-12. Continuation of V19–V21. The unchanged fixed-Q4 V41/V42 Peter–Weyl Lorentzian word candidate H_v = -(2/3) E_v + (16i/9)(L_v-L_v^*), with the V15 symmetric absolute volume, is used for the history response. No SO(5) K5 substitution, no new KKV amplitudes, no modification of microscopic coefficients. The V12/V16 archived interval and norm bounds are imported, not independently re-certified; the V19 signed transport is used with its basis/word conventions. The new all-spin metric theorem is kinematical, at an equal-spin four-valent Gauss vertex, independent of the KKV amplitude certificate. No physical HDA or physical common Lorentzian continuum metric is asserted.

## 1. Actual history tangent: at least fifteen independent directions

For a normalized all-half state psi on Q4 define the tangent map T(c)=sum_v c_v (H_v-<H_v>) psi / hbar (on the finite-spin algebraic domain). The quantum geometric tensor G=T^*T is positive semidefinite. Its imaginary part is <[H_v,H_w]>/(2i hbar^2) and its real part is the Fubini–Study metric of the infinitesimal coherent history family (the real parameter tangent). No physical time interpretation or self-adjoint exponentiation is needed for the algebraic tangent.

The certified overlapping-square output of V12/V16 raises the shared edge's doubled spin from 1 to 3 and the other six edges from 1 to 2. The six-edge parity mask is the symmetric difference of the two squares. The E parity is one square and KKV parity is a symmetric difference of two squares, since the inserted spurs contain two fundamental holonomies, and volume preserves edge spin. Exact enumeration proves that each selected mask belongs to precisely the two roots on the shared edge, even if one allows extra even spin shifts. No E term can contribute. There are 96 different masks, three targets per edge, 192 root/target pairs. All 1536 root-exclusion comparisons pass. This uses parity rather than a bound on the largest endpoint spin shift.

Let P project to these distinct targets. Centering does not affect P T since these targets are orthogonal to the all-half input. For an edge e=(v,w), concatenate its three output blocks, and write (setting hbar=1 for the estimates) P_e T(c)=c_v b_{e,v}+c_w b_{e,w}. With the imported exact lower bound s=179/10000 on each 64x64 active block and Frobenius upper bound b=813/1000, V19's covariance and spectator factorization give

    sqrt(3)*s <= ||b_{e,v}|| <= sqrt(3)*b

for each root and any normalized all-half psi. The operator upper bound on the full tensor product is the active-block operator norm, not the spectator-multiplied Frobenius norm.

If PT(c)=0 and c_r=0 at one vertex, every adjacent c_w must be zero, because its block is injective. Connectedness forces c=0. Thus dim ker PT<=1 over C, and rank G>=15, also for the real tangent metric. This does not assert 15 spacetime dimensions: these are local lapse parameters on a finite spatial graph.

A quantitative bound: fix c_r=0 and let delta=||PT(c)||. At each edge m|c_w|<=||P_e T(c)||+M|c_v|, m=sqrt(3)s, M=sqrt(3)b. Along a shortest path of length d, Cauchy-Schwarz implies |c_w|^2 <= delta^2/m^2 sum_{j=0}^{d-1}(b/s)^{2j}. Summing with the Q4 binomial distance counts yields

    lambda_15(G) >= 3 s^2 / sum_{d=1}^4 binom(4,d) sum_{j=0}^{d-1}(b/s)^(2j) / hbar^2
                  > 1.0923e-13 / hbar^2,

with eigenvalues ordered decreasingly. On an eight-dimensional bipartition coefficient subspace there is only one contributing root per target, yielding lambda_8 >= 12 s^2/hbar^2 = 0.00384492/hbar^2. The bound may be weak but is uniform over all normalized sharp all-half seeds and does not require any assumption about the relative phases of the two root amplitudes.

For a seed transforming by a character under the *actual* edge-inversion/recoupling translation unitaries, use orientation-corrected Hbar_v from V19. The projected Gram is translation-invariant and diagonal in the 16 Walsh modes. For each axis a define w_a^+/- = 1/2 sum_{three targets at an edge along a} ||b_v +/- b_w||^2, including the conjugating transport/seed character in b_w. Then w_a^++w_a^- >= 6 s^2. Each eigenvalue is a sum of four weights selected by the corresponding Walsh bits. At least one weight per axis is >=3s^2, so at most one mode can avoid all such weights. Hence lambda_15>=3s^2/hbar^2=0.00096123/hbar^2 for these seeds. If the seed is also an eigenvector of all actual axis-permutation unitaries, the axis weights are equal and the weight-one, two, three sectors and at least one extreme sector have lambda>=6s^2/hbar^2. This stronger conclusion is not automatically assigned to the V46 abstract binary orbit code; its equivalence to the actual recoupling basis must be checked separately.

The history tensor is positive by definition; neither its rank nor its phase curvature proves a Lorentzian signature. Moreover on a translation-character seed, U_(v xor w) interchanges Hbar_v,Hbar_w, so <[Hbar_v,Hbar_w]>=0 exactly. This is a selection rule on such expectations, not vanishing of the operator commutator or of off-shell HDA. It shows why evaluating only symmetric-state Berry curvature loses information.

## 2. Constructive local null form from the original PW fluxes

Let four incident edges have equal spin j>0, d=2j+1. The Gauss singlet carrier S has dimension d, with pair coupling k=0,...,d-1. Use outgoing fluxes (incoming legs dualized by the exact SU(2) epsilon). Define G_ij=P_S J_i dot J_j P_S, a Hermitian block operator on C^4 tensor S. Closure implies all block row sums vanish. Diagonal G_ii=c I with c=j(j+1). Positivity is the exact Gram identity sum_a ||sum_i J_i^a psi_i||^2>=0. This is not the matrix of expectation values.

The unique common scalar time subtraction that makes all four directional diagonal entries zero is c. Thus define Q=G-c (11^T tensor I). This is a **candidate** null-frame form: equal-clock nullness is imposed as the condition that these four basis directions are null, and not derived from propagation of the full H. The temporal direction 1/2*(1,1,1,1) has eigenvalue -4c, and the orthogonal three-direction sector is G. For any permutation-invariant flux state the mean of G_ij equals c for i=j and -c/3 otherwise by closure. Hence mean Q=(4c/3)(I_4-11^T), signature (-+++). The scale is fixed by the original flux Casimir. This is an intrinsic local algebraic reconstruction with no supplied classical tetrad, but does not prove that actual null-front velocities select these directions or that their clocks are normalized consistently across roots.

## 3. Exact all-j spectrum theorem (not a numerical conjecture)

Choose spatial direction vectors L=(1,1,-1,-1)/2, D=(1,-1,0,0)/sqrt(2), D'=(0,0,1,-1)/sqrt(2). On a singlet the L flux equals pair total J_0+J_1. Its squared norm on pair-spin k is k(k+1); it maps into the total-spin-one output with pair labels (k,k). The other two directions use pair differences R=J_0-J_1 and R'=J_2-J_3, divided by sqrt(2). A rank-one tensor changes pair spin by at most one, and exchange antisymmetry of R excludes the unchanged pair spin. Its transition strengths averaged over the spin-k multiplet satisfy

    a_k^+ + a_k^- = d^2-1-k(k+1),
    (2k+1) a_k^+ = (2k+3) a_(k+1)^-,
    a_0^- = 0.

The first equality follows from R^2=4j(j+1)-(J_0+J_1)^2, the second from Hermiticity and the trace. These give by induction

    a_k^+ = (k+1)(d^2-(k+1)^2)/(2k+1),
    a_k^- = k(d^2-k^2)/(2k+1).

The singlet between the two spin-k multiplets has maximally mixed reduced density, so the same transition norms apply. Distinct total-spin-one pair labels are orthogonal. Outputs (k+1,k) and (k,k+1) each have one copy of spin one and receive exactly two input channels, one via D, the other via D'. The magnetic vector factors are related by SU(2) covariance; their reduced amplitudes have magnitudes sqrt(a_k^+/2), sqrt(a_(k+1)^-/2). The two chains alternating D and D' inputs are disjoint paths of d vertices; all phases can be removed by rephasing rows and columns on each path. Thus each reduced path matrix T has row k with entries +sqrt(a_k^+/2), -sqrt(a_(k+1)^-/2) at adjacent columns k,k+1. No phase-dependent rank inference is used.

Conjugate T^*T by the diagonal sqrt(2k+1). The resulting difference operator is

    (Lf)(k) = [ (k+1)(d^2-(k+1)^2)(f(k)-f(k+1))
                 + k(d^2-k^2)(f(k)-f(k-1)) ]/[2(2k+1)].

The boundary coefficients vanish at k=0,d-1. For f(k) a polynomial of degree n in x=k(k+1), the numerator is odd under k->-k-1 and divisible by 2k+1. The highest powers of the two difference terms cancel, giving a polynomial invariant under k->-k-1 of degree <=2n in k. Its leading coefficient is n(n+1) times that of f: for f=x^n the numerator's k^(2n+1) coefficient is 2n(2n-1)+6n=4n(n+1), with denominator leading 4k. Therefore the operator is triangular on 1,x,...,x^(d-1), with diagonal n(n+1). These polynomials span the functions on the d distinct x_k. This proves its entire spectrum for every j, not an extrapolation.

Combining the L direction, the two paths and the common time direction:

    spec(G) = {0 multiplicity d+3; l(l+1) multiplicity 3 for l=1,...,d-1}.
    spec(Q) = {-4j(j+1) multiplicity d; 0 multiplicity 3;
               l(l+1) multiplicity 3 for l=1,...,d-1}.

There are exactly three spatial zero modes for every equal-spin j. The unscaled nonzero spatial gap is 2; the Moore–Penrose inverse on the range exists as an explicit polynomial in G, norm 1/2. The projectors are P_l=product_{m=0,m!=l}^{d-1}(G-m(m+1)I)/(l(l+1)-m(m+1)); G^+=sum_{l=1}^{d-1} P_l/[l(l+1)]. For Q the inverse is -P_time/(4j(j+1))+G^+. This regularization is exact at the single vertex. It does not show that the projected regular space is invariant under H, or control the normalized inverse uniformly as j->infinity. No assertion about unequal spins.

At j=1/2, independent exact magnetic-basis calculation gives G eigenvalues 0 (5),2 (3); Q eigenvalues -3 (2),0 (3),2 (3). The V15 signed volume square is 3I/16, so the absolute volume V=(3/16)^(1/4) I is strictly positive. Hence even positive volume does not make the full operator-valued flux Gram invertible on entangled direction/intertwiner states. In the spatial direction (1,1,-1,-1)/2, the 2x2 directional flux square itself has eigenvalues 0 and 2. The pair components G_01 and G_02 have commutator operator norm sqrt(3)/4. A commuting embedding metric, as in V21, cannot equal these two operators under a unitary. If approximating both by commuting operators in the same local carrier, max error e must obey sqrt(3)/4 <= 3e+2e^2, since each exact component has norm 3/4. This gives e>=0.1326133643 in the unscaled convention. This is a finite-scale constraint on a particular direct identification, not a no-go for quantum gravity, compressions of a larger noncommuting representation, or semiclassical coarse graining.

## 4. Next noncircular physical gate

The KKV certificate supplies injective, square maps B from the all-half anchor to the 96 selected sectors, with unique unitary polar transport U=B(B^*B)^(-1/2) in the declared spectator identification. This defines a candidate history transport without introducing a spatial embedding; the inverse is bounded by 1/s. For two roots reaching the same target compare their relative U_w^*U_v. The three witnesses per shared edge allow an independent channel-consistency test; loop products can test the resulting connection. Neither equality of these transports nor the correct spin/metric connection follows from singular-value bounds. The V12 raw arrays are not present in the inspected V12 README directory, and were not loaded in this turn. No new polar or holonomy amplitudes claimed. The projection onto regular flux metric directions must be justified on the same graph-changing physical domain (including mixed spins), and the front characteristics, normal/clock scale, nondegenerate metric compatibility and off-shell DD/DH/HH must then be verified. The common physical kernel and continuum refinement also remain open. These are physical requirements, not numerical rounding errors. V21 was a pure-gauge embedding lift, not a substitute for these requirements.

## 5. Reproduction and sources

`python verify.py` and `python verify_all_spin.py` (Python 3.10+, SymPy). Both ran successfully. Exact support, Walsh, rational and magnetic-basis computations are recorded in JSON. All-j proof is in section 3; finite checks include 8255 strength recurrences, ten symbolic polynomial-degree/leading-coefficient tests, 2079 exact characteristic-polynomial coefficients for d=2..64, 50 independent CG transition checks, and direct four-leg Gauss matrix spectra for j=1/2,1,3/2. No raw KKV amplitudes are manufactured. Previous local V21 manifest checked separately. No GitHub changes.

Pinned sources:
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/907c6950a1/research/hidden_dimensions/v12/bqg_v12/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/bf8b6781fd/research/hidden_dimensions/v16/bqg_v16/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/86802d00cf/LOGICAL_ROUTE_METRIC_ORDERING.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/86802d00cf/FLUX_HABITAT_DIFFEO_BRIDGE.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/86802d00cf/DENSITIZED_QUANTUM_HDA_TARGET.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/847cc08968/BQG_GRAPH_CHANGING_CAUSAL_ORDER_THEOREM.md
- Local V19, V20, V21 archives.
