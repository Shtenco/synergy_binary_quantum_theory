# BQG Reverse Core V11: continuum domain criterion and algebraic refoliation

## Scope

Continuation of V10 on the reconstructed V8 physical Fock carrier. The free real scalar is a diagnostic canonical mode, not the full nonlinear ADM metric or the unreduced TT constraint. The positive mass m is a convenient infrared regulator (the ultraviolet result also holds for m=0 after removing the zero mode). No change to V6 local constraints. The main new results are a sharp obstruction to a common vacuum domain for local quadratic lapse generators in an entire class of representations, a constructive exact algebraic free-field refoliation, and an independent-interaction theorem on the actual V6/V8 carrier. They do not constitute a proof of full BQG.

## 1. Reverse selection of a Gaussian representation

Use Fourier units on a 2pi-periodic 3-torus with normalized measure; hbar=1. Let omega_k=sqrt(|k|^2+m^2), choose arbitrary even positive real diagonal Gaussian frequency Omega_k. The canonical fields have coefficients 1/sqrt(2 Omega_k) and -i sqrt(Omega_k/2) for annihilators. For H[N]=1/2 integral N(pi^2+|grad phi|^2+m^2 phi^2), the ordered creation-pair coefficient is

    c_kl = (1/4) Nhat(k+l) (m^2-k.l-Omega_k Omega_l)/sqrt(Omega_k Omega_l).

The norm squared of the normal-ordered regulated H[N] acting on vacuum is 2 sum |c_kl|^2. Normal ordering removes only the scalar vacuum term; number terms annihilate the vacuum. In particular constant lapse requires

    sum_k ((omega_k^2-Omega_k^2)/Omega_k)^2 < infinity.

The exact zero-pair solution is uniquely Omega_k=omega_k. For any solution of the finite-norm condition, |Omega_k-omega_k| <= |(omega_k^2-Omega_k^2)/Omega_k|, so delta=Omega-omega belongs to l2. Conversely delta in l2 implies Omega/omega ->1 at infinity and the same condition; finitely many positive frequencies are harmless. The V8 white vacuum Omega=1 and V10 inverse-smoothed Omega=(1+|k|^2)^6 fail this condition in this scalar diagnostic. The free optimized representation is not unitarily equivalent to the white vacuum: the diagonal squeeze has beta=(sqrt(omega)+(-1)/sqrt(omega))/2, not l2. The underlying CCR algebra is retained; the representation is changed.

## 2. Sharp nonconstant lapse theorem

For fixed nonzero q in Z^3 and N=cos(q.x), both cut momenta satisfy |k|,|l|<=K, l=q-k for one shift. Set A=omega_k omega_l+k.l-m^2. The exact identity

    A = (|k cross q|^2 + m^2 |q|^2)/(omega_k omega_l + m^2-k.l)

implies A/sqrt(omega_k omega_l) = |q|^2 (1-u^2)/(2|k|)+O(|k|^-2), u=cos(angle(k,q)). Thus in the optimized vacuum

    ||:H_K[cos(q.x)]: Omega||^2 / K -> pi |q|^4 /30.

Proof: the two shifts have disjoint pair supports and Fourier weights 1/2, giving norm squared 1/16 times the sum of A^2/(omega_k omega_l) for one shift. The spherical lattice Riemann sum of the homogeneous degree -2 leading term has radial integral K and angular integral int (1-u^2)^2 dOmega=32pi/15. More explicitly, exclude a ball of radius epsilon K, apply the usual Riemann sum outside, and bound the omitted sum by O(epsilon K) using shell counts; then send epsilon to zero. The O(r^-3) squared-amplitude error sums to O(log K), and restricting the second momentum removes at most O(K^2) entries of O(K^-2). The same leading coefficient holds for all fixed m>0 and for the massless nonzero-mode case. A positive lapse 1+epsilon cos has the same divergence multiplied by epsilon^2.

For every fixed diagonal Omega with finite constant-lapse vacuum norm, the difference in the nonconstant-lapse pair arrays from omega is uniformly l2-bounded. Indeed for large k, l=q-k, both frequencies are comparable to |k|, and partial derivatives of (m^2-k.l)/sqrt(Omega_k Omega_l)-sqrt(Omega_k Omega_l) with respect to either frequency are uniformly bounded. Apply the mean value estimate and delta in l2; finitely many small k are harmless. Therefore the norm-squared /K has the same limit. This excludes the common *vacuum domain* for these generators under this entire class of Gaussian representations, not all self-adjoint operators or all quantum gravity representations.

Even allowing an optimized local improvement gamma/2 integral(-Delta N)phi^2, the pair numerator changes by gamma |q|^2. Weighted least squares gives gamma_K=(sum A/(omega_k omega_l))/(|q|^2 sum 1/(omega_k omega_l)) ->1/3. The spherical mean and variance of (1-u^2)/2 are 1/3 and 1/45. Hence

    inf_gamma ||:H_K^gamma[cos(q.x)]: Omega||^2 / K -> pi |q|^4 /180 > 0.

This also holds for every fixed admissible Omega: both the pair vector and the improvement direction differ from the relativistic arrays by bounded l2 vectors, so their Gram entries divided by K have the same limits by Cauchy-Schwarz. The limiting norm of the improvement direction is strictly positive. This handles arbitrary cutoff-dependent real gamma_K within this single improvement class. Scalar counterterms cannot change the pair sector. No claim about arbitrary nonlocal or tensor counterterms. At K=192 the actual sum contains 29,531,040 ordered pairs for one shift: optimized relative vacuum norm squared 19.9621743698; optimized improvement 3.2968508768; ratios /K 0.1039696582 and 0.0171710983 approaching pi/30 and pi/180. Gamma_K=0.3341043233. Six cutoffs and one square-summable frequency perturbation checked. This is consistent with the known obstruction to implementing generic Cauchy-surface evolution in one Fock representation (Torre & Varadarajan, Class. Quantum Grav. 16 (1999) 2651, https://arxiv.org/abs/hep-th/9811222); the vacuum-domain statement here has distinct explicit hypotheses.

## 3. Exact algebraic normal deformations and a constructive change of representation

For the scalar CCR algebra on a fixed flat slice define derivations on smeared generators with delta_F={F, .} convention:

    delta_N phi(f)=-pi(Nf)
    delta_N pi(g)=-phi(L_N g), L_N=div(N grad)-m^2 N
    delta_D[w] phi(f)=phi(div(w f)), delta_D[w] pi(g)=pi(w.grad g).

They preserve the CCR: the mixed variations cancel by formal symmetry of L_N and of multiplication by N; D preserves the integral pairing by integration by parts. Direct product rules give [delta_N,delta_M]=delta_D[w] with w=N grad M-M grad N, and the DD identity. Equality on generators extends to the unital polynomial CCR algebra as derivations, without an operator acting on the vacuum. 39,366 HH and 354,294 DD integer Fourier checks pass. This is not an independent full DH identity with the background artificially fixed.

To obtain all three geometric brackets, use smooth spacelike Cauchy embeddings X:T^3 -> R x T^3 in flat spacetime. e_i=partial_i X, q_ij=e_i.e_j, n.n=-1, n.e_i=0. A normal deformation delta_N X=N n implies delta_N n=e_i q^{ij} partial_j N by differentiation of these identities. A tangent deformation delta_xi X=e_i xi^i implies delta_xi n=xi^i partial_i n. Acting on X, [delta_N,delta_M]X=-e_i q^{ij}(N partial_j M-M partial_j N), [delta_xi,delta_eta]X=-e_i[xi,eta]^i, [delta_xi,delta_N]X=-n xi^i partial_i N. Thus the negative derivations form the exact nonlinear-in-embedding HDA, with the *induced* metric structure function. Verified independently by solving the rational normal-variation equations for 64 nonflat embedding jets, 192 normal variations, 64 each of HH, DD, DH and metric Lie derivative. The spacetime metric here is fixed; the induced metric is not an independent quantum gravity degree of freedom.

Free Klein-Gordon solution space carries the conserved symplectic form given by flux of j^mu=Phi1 partial^mu Phi2-Phi2 partial^mu Phi1. Its divergence vanishes on solutions. Well-posed Cauchy evolution on smooth spacelike Cauchy surfaces gives symplectic restriction isomorphisms rho_X to data (phi_X, pi_X=sqrt(det q_X)n.partial Phi). Thus T_YX=rho_Y rho_X^-1 is symplectic and T_ZY T_YX=T_ZX exactly. In the Weyl algebras alpha_YX(W_X(f))=W_Y(T_YX f) gives exact composition and respects CCR. Transport the initial Gaussian state omega_0 to each algebra by omega_X=omega_0 o alpha_0X. The GNS map U_YX defined on the cyclic dense span by

    U_YX pi_X(a)Omega_X = pi_Y(alpha_YX(a))Omega_Y

preserves inner products by construction, has inverse U_XY, and satisfies U_ZY U_YX=U_ZX. This is exact algebraic refoliation covariance and unitary transport *between transported GNS fibers*, avoiding the single-vacuum-domain obstruction. No Hilbert measure on embedding space, self-adjoint local H[N] on a single Fock space or interacting ADM dynamics follows. In particular this proof cannot be used as the missing quantum nonlinear HDA of a dynamical metric.

## 4. Independent interactions even after fixing the linear dynamics

Re-read the actual rational 140D V6 matrices from the nested archive. Construct Pd as the D-orthogonal projector onto ker(G_v) intersect Z-perp. Exact rank 2, idempotence, D-selfadjointness, all ten G_v Pd and Pd G_v products vanish, M Pd=Pd M=0. On the V8 independent rails Pd is the occupation projector. For any bounded continuous symmetric finite-range function f>=0 of separation on the periodic cube, define

    W_a = lambda sum_{i<j} f(x_i-x_j) Pd_i Pd_j, lambda>=0.

It commutes with all local G_v, the additive master and V7 diagonal exclusion penalties, and annihilates the vacuum and every one-particle state. Yet it is not zero on the two-particle sector. Example f=(max(0,1-16 d_T^2))^2 on four positions: exact weights 64/81,25/81,0,64/81,0,0; 12 of 24 two-particle logical states are affected, none of 1 vacuum or 8 one-particle states. All 81 states checked. The limit on n-particle Fock sector is multiplication by lambda sum_{r<s} f(x_r-x_s), bounded by lambda binom(n,2)||f||_infty. Step-cell approximations converge strongly on each sector by uniform continuity, ignoring equal rail-cell exclusions of measure zero in the limit. The direct sum is self-adjoint on its maximal multiplication domain and nonnegative. Thus infinitely many different interactions preserve the internal master, its gap, the entire one-particle dynamics and CCR carrier. No claim of full HDA for these added interactions. This is a logical non-uniqueness result for V8/V10 data, stronger than merely changing the free propagation speed. A geometrical law fixing the nonlinear interactions is independently necessary. V10's F(R) selection theorem applies once the metric deformation principle and that class of Hamiltonians have been established.

## 5. Remaining exact boundary

V10 finite Weyl identities remain valid. V11 gives a sharp continuum domain test and exact constructive alternative for the free scalar embedding reference. Neither the fixed-background embedding metric nor the CCR representation is a derivation of the nonlinear quantum ADM dynamics. A physical refoliation representation with dynamically generated metric and independent selection of local nonlinear terms are still open. No experimental claim. The mass, reference torus, real diagonal Gaussian family, spherical cutoff, and single improvement family are explicit choices.

Reproduce: `OPENBLAS_NUM_THREADS=1 python verify_v11.py; python verify_embedding.py; OPENBLAS_NUM_THREADS=1 python verify_interaction.py`. NumPy and SymPy. Original nested V10 preserved byte for byte.
