# BQG Reverse Core V14: observer resolution, collective information and nested dimensions

**Scope.** New exact observer-algebra and logical-code results, a rigorous fixed-resolution free-field operator construction, and a positive scalar/quadratic brane reference implemented through allowed logical-cell hopping. The brane architecture, radius, crossover scale and probe dynamics are new choices, not consequences of the original BQG constraints. No unconditional nonlinear quantum HDA, physical spin-2/infoton pole or empirical extra dimensions are claimed. All earlier versions V6–V13 are retained in the nested archive.

## 1. Observer algebras and hidden information

For a positive one-particle operator L on the chosen spatial graph, sharp spectral cutoffs P_l=1_[0,l^-2](L) define nested mode spaces E_l. Fock factorization over E_l and its orthogonal complement gives partial trace channels; restriction from fine to coarse observations composes exactly. This is a hierarchy of accessible information, not in itself a hierarchy of independent spatial coordinates. One can use the less abrupt contraction S_l=exp(-l^2 L/2). With Weyl convention W(f)W(g)=exp(-i Im<f,g>/2) W(f+g) and vacuum characteristic exp(-||f||^2/4), the quantum-limited attenuation channel is

    E_l(W(f)) = exp(-||(1-S_l^2)^(1/2)f||^2/4) W(S_l f).

It follows by an isometric coupling to a vacuum environmental Fock space. Noise terms add by 1-S_l^2 S_r^2=(1-S_r^2)+S_r^2(1-S_l^2); thus E_l E_r=E_sqrt(l^2+r^2). These are CP unital maps, not automorphisms. In particular attenuation of a and a^dagger multiplies their commutator by transmissivity, whereas the unit is unchanged. For an orthogonal compression P (Q=I-P), exact identities for finite matrices (or domain-compatible operator products) are

    [PAP,PBP] - P[A,B]P = -PAQBP+PBQAP.

The norm defect is bounded by 2||QAP|| ||QBP|| for self-adjoint A,B when the norms exist. If the microscopic HH residual is R, its compressed residual is PRP plus precisely these leakage terms. Coarse observation can suppress, but cannot prove away, a microscopic anomaly. An explicit 3x3 exact counterexample is included.

V46: generate the three 96-element orbits of seeds 1782,6030,1020 on Q4 with translations and coordinate permutation plus parity complementation (stored Y eigenlabels), with amplitudes 1/sqrt(96). For every subset A of up to 4 sites compute all 9 reduced logical blocks rho_ab=Tr_Ac |a><b| as integer matrices divided by 96. The observer channel on A is constant iff the three diagonal blocks coincide and all six off-diagonal blocks vanish. Counts of all subsets / constant channels:

* 1 site: 16/16; 2: 120/120; 3: 560/560.
* 4: 1104/1820 constant; 716 nonconstant. All 716 have differing diagonal distributions; all 24 coordinate-square faces are visible.
* For A=(0,1,2,3) and logical seeds 6030,1020, measured total variation is exactly 2/3; equal-prior classical discrimination succeeds with probability 5/6. The code stores logical information globally, but exact locality hides it. This is not a test of physical particle propagation.

## 2. Finite observer resolution controls a continuum domain obstruction

Use the V11 free scalar diagnostic, relativistic Gaussian frequency omega_k=sqrt(k^2+1) in Fourier units on the torus. Smear both field and momentum with S_l(k)=exp(-l^2 k^2/2), keeping detector resolution l>0 fixed. This is not a symplectic rescaling: the smeared CCR are i hbar S_l^2. The normally ordered quadratic H_l[N] has bounded one-particle coefficient (indeed smoothing makes it Hilbert-Schmidt) and Hilbert-Schmidt pair coefficient for every smooth N. For example the Fourier coefficients of the pair term are polynomially bounded in k,l times two Gaussian filters; this gives absolute summability of the squared coefficients. The norm on the n-particle sector is bounded by C_l(n+2); the operator changes n by at most 2. Iteration on any finite-particle vector therefore gives a convergent analytic-vector series for sufficiently small |t|. For real N the symmetric quadratic operator is essentially self-adjoint on the dense finite-particle domain by Nelson's analytic vector theorem. This is a fixed-resolution free-field result, not a construction of the nonlinear ADM kinetic term.

For N=cos(x_1), k'=(1,0,0)-k and A=omega_k omega_k'+k.k'-1, exact pair norm squared is (1/16) sum_k A^2/(omega_k omega_k') exp(-l^2(|k|^2+|k'|^2)). The stable expression for A is (1+|k cross e1|^2)/(omega_k omega_k'+1-k.k'). V11's angular asymptotics give

    l ||:H_l[N]:vac||^2 -> (pi/30) integral_0^infty exp(-2 t^2) dt
                            = pi^(3/2)/(60 sqrt(2)) = 0.0656233747738434.

Proof: for large |k|, A/sqrt(omega_k omega_k')=(1-u^2)/(2|k|)+O(|k|^-2), u=k_1/|k|. Scale lattice k by l. The leading Riemann integral is locally integrable at zero in 3D; the Gaussian bounds the tail. The remainder contributes o(1) after multiplication by l (O(l log(1/l)) for the mixed term). Thus finite resolution regularizes the domain but the sharp limit remains divergent. Five computed l from 1/2 through 1/32, largest cube 33,076,161 pairs per shift; last l times norm^2=0.0617535380739. These are numerical sums with a Gaussian-suppressed cutoff, not exact infinite sums.

Smooth observation also distinguishes fixed wavelengths from delta lapses of V13. For a central difference symbol sin(ak)/a, |sin(ak)/a-k|<=a^2|k|^3/6. After smoothing at l, the operator error is <=(a^2/6) sup_{k} |k|^3 exp(-l^2|k|^2/2) = (sqrt(3)/(2 e^(3/2))) a^2/l^3. Relative to a derivative scale 1/l it is O((a/l)^2). This bound is a derivative estimate, not a nonlinear HDA theorem.

**Exact free HH with an observer buffer.** In the free linear CCR algebra, Fourier normal derivations act by delta_q(phi_p)=-pi_(p+q), delta_q(pi_p)=(p.(p+q)+1)phi_(p+q), using exponential lapse modes. For |p|_infty<=P, |q|_infty,|r|_infty<=Q, retain all modes |k|_infty<=K with K>=P+2Q. Both intermediate and final modes are retained, so the commutator equals its continuum value on these observables, exactly (coefficient (q-r).(p+q+r) on phi and (q-r).p on pi). The observer restriction is not a closed invariant algebra under arbitrary lapses; the buffer is essential. All 182250 integer tests for P=2,Q=1,K=4 pass. Boundary p=(4,0,0), q=e1,r=-e1 gives defect -21 on both species when truncated. This is the scale-dependent domain version of the V11 free algebra, not full nonlinear HDA of q itself.

## 3. Reverse reconstruction of a hidden dimension spectrum

Reconstruct the actual V6 140-dimensional matrices from the archived V13 chain: exact Gram diag(57344/9,1,928) on the basis Z,d1,d2 and all 90 products of its 9 logical matrix units with the five local constraints vanish on both sides. On independent V8 rails, the normalized annihilator b_i=|Z><d_a| gives a positive graph stiffness

    L_graph = sum_(ij) w_ij (b_i-b_j)^dag (b_i-b_j).

The restriction to the one-excitation sector of label a is exactly the weighted graph Laplacian. Both labels verified on the full 27-dimensional three-qutrit logical space. This stiffness preserves internal constraints and, on independent rails with other cells in Z, the V7 adjacency penalties. A harmonic oscillator time dynamics with this stiffness is an additional reference model, not a consequence of the internal master.

Choose one compact circle of radius R and one noncompact transverse half-line coupled to a brane, with crossover length r_c=1/m_c. For Euclidean brane four-momentum p and compact harmonic n, define z=p^2+n^2/R^2>0. For a scalar/quadratic mode prescribe the positive boundary action (1/2) z|u(0)|^2 plus (m_c/2) integral_0^infty (|u'|^2+z|u|^2) dy. Minimization gives u(y)=exp(-sqrt(z)y)u(0); integrating out the bulk gives the exact brane inverse propagator

    K_n(p)=z+m_c sqrt(z),    G_n(p)=1/K_n(p).

Discretize the half-line spacing b with edge stiffness 1/b, interior term b z and boundary half term b z/2. The decaying root is rho=exp[-2 asinh(b sqrt(z)/2)]. Exact boundary Schur complement is

    (1-rho)/b + b z/2 = sqrt(z) sqrt(1+b^2 z/4).

Finite Dirichlet endpoint at M+1 replaces rho by sinh(M kappa)/sinh((M+1)kappa), kappa=-log rho. Thus graph binary-cell hopping produces the desired continuum boundary impedance, with relative correction O(b^2 z) and exponential tail at fixed z>0. Exact rational Schur checks 27/27; independent direct numerical tridiagonal checks 9/9, max absolute difference 1.128e-12. Compact ring with lattice spacing b_c=2 pi R/J has eigenvalues 4/b_c^2 sin^2(pi n/J) -> n^2/R^2 for fixed n, by discrete Fourier diagonalization.

**Inverse spectral theorem for this kernel.** For z>0 the positive Stieltjes representation is

    1/(z+m_c sqrt(z)) = integral_0^infty [2 m_c/(pi (u^2+m_c^2))] du/(z+u^2).

Elementary partial fractions (or analytic continuation/Stieltjes inversion) prove the equality; density is positive and normalized to 1. It is unique as a measure of squared masses given the whole Stieltjes transform. Numerical independent quadrature for 20 ratios/parameters agrees to 2.23e-16 relative in the normalized test. There is no isolated massless pole at finite m_c>0: z G(z) -> 0 as z ->0. A continuum of internal oscillator masses gives the same observable kernel as the geometrical bulk. Thus even exact brane response cannot identify extra spatial coordinates uniquely. A gravitational tensor propagator requires separate spin-2 Ward identities, physical spectral residues and constraints; this is a scalar/quadratic diagnostic inspired by Kaluza-Klein and DGP mechanisms, not a string compactification or derivation of their geometry.

## 4. Two-sided dimensional crossover

For static separation r on the visible three-dimensional brane slice and coincident circle coordinate, omit a positive normalization constant and write

    V(r)=F(r)/r,
    F(r)=sum_(n in Z) integral_0^infty rho(u) exp[-r sqrt(u^2+n^2/R^2)] du,
    rho(u)=2 m_c/(pi(u^2+m_c^2)).

The Yukawa Fourier transform on R^3 gives this expression. Set x=r sqrt(u^2+n^2/R^2), Q=sum integral rho x exp(-x), then define **spacetime response exponent** D_resp=3-d log V/d log r=4+Q/F. This is not a Hausdorff or spectral dimension; it is calibrated to the static massless Green function in D-dimensional spacetime.

If r<<R and r<<r_c (also above lattice cutoff), the KK sum is a Riemann sum with F~2R/r. The normalized u distribution and dominated convergence justify the compact-resolving limit. If R<<r<<r_c, n!=0 terms are exponentially small and F~1. If r>>r_c and r>>R, only n=0 survives and F~2r_c/(pi r) by u=t/r and dominated convergence. Thus the scaling exponents are respectively 5,4,5. The underlying reference has 4 brane spacetime directions, one compact direction and one transverse direction; the response need not expose all at once. The middle plateau is approximate for fixed finite R/r_c and arbitrarily broad as that ratio shrinks. The chosen ratio r_c/R=10^4 is dimensionless and illustrative, not a measurement.

37 computed separations: r/R=.01 -> 4.99998438; .1 ->4.99835013; 1 ->4.85141341; 10 ->4.00496172; 100 ->4.02659354; 1000 ->4.14454451; 10000 ->4.55254352; 100000 ->4.96633456; 1000000 ->4.99960088. Positive tail bound for omitted KK terms in F is 2 exp[-(nmax+1)r/R]/(1-exp[-r/R]); quadrature tolerance/estimates recorded. Graph cutoff and short-distance divergence are separate limits.

References: Ambjorn, Jurkiewicz, Loll, PRL 95 171301 (2005), doi:10.1103/PhysRevLett.95.171301 (different dynamical spectral-dimension mechanism); Dittrich and Steinhaus, NJP 16 123041 (2014), doi:10.1088/1367-2630/16/12/123041 (dynamical refining/coarse graining); Dvali, Gabadadze, Porrati, arXiv:hep-th/0005016; de Rham et al., PRL 100 251603 (2008), doi:10.1103/PhysRevLett.100.251603 (cascading gravity). These references are comparisons, not proof of BQG.

## 5. Scientific gate

The observer effect now has a precise quantum channel, a domain theorem for smoothed free generators, and a finite-band exact HH realization in the free reference. The logical V46 information is collective and can be hidden at low support. The nested dimensional response can be realized with positive logical graph stiffness. The independent physical graviton and infoton dispersions, a shared physical clock, emergence of bulk geometry and compactification from the original BQG state, and nonlinear dynamical metric HDA remain open. A proof would need one common microscopic dynamics whose physical correlations yield the required poles and whose projected normal-constraint anomaly and leakage terms vanish in the same observer-scale window. A reference model with 4D behaviour is not such a proof.

## Reproduce

Python 3 with numpy, scipy, sympy. Run `python verify_observer.py`, `python verify_spectral_inverse.py`, `python verify_observer_band.py` from this directory. The first consumes the nested V13 zip; all three ran successfully. See results.json, spectral_results.json, band_results.json, logs and SHA256SUMS. No earlier matrix modified.
