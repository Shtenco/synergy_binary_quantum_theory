# Reverse Core V1–V29: two remaining physical claims — exact audit

## 1. Source and scope

This pass uses the existing SM+GR monolith and unmodified V10 verifier, with original V11/V15 theorem texts. The original V6 corrected 140D kernel was reconstructed again: Gram diag(57344/9,1,928), dimension 3, 81 exact matrix-unit identities and 90 two-sided annihilation identities. V10/V11/V15 and the previous V1–V29 audit have distinct physical scopes. No new original graph-changing amplitudes or fit to particle masses is claimed. The full historical source audit and prior runs are not rerun in this pass. V17 original archive remains missing.

## 2. Mass non-identifiability persists even with nonlinear HDA

Let H[N]=sum_i N_i T_i + V[N] be the regulated V10 Weyl realization. Here T_i is a differential operator in the cell coordinates only, with coefficients depending on that cell; V[N] is multiplication. Take U[N]=sum_i N_i u_i, where u_i is multiplication by any real smooth function of cell i coordinates. On the original common smooth compact-support domain, [T_i,u_j]=0 if i!=j. Therefore exactly

    [H[N]+U[N],H[M]+U[M]] - [H[N],H[M]]
      = sum_i (N_i M_i - M_i N_i)[T_i,u_i] = 0.

The same proof works for the classical Poisson bracket on a continuum canonical ADM-plus-scalar chart with ultralocal momentum kinetic terms and momentum-independent derivative potentials, as functional derivatives of U[N]=integral N sqrt(det q) V(phi) contain no derivatives of N. U is a scalar density, so the DH relation is also preserved; DD does not change. In particular if the full classical nonlinear HDA holds for one such potential, it holds for all of them. This result does not establish continuum quantum domain existence or quantum DD/DH for arbitrary matter.

The Hessian of V at a vacuum selects scalar masses and can vary. Likewise, the existing SM invariant Yukawa tensors have free flavor matrices, as proved and tested in the previous monolith. Hence HDA and gauge invariance alone cannot select the numerical particle masses; even ratios are not determined. This is an underdetermination theorem for the stated classes, not a claim that a more complete physical BQG could never select them.

New exact checks: import the unchanged V10 geom and rational jet implementation. Add two different local scalar potentials sqrt(det q_i)(m^2 phi_i^2/2+lambda phi_i^4), with explicitly rational, nonuniform scalar field values at all three cells. Compare the entire 19 HH differential coefficients (constant plus 18 first derivatives), for 5 lapse pairs, 3 original seeds, 2 potential choices. 570/570 agree, including 532 nonzero coefficients. Scalar kinetic cancellation is verified separately on a symbolic nonconstant-coefficient local kinetic operator. These tests do not assert that the discrete classical bracket equals the continuum HDA.

## 3. Exact mass freedom under the actual V15 reference continuum limit

The original scalar dispersion in V15 is omega_a(k)=|2 sin(ak/2)/a| (componentwise), with scalar zero mode gapless. Its number-conserving pair interaction vanishes identically on vacuum and one-particle states, for any original lambda. Thus the original one-particle scalar rest energy is exactly zero in this model; nonzero masses were introduced as explicit parameters in the subsequent monolith, not dynamically generated.

For any m>=0, replace just the scalar diagonal dispersion by E_m(k)=sqrt(|k|^2+m^2), and use its lattice version with k_a. The difference satisfies 0<=E_m-omega<=m at every momentum. It is a bounded one-particle perturbation, converging at each fixed momentum. On each fixed n sector its second quantization has norm <=n m. With the original step/hard-core embeddings of V15 the perturbation converges strongly: prove this first on trigonometric polynomials and extend by the uniform bound. Compression by the hard-core projection converging strongly to I preserves this convergence. The original V15 operator-core proof therefore applies with the massive bounded perturbation. The sector Hamiltonians are positive and self-adjoint; direct-sum strong-resolvent convergence follows by truncation in n and the uniform resolvent bound. Strong convergence of their unitary evolutions follows. Internal V6/V7 constraints are unchanged on the encoded carrier because all perturbations act by encoded operators. Thus continuum existence, original internal constraints and unitary evolution still allow arbitrary mass, even without changing the pair interaction. This extends V15's theorem; it is not a dynamical derivation of the Standard Model.

Executed the actual monolith dispersion function for masses 0, 0.7, 1.4, 2.8 in its dimensionless units, 3 grids and 124 momenta each, 1488 mode cases. Each satisfies the lattice mass shell and approaches its selected continuum mass shell. Only zero belongs to the unmodified V15 scalar dispersion. The numerical masses are illustrative inputs, not predictions.

## 4. New general-lapse extension of the V11 vacuum-domain theorem

Use the exact V11 optimized relativistic free scalar representation, normalized Fourier measure on a 2pi-periodic torus, hbar=1, m>0. For real smooth lapse N and spherical double cutoff |k|,|l|<=K, put q=k+l and omega_k=sqrt(|k|^2+m^2). The creation pair numerator in the normal ordered H_K[N] is -Nhat(q) A(k,q), with

    A = omega_k omega_l + k.l - m^2
      = (|q|^2 - (omega_k-omega_l)^2)/2.

Since omega is 1-Lipschitz, 0<=A<=|q|^2/2. The squared vacuum norm is

    ||:H_K[N]: Omega||^2 = (1/8) sum_q |Nhat(q)|^2 sum_{k+l=q} A^2/(omega_k omega_l).

For each fixed q, the angular limit is A -> |q|^2(1-u^2)/2, with u the cosine between k and q. The inner sum divided by K tends to (8 pi/15)|q|^4 by the spherical Riemann sum argument of V11. Uniform domination follows from A<=|q|^2/2 and (omega_k omega_l)^-1 <= (omega_k^-2+omega_l^-2)/2. The lattice sum of omega_k^-2 in a ball of radius K is O_m(K+1). Since smooth N has sum_q |q|^4 |Nhat(q)|^2 finite, dominated convergence gives the exact limit

    lim_{K->infty} ||:H_K[N]: Omega||^2 / K
        = (pi/15) sum_q |q|^4 |Nhat(q)|^2.

Now allow an arbitrary real cutoff-dependent quadratic multiplication counterterm (1/2) integral b_K(x) :phi(x)^2:, not just V11's one scalar improvement parameter. The ordered-pair amplitudes change by b_hat(q) in the numerator. Different total momenta are orthogonal. For every q, minimizing the weighted squared error over b_hat(q) is ordinary weighted least squares: b_hat(q)=Nhat(q) weighted_mean(A), with weights 1/(omega_k omega_l). The optimum respects reality, since the weights and A are equal at opposite q by momentum inversion. For each fixed q the angular mean of (1-u^2)/2 is 1/3 and variance 1/45. Thus the minimized sum divided by K is (4 pi/45)|q|^4; dominated convergence as above applies since the minimized sum is bounded by the uncorrected sum. Consequently

    lim_{K->infty} (1/K) inf_{b_K} ||(:H_K[N]: + (1/2) integral b_K :phi^2:) Omega||^2
        = (pi/90) sum_q |q|^4 |Nhat(q)|^2.

The infimum is over arbitrary real quadratic multiplication profiles at each cutoff. The sign convention for b can be changed without affecting the infimum. In particular no such counterterm restores a common vacuum domain for any nonconstant smooth N in this free diagnostic. For any fixed diagonal Gaussian representation satisfying V11's constant-lapse vacuum condition, the fixed-q pair vectors differ by bounded l2 arrays from the relativistic ones; the V11 least-squares argument therefore gives the same per-q leading coefficient. Summing any finite set of q then increasing the set yields the same positive lower bound on the liminf. The theorem does not exclude more general representations, non-quadratic counterterms, algebraic HDA, or physical BQG.

Numerical regression: N=cos(x)+3/4 sin(x+y)+1/4 cos(x-2y+z), sum_q |Nhat|^2 |q|^4=11/4. Exact limiting coefficients are 11 pi/60 and 11 pi/360. Two masses and four cutoffs each; 58,594,528 ordered pair contributions in total (count includes +/-q and repeated nested cutoffs). At K=96, m=.7: coefficients .5670741580 and .0932383043, limits .5759586532 and .09599310886. For m=1.4: .5635169948 and .0915209458. This is a direct computation, not a fit. The proof holds for all real smooth N, including strictly positive N with a constant added. Constant lapse alone has zero pair creation in this representation.

## 5. Consequence for a physically meaningful HDA transfer

The V10 finite nonlinear Weyl bracket identities, V12 quantum metric at fixed smoothing, and V21/V27 geometric lift are retained. The V11 exact algebraic CCR transport between GNS fibers is a legitimate alternative to demanding vacuum-domain generators in a single Fock representation. This pass's UV result explains why simply removing the cutoff of the individual free scalar lapse Hamiltonians cannot establish the required common vacuum-domain realization. It does not refute the exact algebraic refoliation identities or BQG.

There is a useful weaker continuum criterion. If isometric embeddings of regulators into one carrier make all first actions H_a[N]psi_a, H_a[M]psi_a (and the corresponding actions on phi_a) converge strongly on a common dense test domain, and the target D_a[beta_a] matrix elements converge with vanishing regulated anomaly forms, then the weak HH commutator follows without assuming convergence of H_a[N]H_a[M] as vectors: write <phi_a,[H_a[N],H_a[M]]psi_a>=<H_a[N]phi_a,H_a[M]psi_a>-<H_a[M]phi_a,H_a[N]psi_a> and pass to the limit. DH/DD follow the same way when their hypotheses hold. This gives a precise sufficient form-level criterion, not a strong operator identity without further domain control. The new V11 theorem excludes one particular vacuum-based route to meeting it. The original graph-changing physical family has not been shown to satisfy the hypotheses.

## 6. Reproduce

`python bqg_two_fronts/verify.py` from the package with the included unchanged BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py in the parent directory, or specify --monolith. Python with NumPy and SymPy required. Output results.json and run.log included. The verifier first loads and checks the archived V6 matrices, then uses the actual V15-derived monolith dispersion implementation, V10 rational metric implementation and a direct independent V11 Fourier sum. No repository changes. Both requested full physical claims remain unproved; the new results make the non-identifiability and regulator obstruction exact rather than conjectural.
