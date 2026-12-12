# V15: cubic collective backgrounds and isotropic massive Bloch dispersion

12 December 2026. This supplement uses the unchanged scalar reference dispersion |p|, pair potential v(r)=lambda(1-r^2/r0^2)_+^2, lambda=3/5, r0=9/20. All 14 entries of the archived V15 manifest were checked. The periodic backgrounds and rho=7900 are chosen variational diagnostics, not a fundamental graph lattice or a state derived from the physical constraints. We distinguish exact variational/symmetry results from finite Fourier numerical spectra and from the exact many-body theory.

## 1. A nonuniform variational state below the linear instability

Use the periodic scalar Hartree energy per particle for a normalized cell orbital phi, with cell-averaged |phi|^2=1:

    e(phi)=sum_G |G||c_G|^2+(rho/2) sum_G vhat(|G|)|n_G|^2,
    n_G=sum_H c_(H+G) conjugate(c_H).

The interaction is the periodization of the original compactly supported v, so its cell convolution multiplier is the original continuum Fourier transform vhat(G); there is no new interaction. Set k=17.9/sqrt(2), reciprocal vectors G=k*g, g in Z^3 with even coordinate sum. This is the reciprocal lattice of a body-centered cubic (BCC) periodic background; the original graph topology is not changed. Choose c_0=11/14 and c_g=5/28 on the twelve vectors with |g|^2=2, zero elsewhere. The normalization is exact: (11/14)^2+12(5/28)^2=1. The density has 55 Fourier coefficients, each a rational number. The energy difference from the uniform state is

    delta e=17.9*12*(5/28)^2+(rho/2)sum_(g!=0) vhat(k|g|)|n_g|^2.

The transform is exactly 32*pi*lambda*r0^3 F(z)/z^7, z=r0|G|, F(z)=(z^3-15z)cos(z)+(15-6z^2)sin(z). Outward interval evaluation at rho=7900 gives delta e in [-1.8823160179016951,-1.8823160179016947]. At this same density the homogeneous Hartree state is linearly stable for every nonzero k: the prior certificate is independently rerun on 11000 subintervals; the lower bound of Omega^2/|k|^2 on 3<=z<=25 is >0.01194742. The small-z integral is nonnegative, and the large-z bound is >0.99493785. Thus lower-energy periodic states exist already while the uniform state is linearly stable. This is a strict subcritical variational result, not a proof of a thermodynamic transition or of an exact N-body phase.

Existence of a nonconstant real cubic-invariant minimizer within this periodic Hartree class follows by the direct method: the bounded periodized interaction is continuous under strong L2 convergence of normalized orbitals (densities converge in L1), the kinetic term is weakly lower semicontinuous and controls the H^(1/2) norm, and the compact torus embeds H^(1/2) compactly into L2. The closed real cubic-invariant subspace is preserved under these limits. The trial bound excludes the constant minimizer. Averaging variations over the finite signed-permutation group shows that a symmetric constrained critical point is stationary against arbitrary real variations; the imaginary first variation at a real orbital vanishes. This does not identify that exact minimizer with any particular numerical branch or prove its stability against arbitrary Bloch perturbations.

## 2. Bloch linearization and the exact symmetry theorem

A real even periodic stationary Hartree orbital satisfies (|D|+rho v*phi^2)phi=mu phi. Linearize the co-rotating equation in real and imaginary components u,w. For Bloch momentum q and a signed-permutation-invariant Fourier cutoff, the real symmetric matrices are

    L_-(q)=diag(|G+q|)+rho (vhat*n)_{G-H}-mu I,
    L_+(q)=L_-(q)+2rho C diag(vhat(|J+q|)) C^T,
    C_(G,J)=c_(G-J).

Here the potential matrix in L_- is explicitly rho vhat(|G-H|) n_(G-H); the notation vhat*n in this display denotes multiplication in real space, not convolution of Fourier coefficients. All intermediate J needed for the projected product are retained. The positive-frequency equation is K(q)(u,w)^T=omega(u,w)^T, K=[[0,L_-],[L_+,0]]. If L_- is positive definite, squared frequencies are the eigenvalues of the symmetric matrix sqrt(L_-) L_+ sqrt(L_-). At q=0 its phase kernel is retained and the positive eigenvalues have the same representation. The variational Fourier energies are evaluated without aliasing in the projected coefficients using a grid of size 4m+1 per direction for cutoff |g_i|<=m.

A potential obstacle is |G+q| at G=0, which introduces a nonanalytic |q| diagonal. Write K(q,t) with this one diagonal replaced by the independent variable t. In a neighborhood of q=0,t=0, K(q,t) is real analytic: all other kinetic terms have nonzero G, and the Fourier transform of compactly supported v is entire as a function of the vector argument. The original K(q) is K(q,|q|).

Suppose a nonzero eigenfrequency Delta at q=0 is simple and has the one-dimensional sign-product character: under coordinate sign flips it changes by the product of the signs, and under permutations it is invariant. Both components have vanishing zero Fourier coefficient, by applying any single-coordinate reflection. The t perturbation annihilates this eigenvector, so the analytic simple eigenbranch at q=0 is exactly constant in t. Cubic conjugacy implies omega(Rq,t)=omega(q,t) for every signed permutation R. Thus its Taylor expansion has no linear q term, no t or t^2 term, no t*q term, and the quadratic q coefficient is proportional to the identity. Substituting t=|q| proves

    omega(q)^2=Delta^2+c_eff^2 |q|^2+O(|q|^3).

This theorem is exact for any simple isolated positive-frequency mode with the specified character and a cubic background in the projected Hartree model. It also holds for a corresponding analytic isolated eigenbranch on a fixed common domain if those infinite-dimensional hypotheses are independently established. It does not require rotating or averaging an anisotropic radial dispersion; it gives the dispersion of one eigenbranch. It gives neither the sign nor the value of c_eff^2 by symmetry alone. In particular no symmetry forces c_eff=1. By contrast an ordinary even amplitude mode with nonzero zero-mode components can carry a |q| term; its derivative in t at zero is (|u_0|^2+|w_0|^2)/(2 Re<u,w>) when the indicated norm is nonzero. Cubic symmetry alone is not enough to remove this cusp.

## 3. Numerical BCC stationary states and derivative verification

Five Fourier truncations of the same chosen BCC cell were solved with a cubic-invariant variational minimization followed by a stationary-equation root solve. For every row the full projected stationarity residual was below 2e-13 and normalization was checked. The simple positive mode was selected by projection onto the sign-product character of the 48 signed permutations, not by fitting its speed. Its separation from all other squared frequencies was checked at each cutoff. The lowest such mode is used at each cutoff; a rigorous spectral convergence or branch-tracking theorem is not asserted.

| Fourier modes | Energy relative to uniform | Gap Delta | c_eff^2 (analytic derivatives) |
|---:|---:|---:|---:|
|63|-8.9487871226|46.7981725069|0.5578048591|
|171|-11.5475751959|43.4969204279|1.0619412489|
|365|-12.1082663033|41.3437951475|1.0118547303|
|665|-12.1842470457|40.6694768599|0.9779848803|
|1099|-12.1908509062|40.5558945951|0.9710877161|

For the 1099-mode result, c_eff=sqrt(c_eff^2) approximately 0.985438, which differs from the original cone speed 1 by about 1.456 percent. The numerical direction-dependent difference between the analytic second-order coefficients along (100), (110) and (111) is about 8e-15 at this cutoff. All 15 analytic derivative evaluations and 30 independent finite difference checks are included. The squared-frequency separation of the final mode is about 117.60. The analytic derivative formula uses A=L_- L_+, A(q)=A0+h A1+h^2 A2 in the smooth t=0 extension. For right/left eigenvectors u,w normalized w^T u=1, solve (A0-Delta^2)u'=-A1 u with w^T u'=0. The coefficient is w^T(A2 u+A1 u'). The odd-character theorem ensures this is also the second-order coefficient of the physical q branch. Fourier multipliers were differentiated analytically, not by a numerical fit. Direct finite-difference eigenvalue checks provide an independent control.

At 365 modes, all 18 sampled nonzero Bloch momenta (three directions, six magnitudes) have positive lowest squared frequency and positive L_-; minimum sampled squared frequency 0.00826969175. This is not global Bloch stability or continuum stability. At rho=9000 a simple-cubic stationary solution at 343 modes shows negative squared frequencies at q=0.1 along (100) and (110); the BCC construction is not merely assuming every modulated state is stable. A face-centered cubic comparison at rho=7900, 91 modes, has negative relative energy and positive squared frequencies at the three tested q=0.1 directions. These are numerical controls, not ground-state phase rankings.

## 4. Scope and next connection

We have an exact variational witness of collective reorganization and a symmetry mechanism for an actual isotropic, locally massive Bloch eigenbranch, with converging numerical evidence on a BCC Hartree background. The background selects a rest frame and breaks continuous translations; its isotropic quadratic dispersion is not exact Lorentz invariance. The last computed speed is close to, but not equal to, the reference cone speed. The selected density and cell scale were not derived from original graph constraints. No exact many-body mass pole, fermion flavor spectrum, physical eV normalization or full common-cone identity has been established. A large Fourier cutoff and a tiny stationary residual do not replace those proofs. In particular the fixed finite-particle vacuum results remain valid in their own domains.

Run OPENBLAS_NUM_THREADS=1 python verify.py with NumPy, SciPy and mpmath. The original archive is byte-identical. results.json contains every calculation listed; run.log records the actual run. No archived V15 parameter or original monolith was changed.
