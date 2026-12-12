# V15: exact addition dispersion and an emergent massive radial collective mode

12 December 2026. The archived V15 pair potential and scalar continuum dispersion are unchanged: epsilon(k)=|k|, lambda=3/5, r0=9/20, v(r)=lambda(1-r^2/r0^2)_+^2. All 14 original manifest entries were checked. This supplement separates an exact two-body spectral theorem from an effective Hartree linearization. Density 7900 is a chosen diagnostic background, not a microscopic prediction. No measured masses or eV calibration are input.

## 1. Exact occupied-background test of a relativistic pole

On the original unit torus the scalar two-boson Hamiltonian at total momentum P is T_P(q)=|q|+|P-q| plus v in relative coordinates, restricted to exchange-symmetric vectors. The reference one-particle background is the zero-momentum state of energy zero. Write E(P) for the lowest two-body eigenvalue in that fiber. At P=0 the prior positivity proof gives a nonzero addition line. The constant trial state has expectation a0=integral(v)=32*pi*lambda*r0^3/105. The next free eigenvalue is 4*pi. By min-max the next interacting eigenvalue is no lower. The variance is integral(v^2)-a0^2, where integral(v^2)=512*pi*lambda^2*r0^3/3465. Temple's inequality therefore gives

    0.05134997475538 < E(0) < 0.05234790958782.

At P=2*pi*e1, the free symmetric ground state is unique, (|0,P>+|P,0>)/sqrt(2), and the next free level is |P|+g with g=2*pi*sqrt(2). Its relative probability density is 1+cos(P.r); its interaction expectation is a=a0+vhat(P). Since 0<=v<=lambda, its variance is at most lambda*a-a^2. Applying the same variational/min-max/Temple argument to H-|P| gives

    a-(lambda*a-a^2)/(g-a) <= E(P)-|P| <= a.

The kinetic gap also implies squared overlap of the exact ground state with the free symmetric addition vector >=1-a/g. Thus this ground eigenvalue is a genuine pole with nonzero addition residue; it cannot be dismissed as an invisible state. The interval certificate gives

    0.08027810701963 < E(P)-|P| < 0.08526520603899,
    residue >= 0.99040429297532.

If the same pole had relativistic dispersion E(P)=sqrt(P^2+E(0)^2) in the original c=1 units, its excess above |P| would be at most sqrt(P^2+a0^2)-|P| < 0.00021806265079. The disjoint rigorous intervals exclude that identity, by more than 0.08006004436885 model energy units. This is not a fit to two rounded Ritz eigenvalues. Independent exchange-symmetric Fourier Ritz calculations give approximately E(0)=0.0515256573 and E(P)=6.3666881024 at the largest cut, with approximate moving residue 0.9998274164. Finite-volume boost symmetry need not hold, so this does not rule out a relativistic pole in a different background or a Lorentz-invariant limit. In particular, the earlier fixed-finite-N dilute limit is massless. The occupied addition pole is a real interaction-generated energy, not an identified elementary rest mass.

## 2. A different mechanism: Hartree collective linearization

For the continuum scalar Hartree equation obtained from the product-state variational energy of the same dispersion and interaction,

    i d_t psi = |D| psi + (v*|psi|^2) psi,

choose psi=sqrt(rho) exp(-i rho vhat(0)t). This fixes the co-rotating reference energy, not the absolute energy scale. Linearize with psi=exp(-i rho vhat(0)t)(sqrt(rho)+u+i w), where u,w are real. The first-order equations are

    d_t u = |D| w,
    -d_t w = (|D|+2 rho v*) u.

Consequently the exact dispersion of this linearized effective equation is

    Omega(k)^2 = |k| (|k|+2 rho vhat(k)).

The Fourier transform is the one already derived from the archived pair profile:

    z=r0|k|,
    F(z)=(z^3-15z)cos(z)+(15-6z^2)sin(z),
    vhat(k)=32*pi*lambda*r0^3 F(z)/z^7.

This is an analytic consequence of the chosen effective Hartree dynamics, not a derivation of the exact many-body excitation spectrum at fixed density. In particular no mean-field scaling limit for the unmodified hard-core lattice at growing N is asserted.

## 3. Interval-certified roton minimum and local massive radial equation

At rho=7900 the homogeneous Hartree background is linearly stable for every nonzero continuum wave vector. For z<=3 the defining radial integral has nonnegative integrand since sin(zu)>=0 for 0<=u<=1. For 3<=z<=25, outward interval arithmetic on 11000 adjacent intervals of length 1/500 gives Omega^2/k^2 > 0.01194742894727. For z>=25, bound |F(z)| by z^3+6z^2+15z+15; the resulting inverse-power envelope is monotone decreasing and yields Omega^2/k^2 > 0.99493785019968. Thus no negative squared-frequency band is hidden between sampled points.

Set h(z)=z^2/r0^2+2*rho*C/r0*F(z)/z^6, C=32*pi*lambda*r0^3. Exact differentiation gives

    F'=-3 z^2 cos(z)+(-z^3+3z)sin(z),
    F''=(-z^3-3z)cos(z)+3sin(z).

The interval certificate establishes h' negative at z=8.06294280055 and positive at z=8.06294280057, h'' positive throughout, and h positive there. There is a unique stationary point in this small interval, a strict local radial minimum. The enclosed values are

    k_* in [17.91765066788888,17.91765066793334],
    Delta in [2.14027348816640,2.14027349164225],
    c_r^2 in [36.08452558836081,36.08452559215768].

Here Delta^2=h(r0*k_*), c_r^2=r0^2*h''(r0*k_*)/2. Analytic Taylor expansion then gives, for radial momentum deviation s=|k|-k_*,

    Omega(k)^2 = Delta^2+c_r^2 s^2+O(s^3).

A narrow radial wavepacket thus has a local massive Klein-Gordon-like envelope dispersion to quadratic order. This is an emergent gap in the unchanged interaction, at a nonzero carrier momentum. It is not an exact global Klein-Gordon equation or a Lorentz-invariant mass. In three dimensions, for k=k_*n+q, the Hessian is 2*c_r^2*n*n^T: only the radial component q_parallel has quadratic stiffness, while transverse deviations enter at fourth order along q_parallel=0. The minimum is a sphere, not an isolated Lorentz-invariant rest point. The radial coefficient c_r is approximately 6.007 in original reference units and does not equal the original common-cone coefficient 1. It is a local curvature scale, not a front velocity. Also Omega^2=2 rho vhat(0)|k|+O(k^2) at the origin: the low-frequency phase branch is gapless and not relativistic in this effective approximation.

The instability threshold for the fixed sample z=8.066 is certified in [8014.306485903799,8014.306485903802], an improvement on the earlier selected z=5*pi/2 threshold of 8241.85. The numerical local minimization of -|k|/(2 vhat(k)) gives about 8014.3064055; a global exact critical density is not claimed. Changing density changes Delta, so the selected 7900 cannot be used as a prediction of a Standard Model mass.

## 4. Interpretation and reproduction

Two different results now coexist. Exact addition spectra in a finite occupied V15 sector do not obey the hypothesized common-cone relativistic identity. The same interaction creates a rigorously stable, gapped radial minimum of an effective collective dispersion, with an analytic local massive envelope. Neither identifies a Lorentz-invariant SM pole, a selected physical density, fermion flavor tensors or a conversion to eV. The next genuinely different physical test would be to derive the reference state and full quadratic dynamics from original graph constraints, then evaluate the physical spectral measures and all directional stiffnesses, rather than assigning the new Hartree gap to a measured particle.

Run OPENBLAS_NUM_THREADS=1 python verify.py with numpy, scipy and mpmath. Results include eight symmetric Ritz calculations, 11000 interval subdomains, exact bound formulas and the unchanged V15 source archive. SHA256SUMS records the proof, code, results, log and source archive. No original operator or monolith was modified.
