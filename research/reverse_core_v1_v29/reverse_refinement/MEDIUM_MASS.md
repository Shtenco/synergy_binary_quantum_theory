# V15: interaction-induced spectral lines and finite-density instability

12 December 2026. This supplement corrects an overbroad interpretation of the preceding vacuum no-bound-state theorem. It retains the original V15 reference scalar dispersion |p|, lambda=3/5 and r0=9/20 from verify_continuum.py, with v(r)=lambda (1-r^2/r0^2)_+^2. The unit torus is original; other sides L>2r0 and the finite-density limit are explicitly defined continuations. No Standard Model mass or energy calibration is fitted. Fixed density is a state-selection assumption, not a new term in H.

## 1. Exact positive spectral line on an occupied background

On the torus of volume L^3 let H_N=sum_i |p_i|+sum_{i<j}v(r_ij) on symmetric scalar states. Bounded nonnegative V_N and compact free resolvent imply self-adjointness and discrete spectrum. The torus |p| heat kernel is strictly positive (subordination of the heat semigroup); bounded real multiplication and the Feynman-Kac semigroup or positivity-improving perturbation imply a unique strictly positive normalized scalar ground state Psi_N. Translation invariance and uniqueness imply total momentum zero. For N>=2, E_N>0: a vector of energy zero would have to be constant (kernel of T_N) and simultaneously annihilated by the nonzero pair potential, which is impossible. E_1=0.

By tracing out one boson in Psi_N,

    E_(N-1) <= ((N-1)/N)<T_N> + ((N-2)/N)<V_N>.

Thus the exact addition energy obeys

    mu_N = E_N-E_(N-1) >= (<T_N>+2<V_N>)/N >= E_N/N > 0.

The normalized zero-momentum creation operator a_0^dagger has strictly positive matrix element <Psi_N,a_0^dagger Psi_(N-1)> by positivity of both wavefunctions. Consequently the positive-frequency addition spectral measure of the occupied ground state contains a discrete line at mu_N with nonzero residue. This is an exact interaction-induced line at zero total momentum in finite volume, absent for the empty scalar vacuum. It is not yet a Lorentz-invariant rest mass. In particular replacing H by H-mu N shifts the addition line; the background and its energy convention matter.

For N=2 in the P=0 fiber, H=2|p|+v(r), gap of the free kinetic energy g=4*pi/L, trial constant state. Write

    I1 = integral v = 32*pi*lambda*r0^3/105,
    I2 = integral v^2 = 512*pi*lambda^2*r0^3/3465,
    a=I1/L^3, sigma^2=I2/L^3-a^2.

Min-max gives the next eigenvalue >=g. If a<g, the variational and Temple inequalities give a-sigma^2/(g-a) <= mu_2 <= a. Also the ground state Fourier zero component obeys |c0|^2 >= 1-a/g, so the addition line residue >=2(1-a/g) in the convention a_0^dagger|1_0>=sqrt(2)|00>. On the original unit torus the analytic bounds are approximately 0.051349974755 <= mu_2 <= 0.052347909588, and residue >=1.9916685714. Fourier Ritz calculation with 729 modes and 128-point radial quadrature gives mu_2 approximately 0.0515256, numerical Temple range [0.0515254679,0.0515256573], residue approximately 1.999886954. The displayed refined range uses floating-point computations and is not an interval-arithmetic certificate. The constant-trial formulas are analytic. The dilute fixed-N limit still has mu_2->0.

## 2. An exact finite-density lower bound that survives volume growth

Divide the torus into M=m^3 equal cubes, m=ceil(sqrt(3)L/(u r0)), 0<u<1. Two particles in the same cube have distance <=u r0, so v>=w=lambda(1-u^2)^2. With occupancy n_j, the pointwise bound V_N >= (w/2)(sum_j n_j^2-N) >= (w/2)(N^2/M-N) holds for every configuration, regardless of correlations. Together with V_N>=0 and the partial-trace inequality this yields

    mu_N >= w max(N/M-1,0).

For sequences N/L^3 -> rho, L->infinity, one obtains

    liminf mu_N >= lambda(1-u^2)^2 max(rho*(u*r0/sqrt(3))^3-1,0).

For every rho>3 sqrt(3)/r0^3 (about 57.02 in reference density units) some u gives a strictly positive bound. No convergence of chemical potential or limiting pole residue is asserted; the rigorous statement is a lower limit on exact finite-volume addition energies. The bound also holds in the seven-channel reference continuum (positive one-body operator and rail-independent pair potential). The positive-ground-state residue proof above is only for the scalar sector. The order of limits is first the V15 fixed-N continuum at each finite L,N, then the volume/density sequence. Uniform simultaneous lattice removal at N proportional to L^3 is not claimed.

## 3. The original positive pair profile has negative Fourier components

The radial Fourier integral is exactly

    vhat(k) = 32*pi*lambda*r0^3 * [(z^3-15*z)cos(z)+(15-6*z^2)sin(z)]/z^7,
    z=|k|r0; vhat(0)=I1.

It follows by integrating u(1-u^2)^2 sin(zu)/z on [0,1]. At z=5*pi/2, vhat is strictly negative. This means the repulsive real-space interaction does not force homogeneous density. Use a normalized product orbital on a compatible torus, (sqrt(1-t)+sqrt(2t)cos(kx))/sqrt(L^3), 0<=t<=1, k=5*pi/(2*r0), L=12*r0/5=1.08 (third Fourier harmonic). Its exact N-boson trial energy change per particle from the constant orbital is

    Delta e(t) = A*t+B*t^2,
    A=|k|+2*rho_eff*vhat(k),
    B=rho_eff*(-2*vhat(k)+vhat(2k)/4), rho_eff=(N-1)/L^3.

This formula follows from the density Fourier coefficients: rho_0=1, rho_+/-k=sqrt(2t(1-t)), rho_+/-2k=t/2. It is an exact variational expectation in the many-body Hamiltonian, not a mean-field assertion about the true ground state. At the selected k, vhat(k)=-0.0010588210758, threshold rho_eff=-|k|/(2 vhat(k))=8241.8516777. For rho_eff about 9999.9047 the minimizing t in this trial family is 0.08879235 and lowers energy per particle by 0.16528373. At rho_eff about 19999.8095 the lowering is 3.69657866. Hence the uniform product condensate is not the energy minimizer above the stated threshold; the original potential already permits collective reorganization without adding interactions. This does not prove symmetry breaking in the exact many-body ground state, a stable amplitude-mode pole, or a relativistic massive particle.

## 4. Interpretation and reproducibility

The earlier fixed-finite-N infinite-volume no-bound-state result is unchanged. Its extrapolation to all backgrounds was too broad. Positive occupied-background spectral lines, a nonvanishing high-density addition threshold, and an exact variational inhomogeneity instability are now established in the unchanged V15 reference dynamics. They demonstrate an interaction-induced energy scale but not the electron/quark/SM rest masses: a Lorentz-invariant vacuum, dispersion poles and residues in a selected physical sector, internal flavor dynamics, and dimensionful normalization are not established by these bounds. The original five binary SM registers and V18 master gaps do not supply these missing physical identifications.

Run `OPENBLAS_NUM_THREADS=1 python medium_mass.py` with NumPy/SciPy. The script checks the analytic Fourier formula against independent quadrature at 301 points, evaluates the exact analytic bounds, computes Fourier Ritz estimates at 27,125,343,729 modes, evaluates finite-density bounds and variational energy changes. The original V15 zip is unchanged and included for provenance. No old scripts or monolith are rewritten.
