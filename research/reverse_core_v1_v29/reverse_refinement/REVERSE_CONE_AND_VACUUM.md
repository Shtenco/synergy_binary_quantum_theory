# V15 reverse cone: energy-selected scale, seventh-order cusp suppression, and vacuum selection

12 December 2026. This supplement uses the unchanged archived V15 reference network, its scalar continuum dispersion |p|, lambda=3/5, r0=9/20, and periodized positive pair potential. The original archive has 14 verified manifest entries. The periodic Hartree sector is a variational diagnostic, not the original full graph vacuum. No particle mass is fitted to experiment. The numerical root condition c_eff^2=1 is explicitly imposed; it is not derived from V15 dynamics.

## 1. Independent scale selection and reverse common-cone condition

For normalized periodic cubic orbitals with BCC reciprocal vectors G=k*g (g integer with even coordinate sum), write the cell-average Hartree energy per particle

    e(c,k,rho)=k sum_g |g| |c_g|^2 + (rho/2) sum_h vhat(k|h|)|n_h|^2,
    n_h=sum_g c_(g+h) conjugate(c_g).

At a stationary normalized orbital, differentiation along the stationary branch gives de/dk=partial_k e, because the orbital derivative is tangent to the unit sphere. Thus the independent variational scale equation is

    sum_g |g||c_g|^2 + (rho/2) sum_h |h| vhat'(k|h|)|n_h|^2=0.

This formula uses the original Fourier transform and no dispersion fitting. We minimize the energy numerically over k in [10.5,14.5] on the BCC stationary branch, starting from the first-star trial orbital. This is not a global phase or cell-shape optimization. The first-star radius is sqrt(2)*k. At rho=7900 the results are:

| modes | first-star radius | e-e_uniform | gap | c_eff^2 |
|---:|---:|---:|---:|---:|
|63|18.13506887|-9.11060721|47.60904695|0.699279935|
|171|18.20331991|-11.89704877|44.77618763|1.313246518|
|365|18.22322613|-12.53713744|42.63162805|1.233484951|
|665|18.22672091|-12.62929946|41.88645100|1.153433653|
|1099|18.22702851|-12.63757569|41.74839844|1.125891005|

All orbital stationarity residuals are below 2e-13, scale derivatives below 3e-6. The coefficients use analytic matrix derivatives and agree between three directions. The fixed-cell 1099-mode result 0.9710877161 from the previous supplement is therefore not a universal common-cone prediction: energy-selected cell scale gives c_eff about 1.06108 instead. These are finite-cutoff low-momentum coefficients, not front velocities or rigorous continuum limits.

The reverse diagnostic imposes the additional equation c_eff^2=1 and solves for rho on the numerically energy-selected branch. At 171 modes an eight-point density scan covers rho=6500 to 10000; c_eff^2 ranges from .719426 to 1.982875. Numerical roots and a finer near-root sample give:

| modes | rho | first-star radius | gap | c_eff^2 |
|---:|---:|---:|---:|---:|
|171|7087.268072612|18.179543473|41.615049429|0.999999999930|
|665|7266.375412914|18.206390756|40.138176142|1.000000000106|
|1099|7326.912|18.208735660|40.227371731|1.000009221983|

The last row is a single secant estimate after a timed-out 1099-mode root search, not a converged root. Actual additional 1099-mode samples bracket unity at rho=7325.419478 (c2=.9996410652) and 7441.452623 (c2=1.0275391377). An analytic implicit-function theorem would require nonsingular constrained Hessian and scale curvature, isolated eigenbranch, and nonzero total density derivative; these hypotheses are not interval-certified here. No exact continuum solution or uniqueness is claimed. Even a certified root of these two equations would still use c_eff=1 as an external physical constraint; the unmodified Hamiltonian does not select this rho on its own.

## 2. Stronger exact symmetry theorem: the |q| cusp is absent through degree six

In the preceding cubic proof define the analytic matrix K(q,t) by replacing only the zero reciprocal momentum kinetic diagonal |q| with t in both blocks of the Bloch Hamiltonian. Let a simple isolated nonzero eigenfrequency Delta at (0,0) transform as the one-dimensional sign-product character chi(R) under signed coordinate permutations R. Assume a fixed finite symmetric cutoff, or an analytic isolated branch on a fixed common domain. K(Rq,t)=U_R K(q,t) U_R^-1. Choose analytic right and left vectors r,l with l^T r=1 and a fixed normalization using the left vector at the origin. Uniqueness and the normalization yield r(Rq,t)=chi(R) U_R r(q,t), and the analogous transformation for l. Under reflection of coordinate i the zero Fourier coordinate of U_R is unchanged while chi=-1. Every zero Fourier component of r and l is therefore an analytic odd function of each of q_x,q_y,q_z. It is divisible by q_x q_y q_z, for all small t.

The exact derivative of the simple eigenvalue is

    partial_t omega = l^T (partial_t K) r.

The t perturbation acts only between zero Fourier coordinates. Consequently partial_t omega and partial_t (omega^2) are both divisible by q_x^2 q_y^2 q_z^2. Integrating in t from zero to |q| gives

    omega(q,|q|)^2 = omega(q,0)^2 + O(|q|^7).

Moreover the equality is exact on any coordinate plane within the isolated branch neighborhood. The analytic function omega(q,0)^2 is separately even in each q_i and permutation invariant. Hence the stronger expansion is

    omega(q)^2 = Delta^2 + a |q|^2
       + b sum_i q_i^4 + d sum_(i<j) q_i^2 q_j^2
       + sixth-order cubic invariants + O(|q|^7).

The possible nonanalytic term starts no earlier than degree seven, rather than the earlier generic O(|q|^3) bound. This is an exact all-cutoff symmetry improvement under the simple-branch hypotheses. It neither makes b,d vanish nor forces d=2b (rotational fourth order) or a=1. A Lorentz-covariant isolated stable pole in the specified energy and momentum normalization requires omega^2=Delta^2+|q|^2, including vanishing of all fourth and higher-order coefficients, not just a=1. This is a test of the dispersion, not a proof about every collective sector.

At the 665-mode inverse solution, direct spectral computations with h=.125 give the residual (omega(h a)^2-Delta^2-c_eff^2 h^2)/h^4 of -.009198882, -.007825678 and -.007369275 along (100), (110), (111), respectively. At 1099 modes near the inverse solution the corresponding values are -.009251259, -.008695558, -.008511495. Results at h=.5 and .25 are recorded independently. Nonzero, direction-dependent quartic residuals persist at these truncations. They are numerical evidence against exact Lorentz dispersion of this branch, not interval-certified fourth-order bounds for the full continuum. The same diagnostic at the original fixed cell was also repeated. Matching the quadratic speed does not eliminate these residuals.

## 3. Exact vacuum selection for the unchanged V15 reference Hamiltonian

On a finite torus the unmodified continuum H_N=sum_i K(p_i)+sum_(i<j)v(r_ij) is nonnegative. Its one-particle kinetic kernel consists of the constant scalar mode (the archived zero tensor mode convention is gapped). For N>=2 any zero-energy vector must be in the kernel of both positive terms, hence constant scalar in all particle coordinates; but v is strictly positive in a neighborhood of coincidence, so this constant vector cannot have zero interaction energy. Thus the zero-energy space on the finite-volume Fock sum is the vacuum and one constant scalar excitation. In the infinite-volume finite-particle Fock representation the set p=0 has measure zero and the kinetic form is strictly positive on every nonzero vector in N>=1; the vacuum alone is a normalizable zero-energy state. These arguments do not assert uniqueness in arbitrary inequivalent infinite-density representations.

For any fixed nonzero normalized periodic orbital its interaction integral W is strictly positive: the positive density has nonzero mass in some small subcell and v is bounded below by a positive constant on that subcell's pair distances. Thus the Hartree energy density rho*T+rho^2*W/2 is strictly increasing in rho>0 for that orbital; decreasing rho lowers the energy density, and the empty state has zero. This does not require differentiating a potentially discontinuous minimized phase branch. The exact high-density many-body lower bound from cell occupancies makes the exclusion quantitative. Divide a torus of side L into M=m^3 cubes, m=ceil(sqrt(3)*L/(u*r0)), 0<u<1, and use v>=w=lambda(1-u^2)^2 for pairs in the same cube. Then E_N/N >= (w/2) max(N/M-1,0). At fixed rho the limiting lower bound is (w/2) max(rho*(u*r0/sqrt(3))^3-1,0). For u=3/4 and rho=7326.912 this is about 3.05528 per particle, hence a strictly positive energy density >=22385.78 in model units. The actual computed Hartree energies relative to the empty vacuum are positive as well (181.72729 per particle at the fine near-root row). Comparing to the uniform state does not establish a vacuum lower than the empty state.

If the full constraints impose a nonzero conserved charge, fixed occupation, or a relational Hamiltonian different from this positive reference energy, that selection may be different, but it has not been derived here. A periodic physical local density also breaks translations; averaging its translated phases restores the one-point function but retains the connected classical order-parameter covariance sum_(G!=0)|n_G|^2 exp(iG.r), which does not cluster along lattice translations. A nonzero expectation of a conserved Lorentz-vector current J^mu=(rho,0) cannot be invariant under boosts. These latter statements are conditional on the density/current being physical observables; coordinate artifacts are not ruled out in full BQG. The reference BCC background is not a Poincare-invariant vacuum merely because a low-energy eigenbranch is isotropic.

## 4. Exact common-cone condition already in V15 and dimensional calibration

The archived V15 local generally covariant classical scalar completion has H[N]=1/2 int N(alpha*pi^2/v+v B^ij partial_i phi partial_j phi+2v U(phi)), v=sqrt(det q). Direct canonical variation and antisymmetrization cancel local potential derivatives and all undifferentiated-lapse products. The matter HH bracket is int pi partial_i phi alpha B^ij (N partial_j M-M partial_j N). For arbitrary scalar data the geometrical HDA with the same metric therefore requires alpha B^ij=q^ij, fixing the principal cone. This is the original exact V15 theorem, not a statement that the Bloch sector has that local Hamiltonian. For constant coefficients near a stationary scalar vacuum the linear mass squared is alpha U'' and remains independent of the HH condition. If an emergent local mode were identified with this covariant sector, its propagation cone would be fixed exactly and the mass would still require a dynamical potential curvature. The quartic residuals above diagnose why such an identification cannot be made solely by matching the low-momentum speed.

In units c=hbar=1, rescaling x=r0*y in the reference continuum gives H=(1/r0)[sum |p_y|+(lambda*r0) sum f(|y_i-y_j|)], with dimensionless density rho*r0^3. Thus dimensionless gap and mass ratios depend on dimensionless parameters and the selected state; converting an isolated relativistic gap to eV requires the physical value of hbar*c/r0 (and the identified time generator). The archived V15 observer-scale threshold is expressed in microcell spacings and explicitly does not fix a dimensional length. No such calibration or identification of these bosonic modes with the observed fermion flavor multiplets has been established. The earlier arbitrary Yukawa matrices preserving the chosen gauge generators supply a separate nonuniqueness witness. No empirical particle mass was inserted.

## 5. Reproduction and scope

Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify.py opt, then verify.py scan and verify.py fixed. Run reverse_cone.py 3 5 to repeat the two roots. For the finer sample run reverse_cone.py --sample 6 7326.912. Start with a fresh results.json or remove it to avoid duplicate rows. cubic_reference.py is the previous verified computational source, unchanged. results.json and run.log contain the actual new runs; the 1099-mode root search stopped at the recorded bracket due to the execution time limit. No global Bloch stability, continuum spectral convergence, exact common-cone root, full Lorentz invariance, physical graph-vacuum selection or SM masses are inferred from numerical samples. The exact contributions are the scale-stationarity identity, improved symmetry expansion and the reference-vacuum selection argument. No original V15 operator or monolith is changed.
