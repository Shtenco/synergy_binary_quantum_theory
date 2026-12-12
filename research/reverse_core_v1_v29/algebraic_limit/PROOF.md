# Reverse Core V1–V29: continuum commutator forms and the mass threshold

## Provenance and scope

Original V11 and V15 archives are included unchanged. All 25 entries of their internal manifests were verified before running the original `verify_embedding.py` (V11) and `verify_network.py` (V15); both passed. The new verifier uses arbitrary-precision Gaussian integers for its Fourier tests. This pass does not rerun every historical script or change the graph-changing amplitudes. The torus is a diagnostic for the scalar continuum sector, not a fundamental topology of BQG. V17's original ZIP is not recovered in this pass.

## 1. Removing the regulator *after* taking the HH commutator

Use the original V11 free scalar CCR diagnostic, now allowing a smooth spatially varying positive reference metric q on the torus. Write v=sqrt(det q), B^{ij}=v q^{ij}. The scalar Hamiltonian and canonical spatial generator are

    H[N]=1/2 integral N (pi^2/v + B^{ij} d_i phi d_j phi + v m^2 phi^2),
    D[xi]=integral pi xi^i d_i phi.

Set M_N=N/v (a multiplication operator) and L_N=div(N B grad)-N v m^2. Their linear Hamiltonian action on canonical field data is

    A_N = [[0,M_N],[L_N,0]].

On arbitrary smooth data and for arbitrary smooth real lapses N,M, the product rule gives

    M_N L_M - M_M L_N = beta^i d_i,
    beta^i=q^{ij}(N d_j M-M d_j N).

Indeed the second derivatives and all undifferentiated-lapse products cancel. The mass term cancels as well. Since L_N is formally symmetric in the coordinate measure, the bottom diagonal block is the negative adjoint of the top block, namely div(beta .). Therefore [A_N,A_M]=A_D[beta] exactly. This uses the full inverse metric, not its linearization. In an embedded history the variations of q under normal deformations are proportional to the local lapse; the extra normal-metric variation of these scalar actions cancels on antisymmetrization.

Let P_K be the orthogonal projection on real Fourier modes in a symmetric cube, using canonical real coordinates on this finite-dimensional symplectic space. Project the multiplication and differential operators to obtain A_{N,K}. For fixed smooth test functions, Fourier projection converges in every Sobolev norm, multiplication by smooth coefficients is continuous in those norms, and L_N has order at most two. It follows that P_K A_N P_K A_M P_K f converges to A_N A_M f in every Sobolev norm, and the reverse product does too. Thus the regulated *commutator* converges on smooth classical test data, even though no such assertion is made about vacuum-domain convergence of the quantum generators.

For any finite K the quadratic Hamiltonians in real canonical variables have exact Weyl quantization:

    [Op_W(H_{N,K}),Op_W(H_{M,K})]=i hbar Op_W({H_{N,K},H_{M,K}}).

The Moyal series truncates because both symbols are quadratic. Subtracting vacuum energies from H does not alter the commutator. The bracket symbol is a symmetrized phi-pi quadratic, with no independent central term. In a time-reversal invariant real-mode Gaussian reference representation its vacuum expectation is zero (symmetric position-momentum covariance zero). Its matrix elements between fixed finite-mode, finite-particle states depend on only finitely many external mode coefficients, since it is normally ordered with zero vacuum expectation. Each coefficient converges by the preceding Sobolev argument. The limiting matrix elements are precisely those of the normally ordered formal D[beta]. Consequently

    lim_K <u,[H_{N,K},H_{M,K}] w> = i hbar <u,:D[beta]: w>

for fixed finite-mode, finite-particle u,w. The right hand side denotes the quadratic form on that dense algebraic test domain, not a claim of an operator mapping the domain into the Hilbert space. Use a positive reference frequency for every mode, including the zero mode if the tested scalar is massless. The result covers the V11 reference torus with smooth fixed q. It does not contradict the earlier linear divergence of ||:H_K[N]:Omega||^2: the two ordered products may diverge separately and their difference has finite matrix elements. No assertion is made about a common self-adjoint local Hamiltonian domain.

## 2. DH and DD with the correct metric variation

A_D[xi] acts on scalar field data by xi.grad phi and div(xi pi). Its commutator with A_D[eta] gives A_D[[xi,eta]]. For fixed coefficient q, the mixed identity is

    [A_D[xi], A_N(q)] = A_{xi.grad N}(q) + delta_{Lie_xi q} A_N(q).

Here delta is the first derivative with respect to q, holding the material lapse fixed. This follows directly from Lie derivatives of the density v and the contravariant tensor density B. The additional term must be retained; it is cancelled by the geometric variation in the covariant algebra over changing embeddings. This is consistent with the original V11 exact geometric HDA and the V21 lift. A matter-only commutator at fixed q is not full DH. The exact algebra of derivations of CCR and geometric coefficients does not detect a central term; no full quantum DH operator-form convergence is claimed here. In particular q remains a commuting smooth coefficient in this calculation, so this is not the interacting quantum ADM algebra for a dynamical quantum metric.

The new exact regression covers three positive smooth shear metrics q=E^T E (det E=1), three real Fourier-polynomial lapse pairs, three mass squares, 27 input modes and both canonical slots: 1458 tests of each identity HH, DH with metric variation and DD, total 4374. All use arbitrary precision integer pairs. For projected HH, 1179/1458 cases fail at K=1, 588 at K=2, 156 at K=3, 108 at K=4 and zero at K>=5 when comparing entire projected outputs. When testing only the fixed external band |k_i|<=1, there are zero mismatches already at K>=3. These are finite-band exact cancellations, not an extrapolated numerical fit. For general smooth coefficients the convergence proof above replaces finite-band saturation.

## 3. What the unchanged V15 actually predicts about mass

In V15 the exact number operator commutes with H, and the pair interaction vanishes on the vacuum and one-excitation spaces. Thus the exact vacuum two-point poles on the scalar and TT channels are |k| for every lambda, including the interacting theory. This was already proved in the original V15, and the verifier again checks the exact kernel, two-particle interaction and Heisenberg equations. A nonzero one-particle mass cannot be generated perturbatively or nonperturbatively by that number-conserving pair term in this vacuum. The four tensor spectator bands have E=|k|+Delta and E^2-|k|^2=Delta^2+2 Delta |k|, so their gaps cannot be interpreted as relativistic rest masses.

One can additionally rule out a positive bottom-of-spectrum rest gap in the scalar multiparticle reference continuum for a thermodynamic extension of V15. Extend its unit torus to a torus of physical side L, retaining the same |p| dispersion and the original nonnegative finite-range pair profile f(r)=(1-r^2/r0^2)_+^2, lambda=.6, r0=.45. This is an explicitly stated thermodynamic extension, not a change to the original unit-torus results. In the continuum take n bosonic scalar excitations at total momentum zero. The normalized constant trial wavefunction on the n-particle torus has exactly zero kinetic energy and pair expectation lambda times integral f/L^3 for each pair. Positivity and the variational principle give, for L>2r0,

    0 <= E_min(n,L,P=0) <= n(n-1)/2 * lambda * (32 pi r0^3/105) / L^3.

The integral follows by integrating 4 pi r^2(1-r^2/r0^2)^2 over [0,r0]. For two scalar excitations in the P=0 fiber the unperturbed relative kinetic operator has unique zero vector (constant) and gap g=4 pi/L. Since f>=9/16 on the ball r<=r0/2, write w=9 lambda/16, p=vol(B_{r0/2})/L^3, and apply the original V16 two-projection estimate H>=g(I-P0)+wQ. This gives the rigorous lower bound gwp/(g+w)>0 in finite volume. Both bounds tend to zero. Independent numerical quadrature of the original interaction agrees with the exact integral 0.08724651597969368. The new results are analytic bounds, not eigenvalues inferred from simulations.

For the two-scalar infinite-volume fiber at arbitrary total momentum P, the free relative dispersion is |P/2+k|+|P/2-k|>=|P|. The interaction is nonnegative. Conversely choose a smooth even normalized wavepacket supported near k=0; its kinetic expectation approaches |P|. Translate the packet to arbitrarily large positive/negative relative positions and take its normalized even sum to respect bosonic symmetry. Cross terms go to zero by Fourier decay/Riemann-Lebesgue, and the expectation of the bounded compactly supported interaction goes to zero. Therefore inf spectrum in this scalar fiber is exactly |P|. No positive massive bound state below the continuum can be generated by this specific repulsive term; the statement does not rule out embedded eigenstates, resonances, other sectors or different dynamics. No SM Yukawa parameters have been derived. The earlier mass non-identifiability result remains applicable to the encoded SM completion.

## 4. What is and is not established

A new weak-form continuum HH theorem for the scalar reference sector avoids the V11 common-vacuum-domain obstruction. The full nonlinear geometrical algebra on CCR derivations with the appropriate metric variation is recovered, and the finite Fourier calculations verify the relevant signs and identities without fitting. These are not a full continuum physical HDA for the independent noncommuting gravitational degrees of freedom of BQG. For that claim one still needs a microscopic-to-continuum identification of all three constraint commutators, including quantum metric variation, physical domains and any central terms. The new mass theorem determines the threshold of the unmodified reference sector and explains why it cannot produce the desired SM masses by its existing interaction. No numerical particle-mass prediction or unconditional full quantum gravity proof is claimed.

## Reproduce

`python verify.py` (Python 3, numpy). Original archived V11 and V15 verifier logs and manifests are supplied. The original V11/V15 ZIPs can be unpacked separately and their `SHA256SUMS` verified before running `python verify_embedding.py` / `python verify_network.py`. The previously assembled SM+GR monolith is included without modification; it was not rerun in this pass.
