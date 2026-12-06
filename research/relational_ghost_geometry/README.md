# Реляционная информационная геометрия и коллективный предел BQG

2026-12-06. Research extension, not physical closure. [V1 finite gates](v1/README.md); [collective quadrature](collective_gate.py). Run python collective_gate.py (NumPy). The original V1 README is preserved as historical provenance; its statement that V1 was not uploaded refers to its creation time.

## Exact results and assumptions

For q=2, Walsh character orthogonality gives the tetrahedral Gram matrix K=(4I-11^T)/3. Pairwise pure-qubit overlaps yield K=2p-1; triple Bargmann invariants distinguish orientation in a fixed representation. A finite C8 gauge-link model preserves relational phase after local Gauss averaging. For classical nondegenerate tetrahedra, Q=F^T F with three oriented area vectors gives g=2 sqrt(det Q) Q^{-1}. These are finite kinematic constructions, not emergence of a spacetime metric from physical BQG histories.

## Collective limit

N independent volume eigenstates retain the original factorization defect if the local invariants are averaged. Instead choose N=2j symmetric spin-1/2 constituents per face and the regular Walsh normals n_f. Project the four-face coherent product by the exact diagonal SU(2) Haar projector P_G. Normalize by Z_j=<Phi|P_G|Phi>. This is an assumed family of states, not a dynamically selected BQG vacuum.

For g=exp(-i theta.sigma/2), log <n|g|n>=-i n.theta/2-(theta^2-(n.theta)^2)/8+O(theta^3). Since sum n=0 and sum n n^T=4I/3, the overlap exponent is -2j theta^2/3+O(j theta^3). The modulus has maxima only at the two central group elements (nonparallel normals); their phases agree because there are four faces of equal spin. On the complement of their neighborhoods the integrand is exponentially suppressed. Local Gaussian stationary phase gives Z_j~C j^{-3/2}, C>0. For a fixed-degree invariant polynomial in J/j, the coherent weak symbol tends to the classical polynomial uniformly near these saddles; away from the saddles polynomial insertions remove only finitely many powers from the exponentially suppressed overlap. Hence its normalized expectation converges to its classical value, with O(1/j) corrections by the Gaussian expansion (odd terms integrate to zero).

T=J_1.(J_2 x J_3). Therefore <T>/j^3 -> det(n_1,n_2,n_3), <T^2>/j^6 -> 16/27. By tetrahedral permutation symmetry and exact Gauss closure, <J_i^2>=j(j+1), <J_i.J_k>=-j(j+1)/3 for i!=k. Thus det <Q>=(16/27)[j(j+1)]^3 and D_j=1-<T^2>/det<Q> tends to zero with O(1/j). This proves a local, selected-state semiclassical limit, not the physical selection or refinement theorem.

Numerical quadrature orders 36 and 48: max difference across T/j^3, T^2/j^6, D and relative T variance = 1.222e-9 (not rigorous interval certificate). D at j=.5,1,2,4,8,16,32,64,128: .25,.3671875,.3503521,.2505361,.1517723,.0840981,.0443607,.0227954,.0115565. Nonmonotone at small spin. At j=128 relative T variance 4.44435e-8. The 1024 constituents refer to four faces times 256 spin-1/2 constituents, not 1024 independent tetrahedra.

## Physical gates (all still open)

1. Show microscopic Hamiltonian selects this family or a different family with controlled connected moments, and derive spin/scale map rather than identify N with graph refinement. Show shape matching under gluing and uniform nondegeneracy.
2. Construct physical projector and relational observables with positive inner product, Lorentzian histories and physical connected correlators. For F(Q)=2 sqrt(det Q) Q^{-1}, derivative dF=F tr(Q^{-1}dQ)/2-2 sqrt(det Q) Q^{-1}dQ Q^{-1}. Uniform spectral bounds on normalized Q are needed to control propagation of errors; expectation of nonlinear quantum operators is not evaluation on expectations.
3. Derive anomaly-free HDA with inverse physical metric as structure function on refinement, not impose ADM. Under locality, metric-only canonical variables and the appropriate HKT hypotheses, recover GR dynamics; under four-dimensional diffeomorphism invariance and leading two derivatives, Einstein-Hilbert EFT is conditional. G, Lambda and matter remain to be determined.
4. Infoton: use a gauge-invariant collective candidate O_I, not an internal local j=2 carrier. Compute physical spectral matrix of h_TT and O_I, positive pole residues and regulator-stable independent one-particle pole or rank >=2 at a common pole, with degeneracy and multiparticle controls. A common rank-one pole is compatible with two interpolators of the same excitation. Absence of an overlap is not universal nonexistence. No independent infoton established.

## Next falsifiers

D_j fails to vanish in dynamically selected states; shared-face shape mismatch persists; physical projection destroys candidate correlations; HDA anomaly does not vanish; spectral weight is negative or no independent stable pole. Any of these blocks promotion. Existing physical gates and proved registry counts remain unchanged.

## V3 — Original dynamics selection audit

[Report](v3/README.md), [executable](v3/w5_dynamic_selection.mjs), [results](v3/w5_dynamic_selection_results.json). Original archived Euclidean W5 positive form reanalysis: no zero sector, local j=2 Walsh probe overlaps the unique minimum mode by only 30.2666%; normalized heat filtering selects that mode and erases the distinction between mirrored probes. This is a restricted Euclidean diagnostic, not a physical selection theorem. Full Lorentzian joint amplitudes and all-node refinement remain open.
