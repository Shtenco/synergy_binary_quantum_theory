# BQG relational information and ghost geometry — finite research gates

Date: 2026-12-06. Proposed research extension for `Shtenco/synergy_binary_quantum_theory`.
This package is a standalone candidate extension. It has not been committed to the remote repository.

## Reproduction

Requires Python 3.10+ and NumPy. Run:

```bash
python bqg_relational_gates.py > bqg_relational_results.json
```

The fixed seed is 20261206; the absolute residual threshold is 1e-11 (relative residual for the intrinsic flux metric test). The tests are reference controls, not independent experimental or physical validation. In the random flux test, ill-conditioned matrices (condition number greater than 30) are excluded explicitly.

## Exact finite results and scope

1. For G=(Z2)^q, the nontrivial real character embedding has Gram matrix `(2^q I - 11^T)/(2^q-1)`, of rank `2^q-1`. In particular q=2 gives a regular tetrahedral carrier. This does not derive the dynamical selection of q=2 or physical spatial dimension.
2. In the declared Pauli lift, `rho_x=(I+n_x.sigma)/2`. The transition probabilities yield `K_xy=2 Tr(rho_x rho_y)-1`. The ordered triple invariant `Tr(rho_x rho_y rho_z)=i det(n_x,n_y,n_z)/4` for distinct tetrahedral labels, with magnitude `1/(3 sqrt(3))`. The four effects `rho_x/2` give SIC tomography: `r=3 sum_x p_x n_x`. These are internal state-space identities, not physical spacetime distances.
3. Finite C8 gauge completion: on an oriented graph with incidence matrix B, charges m and link labels l obey `m+B l=0 mod 8`. A solution for fixed charges exists exactly when the sum of charges vanishes on each connected component. A spanning forest gives `8^(E-V+c)` solutions. Link shifts can compensate charge shifts. For the one-link states `u=(1,7,7)`, `v=(7,1,1)`, the state `(u+exp(i phi)v)/sqrt(2)` satisfies both constraints. Joint X and Y read out cos(phi), sin(phi); the reduced AB state does not depend on phi. This is a new candidate finite extension, not a derivation of the BQG Lorentzian constraint or a physical U(1) photon.
4. Independent orthogonal random masks r,s, independent of the signal x, give `E[r (r^T x)]=E[x]` and `E[r_i s_j (r^T x)(s^T x)]=E[x_i x_j]` when both probes read the same realization. The covariance follows by subtracting mean products. Full Walsh masks realize finite exact reconstruction. A physical quantum implementation requires a specified POVM / commuting measurement or symmetrized covariance protocol.
5. Classical tetrahedral flux metric: for the matrix A=[a b c] of edges from one vertex, F=(det A) A^(-T)/2 and Q=F^T F. Hence `g=A^T A=2 sqrt(det Q) Q^(-1)`. Q must be positive definite. Conversely, any positive Q produces a positive g and an oriented tetrahedron up to orthogonal frame. Gauge-invariant quantum flux bilinears are candidate sources; the overall area scale is an input. Nonlinear expectation-value replacement is not an operator identity.
6. Four-spin singlet counterexample: with spin-1/2 generators J=sigma/2, the two recoupling-channel matrices for J1.J2 and J1.J3 are diag(-3/4,1/4) and [[0,-sqrt(3)/4],[-sqrt(3)/4,-1/2]]. The triple operator T=[A12,A13]/i has eigenvalues +/-sqrt(3)/4. Both orientation eigenstates have mean Gram Q=I-11^T/4 and hence det(Q)=1/4, while <T^2>=3/16. The relative squared factorization defect is exactly 1/4. This rules out the naive identification of the mean-flux determinant and the quantum triple-square on the minimal spin carrier.
7. In a calibrated six-direction tangent readout y=J h, the Frobenius-coordinate J has squared singular values (1/2,1/2,1,1,1,2); its condition number is 2. Therefore the full symmetric tensor and its covariance are reconstructible. Common-mode removal loses the trace, leaving rank 5. The optical anisotropy ratio 0.9197582831241874 is reproduced only with the declared static Gaussian precursor, not predicted as an experiment.
8. The finite history `(1/sqrt(8)) sum_t |t> U^t |psi>` is invariant under simultaneous clock shift and system U if U^8=I. Conditional evolution follows the assumed U. It cannot derive physical time or a gravitational Hamiltonian.
9. Equal-time correlations cannot select dynamics: `H_s=s(p^2+omega^2 q^2)/2` has the same ground state for every s>0 but poles at s*omega. The full physical time-dependent correlator and constraints are necessary.
10. For physical Hermitian operators O_a, the positive-frequency spectral residue at a discrete energy is `R_ab=sum_n <0|O_a|n><n|O_b|0>`. It is positive semidefinite; rank identifies the number of linearly independent visible overlap vectors, not necessarily all degenerate physical states. A new infoton requires a gauge-invariant physical operator and additional spectral evidence, not merely a new name for an interpolator.

## Required physical gates (open)

- Derive the local finite phase model or a replacement from the actual BQG microscopic Hamiltonian and physical rigging map; verify compatibility with existing SU(2), spatial and Lorentzian Hamiltonian constraints.
- Derive positive, shape-matched physical flux/length observables, with a controlled semiclassical/refinement limit including factorization defects and physical scale.
- Compute normalized, causal, frequency-dependent physical correlators; verify the anomaly-free hypersurface deformation algebra and a stable Lorentzian metric limit.
- Derive the two-derivative diffeomorphism-invariant Einstein-Hilbert effective action, rather than assuming its hypotheses; determine G and Lambda or explicitly retain renormalized inputs.
- Compute the physical TT and information-operator spectral matrix, Ward identities, positive residues and regulator-stable pole/vertex tests. An independent infoton is not established by these reference gates.

## Upstream references

- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/main/MICRO_WALSH_QGEOM_BRIDGE.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/research/q2-relational-history-projector/Q2_HISTORY_CHARACTER_PROJECTOR_AUDIT.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/research/physicalization-scale-observable-prediction/PHYSICAL_CLOSURE_GRAVITY_LIGHT_CONSTANTS.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/main/research/infoton_graviton/PROGRAM.md
- Shapiro, Computational ghost imaging (2008), https://doi.org/10.1103/PhysRevA.78.061802
- Cao, Carroll, Michalakis, Space from Hilbert space (2017), https://doi.org/10.1103/PhysRevD.95.024031
- Cao and Carroll, Bulk entanglement gravity without a boundary (2018), https://doi.org/10.1103/PhysRevD.97.086003
- Hojman, Kuchar, Teitelboim, Geometrodynamics regained (1976), https://doi.org/10.1016/0003-4916(76)90112-3
