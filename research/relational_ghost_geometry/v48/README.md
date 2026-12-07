# V48: QFI–information–constraint integration (2026-12-07)

Scope: exact finite all-half Q4 kinematics. Not a certificate of the full BQG Hamiltonian, physical history, HDA, graviton or infoton. The star constraints below are inferred from the chosen code, not derived from fundamental dynamics.

## Restored evidence
Main pinned at bac4872ac7c04c5fe31a7a73552ad9a7fa327e12. V46 verifier: c51b8789ddbb01cbdcce249cd7b908884765ab4e. V47 branch-head inventory: a2e7d2364ee765d7e9bc54c7363de4e7ba547169.
- BQG_LOCAL_INFORMATION_RESISTANCE_METRIC.md: relative-twist QFI conductance, exact critical XX reference, chosen length scale.
- BQG_QFI_SPECTRAL_DIMENSION_RESULT.md: exact homogeneous-lattice calibration, not selection of dimension.
- BQG_TOPOLOGY_FREE_EMERGENCE_RESULT.md: negative topology-free valence-4 surrogate, N=500 plateau 1.232 +/- 0.030, not 3.
- BQG_MANY_NODE_FREE_FERMION_MAPPING.md and BQG_SHARP_ANALYTIC_CAUSAL_CONE.md: reduced XX chain and analytic cone, not full BQG physical time.
- REGGE_EH_CUBIC_BRIDGE.md: independent Regge/EH finite comparison, quadratic and cubic extrapolations 0.497924 and 0.491859 toward 1/2.
- Q2_RELATIONAL_HISTORY_PROJECTOR.md: finite C8 clock-system positive control, not derived physical clock.
- TT_PROPAGATOR_FIRST_PASS.md: reduced two-polarization pole, bare eta_iso=-1/45, not physical interacting pole.
- CONSTANTS_ZERO_FIT_LEDGER.md: G normalization and Lambda not derived; Maxwell stiffness not derived. Common physical photon/TT cone is a gate.
- UNIFIED_PHYSICAL_COSMOLOGY_INTERFERENCE.md: interference and lensing reference identities; Born rule and physical Maxwell derivation open.
- BQG_PROOF_INDEX_20261119.md at 131d9d180c90f9e578d0a8c713e5e74f62b1c7d4: conditional mirror covariance and finite Wilson-Dirac gate, beta=0.37 supplied.
- External comparator: arXiv:2611.03596, operational reconstruction of a pre-existing Minkowski causal structure from reward based on field correlations; not background-free generation.

## New exact computations
Q4 vertices 0..15, three uniform orbits of size 96 from seeds 1782,6030,1020 under translation and coordinate-permutation/sign action of V46. All code configurations have 4 ones in each parity half. All 1224 one/two-site cross partial-trace blocks checked. Pair marginal is I4/4 except distance 2 where diag(5,7,7,5)/24. Relative-twist local QFI vanishes; global pure-state Bures matrix for site Z/2 rotations is (6I-A2)/24, eigenvalues 0 (2), 1/4 (8), 1/3 (6). Rank 14, two connected components.

T=sum_e (XX+YY)/2. PTP=0, PT^2P=[[16,8,8],[8,24,0],[8,0,24]]. Same-edge terms 32 yield 16I, 192 ordered incident pairs vanish, 800 ordered disjoint pairs yield the remaining nonscalar matrix. Global pure-state QFI for T is four times its variance.

On the invariant balanced 72-orbit carrier with inner-product D=diag(orbit sizes), every nearest-edge exchange quadratic form is DT/32; its oriented coherence form is DT/64. For pair block [[b,c],[c,b]], F_Q=8c^2/b (b>0), zero for b=0. Thus zero mean T implies zero nearest-edge twist-QFI under all T evolution and on ker T. This is not a general obstruction for other physical generators.

Reduced support Gram matrices for the mixed code P/3: all 16 singles, 120 pairs, 560 triples have full rank. Of 1820 four-site subsets, 1804 rank 16 and exactly 16 rank 14; singular subsets are open vertex neighborhoods N(v), kernels spanned by 0000 and 1111. Full ranks certified modulo prime 101, singular ranks/nullspaces over Q. No nonzero operator supported on at most three sites can annihilate the entire code, because the corresponding reduced state is faithful. The 16 inferred forbidden-pattern projectors C_v select a diagonal parent kernel of dimension 13924 (full), 5028 (weight 8), 3844 (four ones per parity half). These projectors are a diagnostic, not a microscopic prediction.

In the invariant weight-8 orbit sector, 31 orbits survive the star projectors (24 with parity balance). Exact intersection with ker T has dimension 3 in both cases. Code projection Gram = [[2376,-1082,-410],[-1082,997,197],[-410,197,1069]]/6113, rank 3. The projected code has distance 2, not 4: single-site Pauli compressions scalar; Z0 Z1 has distinct generalized eigenvalues 0 and (1917 +/- sqrt(4701873))/24452. This witnesses loss of protection. The nearest-edge QFI is still zero. No physical claims upgraded.

## Integration target
Use the actual common constraint map including full graph-changing H_E+H_L and independent D; its kernel, metric/volume and local observables must be computed on the same carrier with a verified intertwiner. The historical depth-6 and HDA work is not replaced by the above diagnostic. Next tests: common constraint kernel and code overlap, positive geometry, physical local/collective QFI, exact scalar-compression test, refinement stability, common physical retarded history with independent spectral channels. No fitting a parent Hamiltonian to the wanted particles.

## Reproducibility
All stated new finite calculations were run locally with exact rational arithmetic or integer modular rank certificates. Run the accompanying local verifier sources with Python 3.10+, SymPy and NumPy. The current pass is a targeted integration audit, not a rerun of all historical branch sources.