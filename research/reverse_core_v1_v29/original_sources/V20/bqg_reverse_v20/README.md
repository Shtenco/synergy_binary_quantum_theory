# BQG Reverse V20: exact obstruction and spatial-covariant extension

2026-12-12. Scope: the frozen fixed-Q4 V41/V42 Lorentzian Peter-Weyl candidate, with symmetric absolute volume and original coefficients H_v=-(2/3)E_v+(16i/9)(L_v-L_v^*). V19 is the input; no SO(5) K5 rerun, no fresh amplitude evaluation, no changes to the microscopic operators. The new results are algebraic, valid for arbitrary spins on the common finite-spin cylindrical domain. A moving-node extension is a new reference construction, not derived from binary histories. It does not establish full HDA.

## 1. Exact fixed-node DH obstruction

Let x_v be distinct points in an open spatial chart and H[N]=sum_v N(x_v)H_v. Assume an off-shell common domain containing the cylindrical states on which H_v is nonzero. For each v and direction a there is a smooth lapse N with N(x_w)=0 at every node and partial_b N(x_w)=delta_vw delta_ab. One construction on a finite grid uses N=(x^a-x_v^a)L_v(x)^2, where L_v(x_w)=delta_vw; multiply by a smooth cutoff equal to one near the nodes if necessary. The same jet prescription is possible on arbitrary distinct nodes using disjoint bump functions.

Take a smooth shift xi equal to e_a near x_v. Then H[N]=0 identically but H[xi.dN]=H_v. For ANY proposed D[xi] on the common domain,

    [D[xi],H[N]]/(i hbar) - H[xi.dN] = -H_v.

Thus exact DH with continuum scalar lapses cannot hold on a fixed node-evaluation carrier with nonzero H_v. This is independent of amplitudes, ordering and spin cutoff. It does not rule out a convergent refinement limit with fixed smooth smearing tests, a deformed discrete algebra, or a graph-moving Hamiltonian. The jets can depend on the graph resolution.

Using V19's imported V12/V16 overlapping-square certificate, for every normalized all-half state psi the norm of this residual is strictly greater than sqrt(12)*(179/10000)=0.0620074189109658. The sign convention Hbar_v of V19 does not change the norm. The bound inherits the interval/rounding and basis-identification assumptions of V12/V16/V19; the no-go identity itself does not require those numerical bounds.

## 2. Exact spatial DD and DH on a moving-node bundle

Let C=Conf_16(Omega) be the ordered configurations of distinct points in a spatial open set. Consider L2 half-densities on C tensored with the fixed abstract Q4 Peter-Weyl Gauss Hilbert space. Use the invariant dense core of smooth compactly supported half-densities tensored with finite-spin cylindrical vectors. The intrinsic edge labels are carried along; no active change of spin labels is imposed. H_v is the unchanged vertical (fiber) operator, and H[N](X)=sum N(X_v)H_v. For smooth compactly supported spatial vector fields define

    L_xi = sum_v (xi(X_v).partial_Xv + (div xi)(X_v)/2),
    D[xi] = i hbar L_xi.

With this sign convention [L_xi,L_eta]=L_[xi,eta]. Differentiating the node-evaluation smearing gives [L_xi,H[N]]=H[xi.dN]. Both identities are exact on the core, so DD and DH have the standard i hbar factors. This is a spatial coordinate transport construction with external spatial charts, not an independently derived physical D constraint. No claim of implementing all diffeomorphism transformations of flux metric components, global metric dynamics, or full gravitational HDA follows from these identities.

## 3. Exact HH obstruction in this extension

Let X_v^a be multiplication by the node position (the common core is stable under this multiplication). Each unchanged vertical H[N] commutes with X_v^a, hence so does its HH commutator. The geometric spatial generator for a matrix-valued shift beta^a=q^{ab}(N partial_b M-M partial_b N) would have a symmetrically ordered first-order differential part i hbar beta^a partial_a; any zeroth-order term commutes with the coordinates. Therefore [D[beta],X_v^a]=i hbar beta^a(X_v) on the core. Exact HH would force beta^a=0 for every pair of lapses, and independent lapse jets then imply q^{ab}=0. This is incompatible with a nondegenerate spatial structure function. Equivalently, the V19 currents J_e are still vertical operators; they cannot by themselves realize the geometric coordinate translation action on this enlarged bundle. This obstruction is specific to this unchanged vertical extension and the declared geometric D; it is not a global no-go for BQG.

## 4. Why a scalar first-order normal generator on spatial positions alone is insufficient

Suppose a proposed normal-deformation differential symbol on C is node-local and scalar: X_N=sum_v N(X_v) A_v^a(X) partial_{v,a}. Coefficients may depend on all positions. Choose N=1 at one node v, zero at others, and M=0 at every node with arbitrary gradient g only at v. Then the commutator symbol at that configuration is A_v^a A_v^b g_b in component v. All derivatives of A and all other components cancel because M vanishes at the nodes. If matching the geometric shift symbol (up to the common global sign), q is proportional to A_v A_v^T, so rank(q)<=1. No such scalar first-order position-only completion can produce a nondegenerate three-dimensional metric. This does not exclude matrix-valued symbols, additional embedding/normal degrees of freedom, higher-order or nonlocal operators. In particular it motivates deriving normal embedding data from actual causal graph histories (not adding an ADM Hamiltonian by hand).

## 5. Reproduction and next gate

Run python verify.py with SymPy. It uses an arbitrary 4x2x2 grid only as a coordinate labelling of the 16 nodes, not a physical embedding of Q4 or a derivation of three dimensions. It verifies 768 exact lapse values, 2304 lapse derivative identities, 448 DD and 392 DH polynomial identities, 3 symbolic position-commutator identities and 9 rank-one minors. The analytic proofs above apply beyond those finite checks. V19 input manifest also checked. No new full PW commutator amplitudes were computed.

Next gate: derive a nonvertical normal-deformation action from the actual causal graph-history amplitudes, with [H[N],X] nonzero and the metric independently measured from the same geometry; check mixed commutators and regulator/domain control. For example a normal embedding coordinate would permit an independent time-normal and a varying spatial tangent plane, but its existence and operator transport must be derived rather than assumed. A purely imposed embedding representation is only a kinematic construction. No new GitHub writes.

Pinned sources:
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/68d65a5cb06b284a1761ba6abf135befff00d592/research/relational_ghost_geometry/v56/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/907c6950a1/research/hidden_dimensions/v12/bqg_v12/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/bf8b6781fd/research/hidden_dimensions/v16/bqg_v16/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/commit/86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9
- Local V19 predecessor: bqg_pw_hda_v19.zip (not published in GitHub in the preceding turn).
