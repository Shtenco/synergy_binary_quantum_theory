# BQG Reverse V21 — inverse normal geometry and multi-clock history transport

2026-12-12. Continuation of V19/V20, frozen Q4 Peter–Weyl E+KKV word operators H_v, unchanged coefficients. This is an exact *constructive embedding extension* and a necessary multi-clock compatibility identity, not an unconditional proof of microscopic physical HDA. No new PW amplitudes, physical graph metric, physical relational clock, continuum limit or self-adjoint physical Hamiltonian are established. The reference embedding, a common Lorentz frame, and a choice of coherent multi-clock summation are extra inputs. No repository changes.

## 1. Inverse normal variation from a normalized pair of null directions

Assume local compatible history cuts admit a smooth spacelike embedding X(y) in flat Lorentzian 4-space, with future unit normal n, tangent frame e_a = partial_a X, and q_ab = e_a dot e_b > 0. The common Lorentz scalar product and normalization are assumptions here, not consequences of abstract graph support. More general curved ambient geometry requires covariant differentiation; the flat reference suffices for the algebraic construction. On an orthonormal spatial frame u_i, normalized opposite null vectors k_i^+/- = n +/- u_i determine n = (k_i^+ + k_i^-)/2. Merely knowing the rays, without the normalization and compatibility, does not do so.

Define material smearings N(y), xi(y) and deformation derivations on functionals of X by delta_N X=N n, delta_xi X=xi^a e_a. Material smearings are held fixed under these variations (this differs from V20's ambient-position smearings). Variations commute with y derivatives. Differentiate n dot n=-1 and n dot e_a=0. Because delta_N e_a=(partial_a N)n+N partial_a n and n dot partial_a n=0, one obtains

    delta_N n = e_a q^{ab} partial_b N.

No gravitational field equations or HDA are used. Also delta_N q_ab=2 N K_ab for K_ab=e_a dot partial_b n, symmetric on smooth embedded cuts. Spatial deformation of n is delta_xi n=xi^a partial_a n. Consequently, acting on X,

    [delta_N,delta_M] X = -delta_beta X,
    [delta_xi,delta_N] X = -delta_(xi^a partial_a N) X,
    [delta_xi,delta_eta] X = -delta_[xi,eta] X,
    beta^a=q^{ab}(N partial_b M-M partial_b N).

Since these evolutionary derivations prolong to jets and satisfy Leibniz, equality on X and its derivatives gives the identities on smooth local jet functionals. This is the standard hypersurface embedding geometry recovered by the reverse normal-variation calculation. The metric is not fitted: three independent choices N=1, M=0 with prescribed gradients dM at a point give a 4x3 displacement response R=-e q^-1. The inverse tensor is recovered by the dual tangent frame: q^-1=-q^-1 e^T g R. In this inverse formula the dual tangent frame must be known independently. This does not independently derive the metric from an unembedded graph.

Q_A=-i hbar delta_A then satisfies the standard i hbar DD/DH/HH signs as a formal differential-operator representation on embedding functionals. For HH the field-dependent beta denotes the corresponding deformation vector field, not an unspecified product of noncommuting metric and D. No claim of a self-adjoint representation on a continuum Hilbert space or of quantization of the gravitational metric; the embedding metric here is a commuting multiplication function.

## 2. Reverse multi-clock transport from the unchanged microscopic words

Let tau_v denote local clock readings, A(tau)=sum_v tau_v H_v, and choose the coherent history sum

    W(tau)=exp(-i A(tau)/hbar).

The coefficient of an ordered history word H_v1 ... H_vk is (-i/hbar)^k tau_v1 ... tau_vk/k!. This uses the original local operators; no alteration of E or KKV coefficients. At finite cutoff with Hermitian matrices this is unitary. For the unbounded original operators the equations below can be read as formal series on the finite-spin cylindrical domain, stable under each finite word, without asserting convergence, a common self-adjoint realization or a physical clock. Single-clock curves and the equal-clock curve are reproduced exactly in the finite matrix realization and formally otherwise. Choosing the exponential of the sum as the mixed-clock completion is not forced by the original support tree.

The connection B_v is not a fitted coefficient:

    B_v=i hbar (partial_v W) W^-1
       = integral_0^1 exp(-i s A/hbar) H_v exp(i s A/hbar) ds.

In particular B_v(0)=H_v and

    B_v=H_v+sum_{k>=1} (-i/hbar)^k ad_A^k(H_v)/(k+1)!.

The right Maurer–Cartan identity, from commuting ordinary mixed derivatives of W, gives

    partial_u B_v-partial_v B_u = [B_u,B_v]/(i hbar).

For any differentiable flat multi-clock transport with the same initial microscopic operators, the antisymmetric derivative at zero is therefore forced:

    (partial_u B_v-partial_v B_u)|_0=[H_u,H_v]/(i hbar).

For the exponential completion specifically, partial_u B_v|_0=[H_u,H_v]/(2i hbar). This recovers the V19 currents as the antisymmetric mixed response of local histories. The symmetric derivative depends on the completion. One must not replace B_v by constant H_v away from the reference cut if their commutator is nonzero.

## 3. Formal exact nonlinear HDA lift and its limits

Set tau_v=X^0(y_v), with material vertex labels y_v in the supplied reference embedding. Conjugate the entire differential representation by W:

    Qtilde_A = W Q_A W^-1 = -i hbar delta_A + i hbar(delta_A W)W^-1.

Hence all three HDA operator identities remain exact, including the full embedding-dependent structure function q^{ab}, which commutes with W. The normal term is

    Qtilde_N=-i hbar delta_N + sum_v N(y_v) n^0(y_v) B_v(tau).

On the flat reference cut X^0=0, n^0=1, its vertical part is exactly the original sum N(y_v) H_v. For the shift, the additional vertical part is sum_v xi^a(y_v) partial_a X^0(y_v) B_v, which vanishes on that reference cut. These formulas follow by differentiation of W, not fitting an ADM Hamiltonian. The cancellation of the microscopic HH commutator by the required clock derivatives is exact in this completion. Nevertheless this is a pure-gauge conjugate of the kinematic embedding algebra; it is NOT evidence that the original microscopic graph dynamics generates the required geometry or is dynamically equivalent to this lift. The physical domain, continuum embedding measure, physical kernel and independent identification with the noncommuting flux metric are still not established. The two representative full PW HH amplitudes of V19 have not been recomputed.

## 4. Exact nonuniqueness of a history lift

W and W'=W exp(tau_1 tau_2(tau_1-tau_2) T_3), T_3=-i H_3/hbar, agree on every single-clock axis and the equal-clock line, for any number of clocks >=3. They disagree at generic mixed-clock values if H_3 is nonzero. The extra polynomial has nonzero mixed third derivatives +2 and -2. Both give flat connections and the same initial H_v, yet differ in mixed amplitudes. Thus even exact isolated clock curves and simultaneous evolution, in addition to the graph support, do not determine the mixed completion. This is stronger than relying on a single clock or radial associative gluing alone. It does not assert that the full phase-sensitive microscopic multi-clock amplitudes are insufficient; those are precisely the data required.

Physical next condition: independently derive compatible normal/tangent transport and normalized clock from the full graph-changing causal amplitudes and compare their mixed response with the inverse identity above, and the induced metric with flux/volume geometry on a common refined domain. A pure-gauge reference completion cannot be declared the physical BQG solution. No unconditional HDA or Einstein theorem claimed.

## 5. Verification

Run `python verify.py` (SymPy, Python standard library). 64 independent exact rational boosted nonorthogonal frames, 192 normalized null pairs; 64 each normal variation, metric variation, inverse metric, HH, DH, DD checks; 8334 independent free-word coefficient curvature checks in three noncommuting generators through word length seven (clock degree five); 81 initial-connection coefficients; six nonuniqueness checks. Total 9061. The Maurer–Cartan and deformation arguments are all-order analytic identities; the finite tests are regression checks. No actual PW matrices were fabricated. V19/V20 local manifests checked separately (14 entries). Sources:
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/847cc08968/BQG_GRAPH_CHANGING_CAUSAL_ORDER_THEOREM.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/847cc08968/BQG_NULL_CONE_GRAPH_TO_OPTICAL_GEOMETRY_MAP_20261127.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/847cc08968/Q2_RELATIONAL_HISTORY_PROJECTOR.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/907c6950a1/research/hidden_dimensions/v12/bqg_v12/README.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/commit/86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9
- Local V19/V20 predecessor archives.
