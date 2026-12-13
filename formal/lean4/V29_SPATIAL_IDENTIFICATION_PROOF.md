# V19–V29: internal spatial readouts and the complete-current identification test

13 December 2026. This continuation uses only the original Reverse V19/V20/V26/V29 constructions. No V61 data or coefficient changes. The previous 122 Lean declarations passed their relevant audits, including all six OriginalHistory declarations (run 49082770873, job 150981303989). This report adds analytic results, not a claim of a new completed Lean module or full physical HDA.

## 1. New commuting unsigned internal readouts

Use the original V29 notation: A=P0 H, d=65536, T the 96 selected KKV sectors of total dimension 96d, B:A^16 -> T the actual selected normal tangent map, K=B*B >= (32041/300000000) I, L=B K^-1, Q an equivariant orthogonal isometric padding, Z the independent equivariant embedding of E=A tensor (ordinary root permutation minus constants). The signed normal clocks T_v=F M_v F* have diagonal eigenvalues +alpha,-alpha at root v, with alpha=2 hbar sqrt(c). The maps B and the full original H_v remain unchanged.

In the ordinary even coordinate description put e_v=(e_(v,+)+e_(v,-))/sqrt(2), u=sum_v e_v/4. For i=0,...,3 define w_i(v)=(-1)^bit_i(v)/4. These have zero sum, unit norm and are mutually orthogonal. Let

    X_i = (4/alpha^2) sum_v w_i(v) T_v^2.

The X_i commute globally and have norm 1. They transform by the unsigned four-dimensional directional representation (axis permutations, sign changes under the corresponding root translations). Their exact action on A is X_i a=Z(w_i tensor a), since M_v^2 u=alpha^2 e_v/4. Therefore
    P0 X_i P0=0,
    P0 X_i X_j P0=delta_ij P0,
    P0[X_i,Hbar_v]P0=0.
The last identity follows from ran Z orthogonal to ran B. No new Hilbert space is added. These are candidate directional readouts, not an identification of four physical spatial dimensions or of the independently measured V26 metric.

## 2. Full, rather than selected, spatial current

The original V19 edge coefficients give the directional sum J_i=[Hbar[1],Hbar[b_i]]/(i hbar), where b_i(v)=bit_i(v). This follows from the exact 320 directional coefficient identities and locality of all distant pairs. Keep every intermediate spin sector of the ORIGINAL commutator. Define
    C_i=P_T J_i P0,
    C0=(I-P_ranB) C : A tensor U -> T,
    C(x)=sum_i C_i x_i.
Here U is the ordinary four-dimensional direction representation, a subrepresentation of the even E root coordinates. On the original finite-spin domain the double action is finite; the inherited V27 width 18 means an all-half input (max doubled spin 1) needs ALL intermediate shells through 19, and no higher shell. A second action needs output shells through 37. This is a sufficient exact shell bound, not an amplitude calculation of all such shells. One cannot replace C by the selected return A_04 on A from the earlier V26 interval certificate: that return has a different output projector.

For every pair i,j the full-current response is exactly
    P0[X_i,J_j]P0 = Z_i* C_j - C_j* Z_i,
    Z_i a=Z(w_i tensor a).
This formula holds for all intermediate channels, including those not computed in the selected return test, since C_i is defined with the complete commutator. It is not a circular definition of D; the X_i are obtained from the independent normal-clock construction.

## 3. Exact character reserve: the response is not determined

The original group has 384 elements. With X=A tensor signed root representation, E as above, Y=A tensor U, the identity dimensions are 16d,15d,4d. Recompute their characters using the original V29 four-half-spin singlet cycle formula. The nonidentity absolute sums are
    A: 27776; X: 51200; E: 53376; Y: 12928.
The original selected target character bound is 49152. Thus the virtual representation T-2X-E-Y has identity dimension 45d=2949120 and nonidentity absolute sum at most 217856. For every irreducible character of degree r, its multiplicity in this integral virtual representation is >= r(2949120-217856)/384 = (21338/3) r >0. Hence T contains 2X+E+Y equivariantly. No empirical rank or unknown amplitude is used.

The image of C0 is an invariant subrepresentation of Y. In the orthogonal complement of ran B+ran C0 one can select the original Q isometric padding of X and, independently, an isometric Z of E orthogonal to both B and C. Indeed remove one X and at most one Y from the available 2X+E+Y. This choice preserves ALL original V29 normal-clock calibration, clock commuting relations, group covariance, selected relational chart and scalar flux expectation, but gives
    P0[X_i,J_j]P0=0 for every i,j and every anchor state.
This is a full-current result, not a cancellation estimate based on omitting sectors. It proves that nonzero spatial calibration is not a logical consequence of the original V29 clock construction and its measured geometry. Even changing only Z to -Z preserves those original results and reverses any spatial response.

## 4. Constructive calibration branch and exact remaining finite test

Choose Q orthogonal to ran C0 as above. If the actual original map C0 is injective, its finite Gram G=C0*C0 is positive definite on Y (dimension 262144). Then L_D=C0 G^-1 is a canonical dual. Choose 0<lambda<=sqrt(lambda_min G) and an equivariant isometry U_pad of Y into the reserve orthogonal to B,Q,C0. On the directional subrepresentation define
    Z_D=-i lambda L_D + U_pad (I-lambda^2 G^-1)^(1/2).
This is an isometry, Z_D*C0=i lambda I, and it extends equivariantly over the remaining even E directions using the same character reserve. The orthogonal-complement choices are coordinate embeddings, not changes of production Hamiltonian. With these readouts the full-current response on A becomes 2 i lambda delta_ij P0. Injectivity of C0 is sufficient (and necessary for this stronger complex-dual condition), not proved here, nor asserted necessary for every possible antisymmetrized response.

Thus the next numerical/analytic target is specified without circular metric fitting: compute the complete C0 Gram (including intermediate shells 0..19) from the original E+KKV words. Its positivity cannot be inferred from B*B or a selected return-layer norm. Even a positive result would only calibrate an off-shell anchor, not by itself construct a continuum spatial diffeomorphism generator or establish DH/DD.

## 5. Exact obstruction for the fixed-node carrier (original V20, not a new global no-go)

The original V20 theorem applies to ALL intermediate spins: for N with zero values at every fixed node but gradient equal to a chosen unit vector at root v, H[N]=0 yet H[xi.grad N]=H_v for the corresponding shift. The DH defect is -H_v for ANY proposed generator D. Using the original inherited selected-block certificate, its norm on every normalized all-half state is >sqrt(12)*179/10000=0.062007418910965804. The squared lower bound is 96123/25000000. No higher-spin contribution can restore DH in this particular fixed-node sampling representation, since the entire left-hand commutator is zero. This is not a no-go for physical graph-changing histories or for a genuine refinement limit with fixed smooth smearing functions.

## Status

Exact unsigned internal coordinate construction and full-current nonuniqueness proved under the original V19/V29 covariance and interval premises. The original 384 group elements, 320 coefficient identities, 24576 Walsh covariance identities and the readout moment matrix I_4 are independently checked in the companion verifier. No claim that the actual full C0 has been computed, that it is injective, or that the complete physical HH/DH/DD closes. All original V1–V29 coefficients and the 122 previously audited Lean declarations are unchanged. Main unchanged.

Reproduce from repository root with the preserved user monolith:
    python formal/lean4/verify_spatial_readout.py /path/to/BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py spatial_results.json
