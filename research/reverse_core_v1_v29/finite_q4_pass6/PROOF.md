# Finite Q4 joint Gram positivity: exact transfer theorem

Scope: the selected 96 square-spur target maps of the original V1/V19/V29 construction. The normal space has dimension 16*65536; the directional space has dimension 4*65536. The joint map is T(b,x)=B b+C x, with the common physical scaling factor omitted in the original assembly. All statements below depend on the original exact covariance and the certified interval enclosures under the archived arithmetic assumptions. No continuum or physical HDA claim follows solely from this theorem.

## Transfer for projected certificates

For an inducing character space of the original order-384 symmetry, let R be the stack of checked disjoint edge-row restrictions. The dyadic row certificates and assembly estimates give ||R C0 x|| >= ell ||x||. The checked normal annihilator gives ||R|| <= q and ||RB|| <= a. The original normal certificate gives ||Bb|| >= beta ||b|| with beta>0. Let ||C0 x|| <= K0 ||x||, ||R(C-C0)x|| <= e_local ||x|| and ||(C-C0)x|| <= e_global ||x||. Put K=K0+e_global.

For y=Bb+Cx, the triangle inequality gives

    (ell - e_local)||x|| <= q||y|| + a||b||,
    beta||b|| <= ||y|| + K||x||.

Consequently, if

    s=(ell - e_local - a K/beta)/(q+a/beta)>0,

then ||x||<=||y||/s and ||b||<=(1+K/s)||y||/beta. Hence

    ||T(b,x)||^2 >= lambda (||b||^2+||x||^2),
    lambda = 1/(s^(-2) + ((1+K/s)/beta)^2)>0.

The machine ledger rounds lower bounds downward and upper bounds upward.

## Axis-orbit error bound

If O is an orbit of coordinate directions of the inducing character subgroup, unitarity of its signed axis permutations implies ||x_i||=r_O/sqrt(|O|) for i in O and sum_O r_O^2=||x||^2. For a target t whose transport permutes axes by p_t, the column error e_i of the original representative gives

    v[t,O] = sum_{i:p_t(i) in O} e_i / sqrt(|O|),
    ||(C-C0)_t x|| <= sum_O v[t,O] r_O.

For each selected edge e with annihilator norm q_e and three disjoint target maps, sum the squared bounds, obtaining the positive matrix

    H_local = sum_e q_e^2 sum_{t on e} v[t] v[t]^T.

The all-target matrix H_global is the same sum over all 96 targets with weight 1. A certified upper bound on lambda_max(H) bounds the corresponding squared perturbation norm. There are at most two axis orbits in these projected certificates, so the PSD bound is also checked by exact rational principal minors. The same construction bounds the exact dyadic C0 norm after grouping equal supports; signed-sum rounding is explicitly charged. This is a stronger sufficient criterion than a uniform 96-target error bound.

## Combining sectors

The exact monomial reduction enumerates all 20 irreducible blocks, with multiplicities summing to 262144 directional and 1048576 normal dimensions. By exact covariance the joint Gram commutes with the group representation; positivity on the chosen inducing character line transfers to its full isotypic block by the archived reduction. For the five direct certificates of [4B,C], the archived direct perturbation criterion is used and its lower bound is divided by 16 for the unscaled joint map. If and only if every block has a strictly positive certified lower bound, the minimum of those 20 lower bounds bounds T* T below on the full 1310720-dimensional finite input. The data-specific bound is in `continuation/transfer_ledger_pass6.json`.

This proves finite injectivity and a positive lower bound for this particular joint map if all premises and sector checks hold. The physical Hamiltonian constraint algebra still needs the separate non-fixed-support/refinement and continuum arguments. Lean proof history was not recompiled in this pass.
