# V30 — open master form and complete finite-output norm test

2026-12-06. Fixed K5 symmetric research candidate; no production definitions changed. All numerical estimates are floating-point and conditional on archived local primitive transcription and signed covariance.

## Complete open master form on vacuum and normalized triangle direction

Use V26 joint_even_maps.npz and V27 B_triangle_open.npz. The V26 normalized solution equals the normalized uniform triangle direction to numerical precision. E is odd, B even; parity separates their outputs. With A=(2/3 E_v)_v, b=(B_v Omega)_v, x=V26 solution, c=||x||, the two stacked full H columns are b and -A(x/c)+B tau. The odd B tau squared norm is 5 times the archived node0 norm squared. Gram:
[[0.7398024942021834,-0.4946927791683745],[-0.4946927791683745,1.416907368502597]].
Eigenvalues 0.4789062692789189, 1.6778035934258615. Minimum normalized full residual 0.6920305407125605; first continuation normalized full residual 0.866329820727647. This excludes kernel on this two-dimensional span, not on full spin space.

## Extended finite-output adjoint test

Six extra S4 output orbits, doubled spins (lexicographic edge order): 1122001121, 0112022102, 0112121201, 0112220102, 1122102200, 1122201121. All potential input preimages covered by V29 triangle/spur rule, not a global spin cutoff. 29 output orbits, 146 input orbits, 47 independent rows, 424 invariant input columns, 460128 total routes (168896 new). Rank 47, minimum singular value 0.1028792656311953, residual 2.20792402913289e-15, V28 forward/adjoint archive discrepancy 5.241031063917291e-15. Minimum exact restricted solution norm 1.870813805492388 versus 1.742842187812616 in V29, and ||psi1||=1.4954786593931333. These are necessary numerical norm bounds for the full second-order equation, not proof of global solvability/divergence.

Norm constrained least squares: for ||x||<=R and F x=y, ||F x-y|| >= (|<w,y>|-R||F^dagger w||)/||w|| for any nonzero w. Solve restricted convex trust region by SVD and Lagrange multiplier; primal/dual agree to <1e-9. Joint lower estimates for R=0.5,1,1.4954786593931333,1.6,1.7: 0.8441995360854734, 0.4121710776104548, 0.15489180208245826, 0.10950910900796265, 0.06783446583994124. Group averaging permits invariant correction for invariant source and does not increase norm or residual. Finite output rows have complete preimages; estimates do not assume the 3508-state selected carrier. No interval-certified primary amplitudes.

## Direct selected orbit expansion

Eight of 23 remaining V28 ranked orbits completed (indices 25,27,39,42,43,44,45,46). New paths 533888. Total 37/52 ranked orbits, 3508 kinematic even states, 56 invariant directions, rank 55, 48844 open coordinates in 14807 blocks. Total paths across added-orbit series 1944640. Joint residual 1.1052809230759928, node0 0.49429665564632713, coefficient norm 0.7549304793120888; squared residual reduction versus V29 1.0035417524432377%. Trial normalized odd residual 0.5665220335929495, unknown B psi2. Five-positive-volume probability 5.0673830869040874e-5, two-volume probability 0.0014647548225425093. These are kinematic diagnostics of incomplete solution. 15 ranked orbits remain; selected orbit set is not complete spin cutoff.

## Exact functional analytic gates

For nested finite-output tests F_m x=y_m, whose rows are complete finite-preimage bounded functionals, let x_m be the minimum norm solution (extended by zero outside the preimage set). For n>=m, x_n-x_m belongs to ker F_m and x_m is perpendicular to ker F_m. Thus ||x_n-x_m||^2=||x_n||^2-||x_m||^2. If all finite systems are consistent and sup_m||x_m||<infinity, they converge strongly to a solution of all rows. Conversely any Hilbert-space solution of all rows bounds every ||x_m||. With exhaustive output tests this characterizes a normalizable formal/maximal-domain solution; membership in the closure of the minimal operator still requires a graph-domain argument. The measured 27 and 47 row norms alone cannot decide this criterion.

For stacked H=(H_v)_v on the dense finite-spin core D0, if each H_v is symmetric on D0 and maps D0 to the Hilbert space, H is closable: x_n->0 and H x_n->y implies each component of y is orthogonal to D0 by symmetry. Its closure Hbar defines positive self-adjoint master M=Hbar^dagger Hbar, ker M=ker Hbar. This is conditional on the exact declared operator construction satisfying the assumptions, not a proof of continuum physical HDA.

Anchored kernel criterion: choose a fixed nonzero finite-support g in the all-positive-volume subspace. There exists psi in ker Hbar with <g,psi>=1 iff for some finite R there is a sequence x_n in D0 with <g,x_n>=1, ||x_n||<=R and ||H x_n||->0. Necessity: graph-core approximation to psi and rescale the overlap. Sufficiency: bounded sequence has weakly convergent subsequence; graph of closed linear Hbar is weakly closed; the overlap persists, and limit is in the kernel. This prevents loss of physical geometry by escape to arbitrarily high spins. It is a new target criterion, not a verified physical kernel. Master constraint alone does not establish independent off-shell HDA, Einstein equations, or particle spectrum.

Reproducibility local: complete_orbits.py, assemble.py, geometry_check.py, select_adjoint.py, extend_adjoint.py, master_and_norm_extended.py, finite_output_test.npz, extension_quick_maps.npz and JSON results. Earlier dependencies V6,V15,V25-V29 needed. Binary archives and source publication still incomplete. No physical gate promoted.
