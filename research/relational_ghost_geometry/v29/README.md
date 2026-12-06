# V29 — finite-output inverse support, norm obstruction and 2503-state extension

2026-12-06. Research candidate on fixed K5, symmetric V*, V6 local operator transcription. Original production definitions unchanged. No complete H or physical state is claimed.

## Finite-output adjoint test (no global spin cutoff)

Let A=(2/3 E_v)_v, b=(B_v psi1)_v, with psi1 the V26 triangle correction. For invariant b and signed S5 covariance, group averaging any candidate preserves A x=b and does not increase norm. On a selected finite S4 signed-output orbit test at node 0, every possible input spin preimage is enumerated by the triangle (+/-1 doubled-spin on three edges) and disjoint spur (-2,0,+2) rule, with Gauss admissibility. Use E0 self-adjointness: evaluate E0 on the output orbit representative, with safe wall max(q)+2. Signed S4 orbit sum followed by S5 projection equals orbit size times the S5 projection of that representative action. This computes C=(restricted A0)^dagger; forward V28 blocks are independently checked against C^dagger. Rank decisions and amplitudes remain floating point, not interval certificates.

First test: 9 output orbits, 11 independent rows, 47 admissible S5 input orbits and 86 invariant columns, 146624 primitive paths, rank 11, min singular value 0.26144524631464333, residual 1.0560057436585923e-15, forward/adjoint check 4.131495851749786e-15.

Extended test: 23 output orbits (including extra zero-source low-spin outputs), 27 independent rows, 87 admissible S5 input orbits, 172 invariant columns, 291232 paths, rank 27, min singular 0.10975751908497568, residual 2.582979582104978e-15, forward/adjoint check 4.956938303809234e-15. RHS norm 0.697000586459293. Both finite systems are surjective numerically. No finite-support incompatibility witness found. Not a proof of global compatibility.

## Necessary norm bounds

For restricted matrix F=C^dagger, any exact solution has norm >= ||F^+ y||. With full preimage coverage and covariance this is a necessary bound even without a global spin cutoff. Numerical value 1.742842187812616, greater than ||psi1||=1.4954786594; the earlier inexact coefficient norm 0.7583 cannot support a contraction argument. For orthogonal carrier splitting x=L+T, project away the image of F_L: D=(I-P_F_L)F_T, z=(I-P_F_L)y; any exact solution has ||T|| >= ||D^+ z||. Selected V28 carrier: minimum tail norm 0.3123839893426747 (dual lower 0.3123839893426741, inside dual defect 9.94e-16). For max j<=1/2 carrier: minimum outside norm 1.658286709536965 (dual lower 1.6582867095369644, defect 3.02e-15). For max j<=1 there is no positive tail lower bound from these rows. These are conditional numerical estimates, not rigorous exact-arithmetic inequalities about actual primary amplitudes. No proof of convergence or divergence.

## Additional direct open E orbits

13 new full S5 orbits, indices 11,13,14,15,17,21,22,23,24,26,34,40,41 of V28 candidate_ranking.json; 861536 new primitive routes. 29 of 52 originally ranked orbits now evaluated. Total 2503 kinematic even states, 42 invariant directions, 41 rank, 33614 open coordinates in 11406 spin blocks, total new-orbit-series paths 1410752. Max measured individual orbit stabilizer error 1.85418824493756e-15. Joint residual 1.1108689951768254, node0 0.4967957174624535, coefficient norm 0.7565258146180309, min positive singular value node0 0.38674661835873914, normal equation residual 1.2316067218158944e-15. Relative to V28 joint residual 1.1552222297855654, squared reduction 7.5313288648%. No full joint second-order solution.

Kinematic geometry on approximate trial Omega0+psi1+psi2: norm squared 3.8087877288837926. Probabilities for 0,1,2,3,4,5 nonzero local volumes: [0.9550851561285053,0.043859603037896704,0.001006953385201696,0,0,0.000048287448398158055]. In the correction alone five-volume probability 0.00032134646189765264; two-volume probability 0.006701139081989104. Normalized trial odd residual 0.5692059890300434; unknown even residual B psi2 cannot be assumed zero.

## Mathematical scope and next gates

For the full stacked constraint H(t)=-A+t B, analytic continuation of the zero-spin seed requires A psi_n=B psi_{n-1}, with appropriate domains, and the series must converge in graph norm for evaluation at t=1. This is a restricted perturbative approach, not equivalent to finding every possible kernel at t=1. A finite obstruction to this continuation would not disprove every physical solution. For the actual theory use open-output master form M=H^dagger H and distinguish discrete kernel from continuous spectral zero. HDA must be checked independently off-shell, physical metric selection must not be replaced by a kinematic average, and infoton requires an independent physical spectral pole. No Einstein or independent infoton result here.

Reproducibility: V29 local adjoint_test.py, tail_bound.py, extend_more.py, quick_assemble.py, geometry_check.py, finite_output_test.npz, tail_results.json, extension_quick_results.json, geometry_results.json. SHA256 finite_output_test.npz: 1e2459e10218061a7f4bd167ed8de1cd7b1574bad1e9ba7a40debab8a708a089. Local artifacts and previous binary arrays still require separate remote archival if not present. No production code replaced.
