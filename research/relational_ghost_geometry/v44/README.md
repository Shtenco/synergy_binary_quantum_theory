# V44 — connected Wilson-loop corrections and the first full-volume carrier on Q4

2026-12-07. Fixed square-spur research candidate of V40–V43, no production coefficients changed. All operator amplitude results are floating-point, not interval-certified. Exact combinatorics and algebraic statements are distinguished.

## Preserve the information result V35–V40

For scalar first-return compression P R_a P=c_a P, the exact identity P R_a R_b P=c_a c_b P+P R_a(1-P)R_b P identifies the hidden-information readout with excursions outside the logical carrier. V35 tested all 25 returns and 625 projected double returns. V39 exact distance-four Q4 qutrit; V40 distinct two-square open probe transitions give two independent logical excitation directions, not physical poles. Loop-factor order in a vacuum ansatz is different from return-history depth. Neither result proves a particle.

## Connected second order

For H(t)=-A+tB, A Omega=0, A S Omega=B Omega, the second-order residual of exp(t S) Omega is B S Omega-(1/2)A S^2 Omega=([B,S]-(1/2)[[A,S],S]) Omega. S=c sum_s W_s, c=0.47291187558574616. The V43 nonincident Wilson factors commute with source-local A and B; this makes their spectator components analytically compensable, not the connected residual. All equalities involving measured first compensation hold to its numerical tolerance.

Completed the previously unfinished pair trial: 18 extra high-spin states, two representative direct open E calculations with 15616 routes; S4 covariance defect 2.7481234437173204e-15. Combined with V27 open E maps: 934 output blocks, 2128 coordinates. Connected source norm 0.6402502798769089. Exponential second correction connected residual 0.8698585921003692; best three free local pair-class coefficients residual 0.5375426070673225; adding 18 high-spin columns to entire minimal 78-dimensional carrier gives rank 92/96 and residual 0.48715385727188926. Full B on correction not computed.

## All 300 unordered Q4 Wilson square pairs

24 elementary squares give 300 unordered products including repetition. Automorphism group order 384, six pair orbits of sizes [24,24,12,96,96,48] (repeat, disjoint parallel one-offset, disjoint parallel two-offset, shared edge, disjoint nonparallel, shared vertex). By covariance and convexity averaging cannot increase joint residual, so optimization over these six coefficients suffices for the entire pair-product span.

At node 0 the 18 nonincident squares have distinct nonempty sets of spectator edges. Multiplication by each remote W_s is an isometry on the active-star space: integrate the square of the fundamental trace over any one spectator-edge Haar variable. Distinct spectator sets give orthogonal output channels, since an edge in their symmetric difference carries a single fundamental representation. The 18 remote channels and connected vacuum-spectator channel therefore provide an exact orthogonal decomposition for this declared local candidate. The remote source is c W_s B Omega, and remote-central correction terms are W_s A W_p Omega. Pair terms containing neither incident square are annihilated by A. The connected block is the subdivided K5 matrix of V44. No independent 16-node full KKV claimed.

Joint source norm 4.01109141184798. Exponential second-order residual 3.479434368401477 (remote part numerical zero). Optimized global pair span residual 2.6265309372957506, per node 0.6566327343239377. Optimal connected/remote norms per node 0.5807997760226575 / 0.30633016168467814; normal equations defect 1.2827006892156522e-15. Rank six, minimum singular value 1.5628911677104964 per node. Coefficients in orbit order above [-0.008267942671116045,0.1555279097169951,0.18912288348715464,0.10269092792774825,0.17771307602539116,0.16028730590946233]. This excludes exact second-order compensation on the two-square product span numerically, conditional on covariance/subdivision/target source reconstruction; not a general no-go for all spin states or all kernels at t=1.

## Exact minimal full-volume geometry and information

For Gauss-invariant states with at most three nonzero incident spins, oriented triple flux and symmetric volume vanish by closure (on the Gauss sector). Two elementary squares can meet in an edge, a vertex or be disjoint; enumeration of all 300 products and allowed shared-edge spin channels (0,1) gives [24 repeated,96 shared-edge,48 shared-vertex,132 disjoint]. Only shared-vertex products can have positive volume, at one vertex at most. Thus the entire two-square span has zero projection on the all-16-positive-volume sector.

To have four nonzero incident edges at all 16 nodes requires every node touched by at least two square factors. Counting incidences 4m>=32 proves m>=8; equality means all 32 edges hit exactly once. Exhaustive exact-cover enumeration yields precisely 3 eight-square covers (the three complementary coordinate-plane partitions), one automorphism orbit. On each cover all spins are 1/2 and V_v=(3^(1/4)/2) I. Product pairing patterns are constant across the 16 vertices, the three local real pairing rays can be represented by angles 0,+/-2pi/3. Their Gram has diagonal 1, off-diagonal 2^-16, rank 3. V39 balanced Y-orbit code states (96 strings each) have identical overlaps with each uniform real product pairing state, sqrt(96)/256 up to global phase. Exact Eisenstein integer computation yields rank 1 for the code projection of the span of the 3 covers, singular values [0.11481983169296148,0,0]. Consequently even the earliest complete-volume square coverings cannot access the whole kinematic information qutrit. This is a Wilson-factor count, not number of time steps, and is not evidence of dynamic selection.

## Open physical gates

Full higher-order connected Wilson and recoupled spin-network corrections, mixed parity physical kernel, metric/shape selection, independently derived off-shell HDA, Einstein continuum limit, physical graviton and independent infoton remain open. No artificial informational Hamiltonian fitted.

Local V44: linked_pairs.py, global_pairs.py, minimal_geometry.py, their JSON results, NPZ matrices and direct representative maps. The first two scripts use archived V6/V14/V15/V26/V27/V42/V43 dependencies. Full historical/binary publication incomplete.
