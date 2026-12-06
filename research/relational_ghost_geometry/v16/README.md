# V16 — open operator comparison and non-uniqueness of charged volume

2026-12-06. Original operator is preserved; symmetric and deformed volumes are research alternatives only. No physical gates are promoted.

## Executed controls

Using the local V6 primitive transcription and the V15 open evaluator, with a fail-on-overflow doubled-spin wall 7, compute all E and K output blocks for every one of the 32 all-j=1/2 Gauss inputs at node 0. Each run yielded 144 output spin blocks. The original E Gram spectrum agrees with archived V5 node 0 to 2.043e-14. For the symmetric volume the minimum, maximum and trace of E*E are 2.401277997, 2.823189443 and 83.247537525; for the original they are 3.977031477, 5.074405298 and 144.723872640. Generalized Gram ratios lie numerically in [0.5155948,0.6429584]. No physical state or interval-certified amplitude bound is claimed.

For a normalized uniform five-node Walsh probe, original/symmetric E norms are 2.126645485/1.612912133. C4(V) norms are 2.614e-15/0.251347771; C4(K) norms 2.015e-15/0.753694460. The symmetric selected raw return <psi|Tr(C2(K)C3(K)C4(V))|psi> = 0.008709616534680295 + 0.0011065105941995604 i. It is evaluated as -<C2(K) X, C3(K) C4(V) X> for X the auxiliary identity lift; all spin routes able to reach the final overlap are kept. This is one scalar matrix element, not all open columns.

## Structural omitted-edge theorem

For V123, each component of h4 commutes with V123 on the untruncated finite-spin domain. Holonomy components are multiplication operators and commute componentwise. Since E is built from these and V123 (and their adjoints), [E,h4_ij]=0, and Jacobi gives [K,h4_ij]=0. Thus C4(V)=C4(K)=0. Every raw KKV triple containing edge 4 vanishes (18 of 24); only the six permutations of 1,2,3 can contribute. This does not imply a global no-go for the original theory, and does not survive arbitrary hard cutoffs.

## Stronger non-uniqueness theorem

Even positive S4-invariant V_sym with the original Gauss restriction is not a unique extension. Let V_f=f(J_tot^2)V_sym with f nonnegative and f(0)=1. J_tot^2 commutes with V_sym. V_f is positive, covariant, and V_f P_G=V_sym P_G. An inverse fundamental hit of a Gauss state carries source charge 1/2. Let alpha=f(3/4). With Y=h_loop-h_loop^dagger, Tr_aux Y=0 (SU(2) trace equals its inverse trace), so for T[V]=sum eps Tr_aux(Y C_c(V)), T[V_f]P_G=alpha T[V_sym]P_G: the delta-volume term vanishes in the trace, and the h V h^-1 term is scaled by alpha. Gauge invariance of the complete scalar T implies the adjoint restriction scales likewise, hence E_f P_G=alpha E_sym P_G and K_f P_G=alpha K_sym P_G. These claims assume the untruncated multiplication algebra, fixed original ordering, and complete scalar sums. For f(x)=1+4x/3, alpha=2. The actual all-32 open-column errors ||E_f-2E_sym||_F=6.677e-14, ||K_f-2K_sym||_F=1.624e-13. This is a diagnostic counterexample to uniqueness, not a proposal to fit alpha. A small E residual alone cannot select a physical volume.

## Full KKV route without missing adjoints

A_a=C_a(K) is anti-Hermitian, B_a=C_a(V) Hermitian on auxiliary times geometry. With D_ab=sum_{c not a,b} eps_abc B_c, L_raw=sum_{a<b} [A_a,A_b] D_ab after the auxiliary trace. L_raw^dagger=-Tr sum D_ab[A_a,A_b]; S=-i/2 Tr sum { [A_a,A_b], D_ab }. Thus exactly six pair groups (three for original), not 24 independent ordered products. The full column can be computed by open compositions; no replacement by adjoint of a rectangular compressed column. The all-zero vacuum has C(V) psi=0 analytically, so raw L psi=0, but C(K) psi is nonzero in the numerical open test. The adjoint can therefore not be assumed zero; the vacuum is not certified as a kernel of the completed H.

## Pure parity exclusion

On the fixed all-jhalf 32 inputs E changes total doubled-spin parity and S preserves it, so ||H psi||^2=4/9||E psi||^2+(32/9)^2||S psi||^2. The measured minimum E Grams give numerical lower bounds 1.329499735 (original) and 1.033070504 (symmetric) on ||H psi|| for normalized input in this sector, regardless of the unknown S amplitudes. This is a finite pure-parity exclusion with numerically evaluated E; mixed parity remains essential.

## Open gates

No full open KKV action on a nontrivial input has been completed for either extension; adjoint columns, full mixed-parity and all-node constraints, production validation, physical projector/metric/HDA and refinement, Einstein equations and independent infoton remain open. The comparison does not select a physical volume. [Measured summary](measured_summary.json).
