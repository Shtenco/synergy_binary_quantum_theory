# BQG OMEGA X (local) — exact invariant support reconstruction and shell-energy gate

2026-12-15. Scope: original V1–V29 fixed Q4 weighted constraint map. Published baseline: main `c1dcc22a1637811896ac13648e191342b5a40617`, VIII research branch `3c7959635055e78265f471f2cee5341ddc048b44`. No physical coefficients modified. No new Lean verification. The IX conversational result (117/118 individual invariant orbits, #98 local certificate, #82 incomplete) remains unverified here: its local interval matrices are missing in this workspace. This package does not certify new amplitude ranks, full regular kernel positivity or physical HDA.

## 1. Exact reconstructed combinatorics

The original six root squares on Q4 have four edges each. The final E support shifts each of their labels (twice spin) by plus/minus one; KKV uses the 21 unordered pairs of root squares, with shared edges changing by -2,0,+2. Admissibility at every vertex is determined by the exact intersection of the two SU(2) coupling ranges. The complete hypercube symmetry group has 384 elements. Characters of a Gauss singlet factor follow from fixed magnetic weight-zero assignments minus weight-two assignments, with edge-reversal signs. At a fixed root the signed target character includes the sign of the axis permutation. The implementation uses the support rules published in OMEGA III/IV and the character rule in VII; it does not infer nonzero amplitudes from them.

Independent enumeration yields 96 E and 1859 KKV distinct target assignments per root, 31280 root/target rows in 118 orbits, dimension 190201856, invariant dimension 497800, 243 invariant all-half anchor directions, and 2864 signed root-anchor directions. The VIII residual IDs give exactly 101680 dimensions. The full reverse support excluding all-half contains 4587 source symmetry classes, 1579368 source assignments, dimension 5413670912, invariant source dimension 14126477. Total potential incidence count is 31178192. For each of 63860 distinct source-class/output-orbit pairs the integer reciprocity identity is checked; all 13924 pair entries are symmetric and all 6903 unordered distinct orbit pairs share a source class. Source degrees 2..4072. The previously published full counts match exactly.

## 2. Residual coupling and exact structural capacity

On the 18 VIII residual orbits, 2918 source classes, 997760 transported assignments, invariant source dimension 10758137. Every class has positive invariant dimension and hits at least one selected orbit by necessary support. All 153 pairs of residual orbits share candidate source classes, and 44518 source-class/target-orbit incidences were independently reconciled with the full enumeration. #82 is the all-half signed root output: 2864 invariant output directions, 92 source classes, 1954 representative assignments, 1962 word requests; each candidate hits at least 12 earlier selected output orbits. #98 has 16640 output directions, 475 classes, 2385 assignments, 2402 word requests. The two amplitude-request JSON files are exact support inputs, not interval amplitudes; distinct KKV orderings and actual coefficients must be evaluated by the original code.

A capacity graph places each source-class invariant dimension as an integer supply, each output-orbit dimension as demand, and an edge only when support permits a transition. Exact integer flows saturate all 497800 output coordinates (370 source classes, 465 allocations) and the residual 101680 coordinates (118 classes, 131 allocations). An independent plain Python verifier validates each saved allocation, supply, demand and support edge. Hence an abstract matrix with freely choosable blocks on this support can be surjective: allocate disjoint input coordinates to every demanded coordinate and use coordinate identities. This is only a structural-rank result; actual covariant Q4 block coefficients are not free and may vanish or be linearly dependent. No actual rank, compatibility, physical projection, or gauge field follows from it.

## 3. Shell-specific exact energy increment theorem

Let A be the bounded weighted map, W the finite-dimensional invariant all-half isometry, C=AW, B=A restricted to W-perp. Write Q_L for the orthogonal output cutoff to shells <= L, and B_L=Q_L B, C_L=Q_L C. Assume finite row feasibility and the inherited bandwidth |n-m|<=2. Let X_L=-B_L^+ C_L be the minimum-norm correction and P_L=I-B_L^+ B_L the orthogonal projection onto ker B_L. Finite cutoffs have finite support preimages, so their row ranges are closed. For the new single output shell R_(L+1)=Q_(L+1)-Q_L define D_L=R_(L+1) B P_L and F_L=R_(L+1)(C+B X_L). Then the next system is feasible exactly when ran F_L is contained in ran D_L. If feasible, Y_L=-D_L^+ F_L lies in ker B_L, is orthogonal to the previous minimum correction, and X_(L+1)=X_L+Y_L by least-norm optimality. Thus

    K_(L+1)-K_L = F_L^* (D_L D_L^*)^+ F_L = Y_L^*Y_L, K_L=X_L^*X_L.

The exact condition F_L F_L^* <= kappa_L D_L D_L^* implies compatibility and Delta K_L<=kappa_L I by finite-dimensional Douglas factorization. Conversely Delta K_L<=kappa_L I implies this domination when compatible. In particular this condition does not require a lower gap on irrelevant output modes. If for every L>=L0 the domination is proved with kappa_L<=c/(L+1)^2, then

    K_infty <= K_L0 + (c/L0) I,
    ||X_infty-X_L||^2 <= c/L,
    W^*P_ker(A) W >= [1+||K_L0||+c/L0]^-1 I.

Proof: sum the positive increments, use sum_{j=L+1}^infty j^-2 <= integral_L^infty x^-2 dx=1/L, and use the nested minimum-norm identity ||X_M-X_L||^2=||K_M-K_L||. Bounded operator-norm convergence gives A(W+X_infty)=0 as the cutoffs exhaust the output. The graph subspace is an isometric image after multiplying by (I+K_infty)^-1/2 and yields the stated projection bound. A geometric kappa_L<=c*rho^(L-L0), 0<rho<1, instead gives the energy bound c/(1-rho) and a geometric tail. No such sequence has yet been certified on the original amplitude map.

Bandwidth localizes F_L: for L>=4 the anchor C has no output on L+1 and the minimum correction is supported at input shells <=L+2. Consequently F_L depends only on input shells L-1,L,L+1,L+2. From the original V27 bound C0=10^9 and V28 weights, the stacked 16-root block norm squared has upper bound

    b(n,m)^2 = 16 C0^2 (m+18)^15 / (n^4 m^13), n,m>=1.
    H_L = sum_{m=L-1}^{L+2} b(L+1,m)^2.
    F_L^*F_L <= H_L X_L^* P_[L-1,L+2] X_L.

This follows by vector Cauchy–Schwarz and orthogonality of shell projections. When a lower Gram bound gamma_L>0 holds on the required residual range, this implies Delta K_L <= (H_L/gamma_L) X_L^* P_[L-1,L+2] X_L. It permits a targeted shell-bound certificate, but gamma_L and the boundary energy must be evaluated for the original amplitudes; no universal numerical c is supplied. The inherited V27 norm estimate is a premise, not rederived here.

## 4. Stronger finite-support counterexample

On l2(N), let (B_alpha x)_1=x_1, (B_alpha x)_n=(x_n-alpha*x_(n-1))/n for n>=2, C=e_1. It is a compact weighted bidiagonal operator with norm tail O(1/L); C has exactly one occupied shell. For every finite L the first L equations have a minimum-norm correction x_n=-alpha^(n-1) for 1<=n<=L, zero afterwards. K_L=sum_{j=0}^{L-1}|alpha|^(2j). If |alpha|<1 there is a regular solution and K_infty=1/(1-|alpha|^2); if |alpha|>=1 there is no l2 solution for a nonzero anchor. At alpha=1 the exact projection is 1/(1+L) -> 0. Thus finite feasibility, finite bandwidth, finite anchor support and an O(1/L) operator tail are jointly insufficient. This is a counterexample to an inference, not to Q4 itself.

## 5. Verification and next step

`python frontier_rebuild.py`, `python residual_support.py`, `python full_support_audit.py`, `python structural_capacity.py`, `python verify_capacity.py`, `python prepare_amplitudes.py`, `python shell_certificate.py`. Requirements: Python 3, NumPy, SciPy, SymPy. The shell verifier executed 10 exact original-bound arithmetic comparisons, 20 exact Schur increment tests on rational overlapping/rank-deficient controls, and 25 exact finite-support recurrence tests. These 55 tests are not original Q4 Gram certificates. Full and residual source ledgers were cross-checked across 2918 classes and 44518 incidences. Next: recover the original V1_V29_amplitudes_complete_numeric.zip / IX interval witnesses, evaluate #82 and #98 requests, solve the actual deflated residual on anchor RHS, then establish an all-shell domination bound. The confirmed formal corpus remains 200/200 at its previously successful CI commit. No new proof of complete physical HDA, full kernel, gauge connection, or GR derived.

Published references:
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/main/research/reverse_core_v1_v29/feshbach_pass4/REPORT.md
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/main/research/reverse_core_v1_v29/feshbach_pass7/invariant_dimensions.py
- https://github.com/Shtenco/synergy_binary_quantum_theory/blob/3c7959635055e78265f471f2cee5341ddc048b44/research/reverse_core_v1_v29/feshbach_pass8/REPORT.md
