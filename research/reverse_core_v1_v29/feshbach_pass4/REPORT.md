# BQG OMEGA IV — coupled first-frontier repair and controlled operator tails

14 December 2026. Baseline main da60cdf6dfc2c7e5f14f2cbf30167632a124f2e2 (PR95 merged). Original V1–V29 fixed-Q4 E+KKV word conventions, Gauss-admissible Peter–Weyl spin sectors, signed covariance under 384 Q4 automorphisms, and V27–V28 bounds. All 18 manifest records of the OMEGA III input package and 367 records of V1_V29_amplitudes_complete_numeric.zip were checked. No physical coefficient, interaction, graph operator, or observed mass was fitted. V28 preconditioning is not a physical energy operator. The prior Lean corpus of 193 declarations remains verified at CI 49340493631; the present analytic and interval results are not newly formalized in Lean.

## 1. Full necessary-support incidence calculation

For each root the six E words and 21 unordered KKV pairs act on the original all-half sector (32 edge labels equal to 1, with labels twice spin). The final E word changes four labels by ±1. For KKV, singly traversed edges change by ±1 and shared edges by -2,0,+2. Other labels are unchanged. These are necessary supports, not sufficient nonzero-amplitude tests; they rely on the original word contraction conventions (as in OMEGA III), not on changing the dynamics. Gauss admissibility is imposed at every vertex. In particular the final maximum-label shell bandwidth is at most 2, although intermediate word states require the original bound 18.

Exhaustive orbit enumeration: 118 root/target orbits, 31,280 rows (1,536 E, 29,744 KKV) of total dimension 190,201,856. Excluding the all-half anchor input, the reverse union contains 1,579,368 distinct potential inputs, dimension 5,413,670,912, and 31,178,192 distinct source/row incidences. Weighted reciprocity of the entire 118x118 incidence matrix passes 13,924/13,924 entries. Degree-weighted double counting gives the exact union size. Every source has at least two allowed rows (degrees 2 to 4,072). All 6,903 unordered distinct orbit pairs share potential inputs. Thus there is no globally single-row-private source that can be certified using support alone; actual amplitude cancellations could reduce a source's degree. This is not a proof that the true full matrix is unsolvable.

There is only one orbit-private source family (24 assignments for orbit 104, 96 rows, four rows per source). A 16x16 local original repeated-square KKV block from face labels 5 to 3 has numerical smallest singular value 0.014619942809979221. The original all-half anchor block has numerical smallest singular value 0.00391476518319821; the interval calculation for that anchor block enclosed 36 strictly nonzero entries, max radius about 4.38e-10. The high-spin private interval run did not finish, so no rank certificate is claimed for that block. Four translated roots stack to 64x16; the common least-squares fit to their anchor blocks has relative Frobenius residual 0.8492506887940262, residual rank 14 at numerical threshold 1e-9. This is a diagnostic for that restricted family, neither a full-kernel obstruction nor a certificate of exact rank.

## 2. Actual E amplitudes and cross-Gram blocks

For 43 original OMEGA III local private E inputs relative to its selected 192-row orbit, compute their complete E-only cross-Gram blocks from the representative selected row to all 92 other root-0 frontier targets reachable by this family. For each target, sum every contributing source in this family before testing interval nonzero. 146 source/target incidences. All 92 cross blocks computed with original 112-bit dyadic intervals. 84 certified nonzero, 12,080 reduced entries individually exclude zero, maximum lower modulus 0.19678074337468254 (unweighted); maximum interval width 2.4709681186488236e-31. Eight blocks have no certified nonzero entry, not an exact zero proof. Tensor spectators are carried as identity. These are cross-Grams of the specified private input family, not the full Gram after other source contributions are included. KKV cross-block amplitudes on the entire frontier are not yet computed.

All ten original E first-action orbit representatives were independently interval-evaluated; each is nonzero. The full E first-action weighted Gram has a certified upper bound about 23.41612 and lower bound 3/62500 in ANCHOR_E.json. The E bound does not bound the whole E+KKV anchor map.

## 3. Simultaneous repair certificates and individual coverage

For each of all 118 output orbits enumerate E input candidates hitting only one row of that orbit by full E+KKV support. Exclude all-half inputs. 4,046 candidate uses (117 orbits have candidates), 2,009 unique exact local endpoint-label/square templates, all evaluated with the original 112-bit dyadic interval evaluator. Cache only identical complete local spin labels; 20 independent numeric checks against e_pilot, maximum midpoint discrepancy 5.551115123125783e-16. No numerical eigenvalue is used as a proof: a positive interval LDL of an exact rational lower shift certifies each Gram. All inactive vertices have identical intertwiner dimensions and identity spectators. Gram weighting is t^-4 s^-13 with t=max(1,output shell), s=max(1,input shell), as in V28. Omitted source contributions are positive semidefinite. Individual result: 108/118 certified, including 7 E and 101 KKV row orbits; 30,112 rows, 181,067,776 output dimensions when counted separately, 714 certified LDL pivots, minimum weighted Gram bound 7/50000000000000. These individual right inverses may interfere and are NOT simultaneous. Uncertified orbit IDs are 0,1,2,3,4,5,6,48,82,98 (IDs in INCIDENCE.json, not physical particle labels). For them 3,482 KKV candidates private relative to their own orbit were enumerated; four small original numeric KKV pilots (0,1,4,6) have singular values zero or at most 1.17e-17. No exact zero/unsolvability inference is made.

For simultaneous repair, a deterministic-seeded rank-guided search uses interval centers only to choose candidates, excluding all sources with support in another selected orbit; 2,000 trials, not an optimality proof. Independent interval re-evaluation of the final 56-orbit plan: 212 local E blocks, 374 positive LDL pivots. Full transported check enumerates each of 48,864 distinct private sources and verifies it reaches exactly one of 16,752 selected rows, using all 432 root/word support indices (16 roots x 27 words). All-half excluded. Selected orbit IDs: 9,12,17,19,22,23,25,26,28,30,31,32,33,38,39,42,43,44,45,50,51,52,54,55,56,58,59,60,62,64,68,71,74,77,79,83,84,86,87,88,89,90,91,92,94,99,102,103,104,105,106,108,111,112,113,115. Includes old orbit 111. Input dimension 296,386,560; output dimension 73,162,752. Each row block is an orthogonal direct sum over private input sectors; because of the transported support check, the entire selected Gram is block diagonal. All selected rows are in output shells 2 and 3. Hence B_priv B_priv* >= (93/10^15) I on the full selected output. By including these sources in W-perp, B_S B_S* >= B_priv B_priv*. The original weight D^-1 is applied before row F; no change to H_v.

Let W be any isometric all-half anchor; C_S=R_S A W, B_S=R_S A|_{W-perp}. V27 norm bound with C=10^9 and m=1 gives ||C_S||^2 <= U=16*C^2*19^15*(2^-4+3^-4). Thus C_S C_S* <= (U/g) B_S B_S* for g=93/10^15. Minimum private correction X_S=-B_priv* (B_priv B_priv*)^-1 C_S solves the selected equations and ||X_S||^2 <= U/g. Exact graph-isometry argument yields

    W* P_ker(R_S A) W >= (1+U/g)^-1 I
    = 7533/1472569321897855435003000000000000000000000000000007533 I
    > 5.1155e-51 I.

This bound is extremely conservative. It is a positive estimate for a larger selected system than OMEGA III, not an improvement in the numerical size of the old 192-row lower bound. Because ker A is contained in ker(R_S A), it does NOT give a positive bound for the full kernel.

## 4. Exact coupled-repair criterion

Split the weighted rows into S and remaining R (including rows beyond first frontier). Let B_S=A restricted to W-perp and then projected onto S, C_S=A W projected onto S, and analogously B_R,C_R. Since B_S is onto the finite selected output, choose its minimum-norm bounded right inverse T_S; B_S T_S=I. Let P_S=I-T_S B_S, the orthogonal projector onto ker B_S in W-perp. For an anchor a, all selected solutions are x=-T_S C_S a+P_S y. Full compatibility is exactly

    (B_R P_S) y = (-C_R + B_R T_S C_S) a.

Proof: substitute into the two row equations; conversely every full solution differs from -T_S C_S a by a member of ker B_S. Thus a finite or infinite next stage must solve the restricted residual operator, not solve remaining rows independently. The actual E cross-Grams above show that the transfer term cannot generically be dropped. If the next effective residual map has a bounded right inverse on the required residual range, its minimum correction is orthogonal to the prior one. No estimate of this inverse for all remaining rows is claimed.

## 5. Rigorous improved tail bound for the original weighted map

Use V27 bound ||P_n H_v P_m|| <= C(m+18)^(15/2), C=10^9, and V28 A_v=F H_v D^-1, F=w^-2, D=w^(13/2), w_m=max(1,m). The 18 in the word bound must remain because intermediate spins may increase. The original final E/KKV support improves shell bandwidth to |n-m|<=2. Hence Q_L A=Q_L A P_(<=L+2) exactly. For an output n>L and L>=4, m>=L-1>=3, n>=m-2. The block bound is

    C*n^-2*m^(-13/2)*(m+18)^(15/2)
    <= (C/m)*((m+18)/m)^8*(m/(m-2))^2.

Every factor on the right is nonincreasing for m>=3; raising 15/2 to 8 is an upper bound. Sum the five shell diagonals (each diagonal is an orthogonal block sum) and stack 16 roots (operator norm at most sqrt(16)=4 times root bound). Therefore

    ||(I-Q_L) A|| <= T_L
    T_L = 20 C/(L-1)*((L+17)/(L-1))^8*((L-1)/(L-3))^2, L>=4.
    ||A(I-P_(<=L))|| <= T_(L+2), L>=2.

Original V28 comparison 15392000000000/(L-18), L>=54: improvement factors at L=54,100,1000,10000 are 101.1503,234.3981,675.9813,759.5939; asymptotic ratio 769.6. Constants remain huge; this is a bound on the original operator norm, NOT a bound on unregularized inverse norms or on the correction vector tail. The original V28 self-adjoint dilation argument now gives ||G_L(lambda)-G(lambda)|| <= sqrt(lambda) T_L, 0<=G_L(lambda)-G(lambda), for fixed lambda>0 and G(lambda)=W*(I+lambda A*A)^-1 W. It still does not supply a lower bound for the full kernel projection G. With n<=3 only inputs m<=5 can act directly in the first frontier.

## 6. Exact convergence theorem for nested minimal repairs

For each L, let B_L=Q_L A|_{W-perp}, C_L=Q_L A W. Assume exact feasibility for every anchor for all L in a cofinal increasing sequence. Each B_L has finite-dimensional output and only finitely many input preimages, so its range is closed. The unique minimum-norm correction is X_L=-B_L^+ C_L, a bounded linear map from finite-dimensional anchor space. For M>=L, B_L(X_M-X_L)=0 while range(X_L) is orthogonal to ker B_L. Thus X_L*(X_M-X_L)=0 and

    K_M = K_L + (X_M-X_L)*(X_M-X_L), K_L=X_L*X_L.

This is exact, not a heuristic regression. If K_L<=K_* I uniformly then positive monotone K_L converge in norm on the finite anchor, and ||X_M-X_L||^2=||K_M-K_L||. Hence X_L converges in operator norm to X_infty satisfying A(W+X_infty)=0. Conversely any bounded full correction gives the uniform bound by minimum-norm optimality. Any full correction yields the graph subspace (W+X_infty)(I+K_infty)^-1/2 in ker A. In fact minimum-norm full corrections give the exact compression G=(I+K_infty)^-1 if all anchors survive: graph plus the orthogonal part of ker A in W-perp, which contributes zero to W* P W. A uniform bound alone gives G>=(1+K_*)^-1 I and ||X_infty-X_L||^2=||K_infty-K_L||<=||K_* I-K_L||. V28 makes this equivalent to a regular weighted original kernel, not necessarily all unweighted zero modes. Uniform boundedness of all nested repairs remains unproved. The 56-orbit result proves feasibility only for a selected system, not even all rows of the first spin cutoff.

## 7. Gauge-connection gate

If full G=W*P_ker(A)W is positive definite, J=P_ker(A) W G^-1/2 is a weighted isometry into ker A. The selected graph map J_S=(W+X_S)(I+X_S*X_S)^-1/2 is available now only for selected equations. For physical unweighted states apply D^-1 and re-normalize, since D is not unitary in the original scalar product. For a physical construction one needs actual local families of isometries J_x and independent relational/Dirac transition observables O_xy. Under J_x -> J_x g_x*, T_xy=J_x* O_xy J_y transforms as g_x T_xy g_y*. If T_xy is invertible, its polar unitary transforms in the same manner; this is an algebraic implication, not a gauge field prediction. Exact original constraints vanish on their common physical domain, so their compression alone cannot be used as nonzero physical links. Nontrivial Wilson loops, selection of the structural group from original dynamics and a continuum connection have not been derived. No gauge connection, Yukawa values, physical HDA, or absolute masses are claimed.

## 8. Reproduction

Package includes unchanged V1_V29_amplitudes_complete_numeric.zip (extract to amplitude_sources/), unchanged OMEGA III archive (extract to pass3/), original V19/V27/V28 archives for the analytic bounds, exact result ledgers, all local interval endpoints, and scripts. Python 3, NumPy, SciPy, SymPy; original evaluator dependencies and conventions from archived inputs. Run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1. From the extracted OMEGA IV directory:

```
python verify_full_frontier.py pass3/original_v1 --all-kkv --output FULL_FRONTIER.json
python verify_incidence.py pass3/original_v1 --output INCIDENCE.json
python verify_orbit_repair_candidates.py pass3/original_v1 --all-kkv --output ORBIT_E_CANDIDATES.json
python build_e_cache.py amplitude_sources ORBIT_E_CANDIDATES.json
python certify_individual_orbits.py amplitude_sources ORBIT_E_CANDIDATES.json E_LOCAL_INTERVAL_CACHE.json.gz --output INDIVIDUAL_CERT.json
python certify_repair_subset.py amplitude_sources RANKED_PLAN_MORE.json --output RANKED_CERT_MORE.json
python verify_transport_certificate.py pass3/original_v1 RANKED_CERT_MORE.json
python verify_tail_and_projection.py
python verify_missing_kkv_candidates.py pass3/original_v1 --all-kkv --output MISSING_KKV_CANDIDATES.json
```

RANKED_PLAN_MORE.json is the saved chosen plan; its heuristic selection need not be rerun to independently verify the exact certificate. The numerical pilot scripts are not proofs of rank. Some recorded logs contain bounded runs interrupted during heavy interval computations; they are included for transparent provenance. The manifest distinguishes all complete files. Use the supplied endpoint ledgers for audit, or repeat actual original block evaluations. For the cross-Gram computation, run verify_cross_gram.py with the saved original OMEGA III ALL_PRIVATE_RESULTS.json and --count 92. Complete first-frontier and full high-spin feasibility, bounded inverse moments, physical connection, and formal verification of these new results remain open.


Publication note: the complete 77-file local package is described in LOCAL_PACKAGE.md. This commit mirrors the report, concise machine summary and rational arithmetic verifier; not the full binary and interval ledgers.
