# Reverse V1–V29: edge-elimination spectral continuation (13 December 2026)

All original V1–V29 physical coefficients and 356 numerical products preserved. Original V1 source manifest: 36/36 SHA-256 checks. No V61 input. This report distinguishes strict certificates for the ideal numerical center, certified amplitude errors, and actual original Gram positivity.

## Lean 4

Commit ad99db1342ade64e189eb2141db38d65d167e7e2: all existing 122 declarations and all three EdgeElimination declarations passed their compilation/axiom audits. EdgeElimination job 151051479757, run 49104999577, PASS 3/3; no native compiler dependency. Total 125 verified declarations. Both workflows on the corrected commit succeeded.

## Original amplitude enclosures

Recovered nine previously unreported canonical norm balls, and completed five additional balls in this pass. Relative to the last published interval report (93ae20a), 14 additional canonical certificates are available. Total 66/187 canonical one-hit KKV blocks, 123/350 ordered KKV products, 22/31 complete pair bounds. The five newly evaluated block SHA prefixes and rigorous stored-center Frobenius error upper bounds:
- 1d82e09775cc: 1.7539087454175025e-5
- 8b18de6e9e58: 6.419699044004699e-7
- 92f668737098: 3.4192138187178427e-7
- 0c4e7305b5a1: 2.658767883768173e-6
- 55f82f423067: 1.364749463836209e-5

New complete pair bounds: (11,2) <= 1.8336767378369856e-6 and (12,2) <= 1.8336767382235644e-6. The remaining 2b1cd5c90549 computation was stopped at the bounded pass limit and is not counted. All unknown pair errors stay explicit.

## Edge elimination and strict center spectra

The recovered sixth joint center certificate is for translation weight 4 and the A4-induced two-dimensional irrep: lower 9.575828740625027e-5; true representative-amplitude budget 0.0009987402868022167.

The original selected normal map B has local edge block 768 x 512, with dyadic analysis matrix W of size 256 x 768. Certified norm W <= 1.0000000000876064, true local WB <= 8.128834070954739e-9, full symmetrized analysis normal leakage <= 1.625766814190948e-8, and leakage-to-normal-lower ratio <= 1.5731344823676612e-6. No assertion of exact annihilation is required. The proved EdgeElimination inequality propagates lower bounds on compressed C to minimized normal residuals.

Four directional-only edge certificates (the first recovered, the other three newly computed here):
| Translation mask | Axis character | Directional multiplicity | Row matrix | Ideal-center Gram lower | True representative error budget |
|---|---|---:|---|---:|---:|
| 0 | standard | 2024 | 5120 x 2024 | 0.00010109066057396183 | 0.0017773789317051237 |
| 0 | signed_standard | 2056 | 5120 x 2056 | 0.00010109063858426996 | 0.0017773787383934124 |
| 15 | standard | 2024 | 5120 x 2024 | 0.00010109070958739974 | 0.001777379362582916 |
| 15 | signed_standard | 2056 | 5120 x 2056 | 0.00010109068276539248 | 0.0017773791267903022 |

All four saved dyadic Gram witnesses were independently verified by direct blocked complex GEMM (not reusing the original blocked HERK residual): residual upper bounds 4.65953118950994e-10, 4.755926248542407e-10, 4.459112021611807e-10, 4.575126045312988e-10 respectively, each strictly below the shift 1e-5. Both methods include outward arithmetic error bounds. Every basis includes all directional multiplicities. Translation weights 0 and 4 now have all ten center certificates, corresponding to 32640 of 262144 original directional dimensions. Ten other center sectors remain; center count is not dimensional coverage.

## Complete conditional budget for these ten sectors

The new rational weighted-incidence verifier uses both the absolute column sum bound and the weighted Cauchy-Schwarz bound:
||sum_t E_t sum_i c_ti y_i|| <= sqrt((sum_t e_t) ||sum_t e_t c_t c_t^T||) ||y||.
All e_t are verified pair upper bounds or explicitly conditional unknown bounds. The 4x4 matrix is bounded by exact rational Gershgorin rows. Include transport roundoff and the scaled normal error. Taking the minimum of valid bounds gives representative error <= 0.000557447156 if each of the nine missing pair errors is <= 1e-5. The conservative common missing-pair threshold sufficient for these ten sectors is 3.1529e-5 (strict margin check). Under the 1e-5 premise, the true projected Gram on their isotypic sum is >= 1.4106e-5 I (rounded downward). This is a conditional implication, not an unconditional original Gram certificate.

## Reproducibility

Local extension V1_V29_edge_spectral_continuation.zip: 6008938 bytes, 76 files, 75/75 SHA-256 manifest checks and CRC passed.
SHA-256: 739d27d8902edf3120460403088a8fcd299f4223add80a50362d6426a8c96482
EDGE_SPECTRAL_CONTINUATION_RESULTS.json SHA-256: d76e893277a996cdcd5e871885563f21345af783f337ae59fd1a3918ee4dfa74
The extension contains actual new norm balls, edge witness, basis data, certificate JSON, independent verification scripts and logs, and exact arithmetic error-budget code. Large row/factor witnesses (3125125520 bytes) remain local; their hashes and regeneration instructions are included. Requires previous archives. This GitHub commit publishes the result record, not the large binary package.

Remaining: 121 canonical amplitude enclosures, nine full pair bounds, ten ideal-center spectral sectors, and final unconditional transfer. The true full G_D and physical HH/DH/DD remain unproved. V20 fixed-node DH obstruction is not removed by anchor Gram positivity. Main unchanged.
