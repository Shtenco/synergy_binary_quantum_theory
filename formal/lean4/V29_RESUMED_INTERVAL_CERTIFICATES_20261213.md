# Reverse V1–V29: resumed rigorous interval certificates (13 Dec 2026)

Restored the numerical, interval spectral, and monomial archives. The neighboring conversation record confirms that V20 Lean formalization and a sixth spectral sector were started; no completed additional proof was available in the checked branch or archives. All 36 original V1 archive file hashes match their saved manifest. No V61 input, no altered coefficients.

## Verified interval results

Using the inherited exact-rank volume and outward normwise arithmetic, nine further canonical KKV blocks were certified. Max center regression < 1.8e-15. New block SHA prefixes and Frobenius radii (upper enclosures):
- b67a2aa70cd5: 8.142028628365638e-7
- 1531e0beb1df: 2.4025944386403332e-6
- fcc07ccea7fd: 6.848574012651698e-6
- bb581386c136: 6.774911767718511e-7
- 00a704f586e6: 9.194383910763565e-6
- f8d77ae91579: 6.342639889837813e-7
- b285937added: 2.4739591448870053e-6
- 7a0c9b404d14: 9.518300041971522e-7
- da7ad13d0f92: 1.0431824037060432e-5

The 40821680493f block did not finish in the bounded pass and is not counted. The complete representative error propagation covers 52/187 canonical blocks, 97/350 ordered KKV products and 13/31 pair sums. Eight additional complete pair upper bounds:
(5,1) 3.9908970573205545e-6; (5,2) 3.990897057320537e-6;
(5,4) 6.211498178590063e-6; (9,1) 3.990897057322449e-6;
(9,2) 3.990897057322453e-6; (9,4) 4.080069643906595e-6;
(11,4) 8.798509034889272e-7; (11,5) 8.391871727017986e-7.
All eight are below 1e-5. Known representative operator error upper bound 0.00010535544894133883. All unknowns remain explicit.

## Signed incidence improvement

The 18 uncertified pair sums occur in 50 transported representative terms. Each error term has form E_t sum_i c_ti y_i. If every missing pair error is <= epsilon, Cauchy-Schwarz gives
||sum_t E_t (sum_i c_ti y_i)|| <= epsilon sqrt(n ||sum_t c_t c_t^T||) ||y||.
The exact integer incidence matrix has Gershgorin upper bound 24, n=50. Its factor sqrt(1200) is enclosed above by 34641017/1000000. With epsilon=1e-5, the total representative perturbation is < 0.000452. On the five previously certified center sectors the true projected directional Gram would then satisfy G_D >= 96*(0.000940-0.000452)^2 I = 0.000022861824 I. This improves the earlier conditional bound, but the remaining premise is not yet proved.

## Status and reproducibility

52/187 canonical amplitude intervals, 97/350 ordered KKV products, 13/31 pair sums, 5/20 ideal-center spectral sectors. Original full Gram positivity and physical HDA are still unproved. The previous 122 Lean declarations remain verified; runs 49091226476 and 49091226475 on the preceding commit completed successfully. No new Lean declarations claimed.

Local extension V1_V29_resumed_interval_certificates.zip, 47994 bytes, 32 entries, 31/31 manifest checks and CRC verified.
SHA-256 dd7458ef2480bddc66302474cccba8bc891c4a8cab41c5e01c50d0c851459205.
RESUMED_INTERVAL_RESULTS.json SHA-256 09a5065ad7b5d6cd2f66fb5241a66b0216ca1690f2bcd4db082edc7d26dad5e5.
Contains nine actual norm balls, their metadata, recomputed complete-pair and signed-incidence budgets, logs, and reproducible scripts. Requires the previous three archives. This commit publishes the result record; binary extension delivered separately. Main unchanged.
