# Reverse V1–V29: monomial symmetry and refined interval follow-up

All 356 original numerical products retained; no V61 input and no changes to physical coefficients or numerical centers. Previous 122/122 Lean declarations remain unchanged (latest previous run 49089566271 succeeded).

## Exact symmetry of the complete joint map

Use J=[4B,C], with the original normal and directional group representations. Because B and C intertwine and B*B is strictly positive, G_D=C*(I-P_B)C has quadratic form inf_x ||4Bx+Cy||^2. On each isotypic sector the minimizer belongs to that sector, so a positive joint Gram lower bound transfers to the directional Gram.

For each of the 20 irreducibles of F2^4 semidirect S4, a one-dimensional subgroup character inducing the little-group irrep was constructed and checked in exact Z[zeta_6] arithmetic: 3074 subgroup-character homomorphism checks, 84 character-orthogonality checks, and exact agreement with the prior directional multiplicities. The character line contains exactly the multiplicity space by Frobenius reciprocity. Total joint input dimension 1310720, largest joint multiplicity 27363. The 96 target-sector orbit decompositions are computed for every subgroup. This is an exact reduction, not a spectral proof of all blocks.

## Refined original volume and amplitude intervals

The previous certified magnetic-block functional-calculus error is already Frobenius-norm bounded. In the entrywise representation it had been added to every element. Recover an upper bound for the arithmetic radius by outward subtraction, and add the functional-calculus error once per magnetic block. Combine disjoint magnetic blocks by the square root of the sum of squares. All 71 local-volume permutation classes checked: maximum Frobenius radius falls from 1.6563127884309962e-9 to 5.1962189150324616e-11, with centers unchanged.

The concrete regression on canonical 07a0e1865047 reduced the radius from 2.6538197509787527e-6 to 4.932470019514302e-7. Three additional one-hit blocks certified, giving 43/187 canonical blocks and 36/350 ordered KKV products. Complete pair certificates: 5/31 (including three earlier exact-zero pairs). New complete pairs (5,5) and (9,5) each have operator error <=2.4179788534326926e-6.

The representative map contains 102 transported terms. Known contribution to the joint operator-error bound, including both scaled normal blocks, exact locality cancellations and all transport-roundoff terms, is <=1.6752439548719763e-5. There are 26 missing pair-error radii; they enter 78 terms, with total absolute directional-column weights (36,30,30,12). They are NOT assumed to vanish.

## Fifth strict center spectral certificate

The A4 nontrivial one-dimensional character induces the two-dimensional S4 irrep at translation weight 0. All 5712 normal and 1359 directional columns are included in the exact orbit basis. One representative target suffices (96-sector orbit). A 12288 x 7071 dyadic row matrix was assembled; row-action regression 1.4669148694490905e-16. Shifted Cholesky at 1e-6 succeeded. Independent blocked HERK residual verification, with outward complex dot-product and accumulation bounds, gives:
- Total exact dyadic residual upper: 1.060961217750033e-9.
- Strict dyadic row Gram lower: 9.989390387822498e-7.
- Strict dyadic row singular lower: 0.0009994693786115959.
- Gauge/orbit/assembly operator error upper: 7.35942392913169e-7.
- Remaining true representative amplitude error budget: 0.0009987334362186824.
- Ideal center full joint Gram lower: 9.575697375563295e-5.

Thus 5/20 center sectors have rigorous certificates. They do not prove the true original Gram without the missing amplitude radii.

## Explicit sufficient remaining error goal

If each of the 26 remaining pair operator errors is <=1e-5, the representative error is <0.000587, since the known part is <0.0000168 and sqrt(36^2+30^2+30^2+12^2)<57. The minimum remaining true-amplitude budget among the five already-certified center sectors exceeds 0.000940. Under that still-unproved amplitude condition the true directional Gram on their isotypic sum is >=96*(0.000940-0.000587)^2 I = 0.000011962464 I. This is a conditional exact implication, not an unconditional lower bound.

## Reproducibility

Local extension V1_V29_monomial_interval_followup.zip, 2306049 bytes, 32 entries, all 31 SHA-256 manifest entries and ZIP CRC verified.
SHA-256: 44a070fd8475aa55107c0c55663c2e02ed18b7975bd7e1ec245b76116f230919
Result JSON SHA-256: 7e7065856dcf4cbb16d27edce4e072f7420cc658edf1d6c2f6f0f4c6c7ce66ce
Large local witnesses not included in the extension:
- Row matrix 1390215296 bytes, SHA-256 dc8902e5c03a6275a0ace68662dfe75729380f80cf366718b0020c30e9277f55.
- Cholesky factor 799984784 bytes, SHA-256 42b72d8f61dc656a72560be9e001944448d7484aabb6c7e04b583d8a29dac4dc.
The extension includes code, exact character data, sparse orbit bases, row indices, interval balls, error-budget records and the independent spectral verifier. Requires the two preceding numerical/interval extensions. This commit publishes the report, not the binary archive.

Remaining: 144 canonical amplitude enclosures, 26 complete pair bounds, 15 center spectral sectors, and the full perturbation proof. Strict positivity of the original full G_D and unconditional physical HH/DH/DD remain unproved. Main unchanged.
