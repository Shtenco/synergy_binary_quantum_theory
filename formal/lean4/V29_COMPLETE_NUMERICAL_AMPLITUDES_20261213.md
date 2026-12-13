# Reverse V1–V29: complete numerical two-hit amplitudes (13 December 2026)

All 346 ordered products remaining in the previous pass were computed and assembled. The original fixed-Q4 square/spur endpoint rules, V19 locality/covariance and V29 selected target are unchanged. No V61 input and no fitted coefficient. This is numerical completion of the enumerated amplitudes, not unconditional physical HDA or a strict Gram spectral proof.

## Completion

- All 17 history classes resolved as numerical matrices or prior exact/support results.
- 356/356 ordered products including the previous six EE and four class-12 products.
- 187/187 canonical one-hit blocks for the new pass; 30/30 new pair matrices.
- Independent reassembly of 346/346 new products, maximum checkpoint error 5.551115123125783e-17.
- Eight original source SHA-256 hashes unchanged.
- Six earlier classes retain their interval/exact-support status; eleven KKV classes are numerical.

Newly completed per-class product counts: 1:83, 3:32, 5:53, 6:32, 7:32, 9:53, 10:7, 11:18, 13:4, 15:32. Total 346.

The initial canonical tensor-basis regression exposed an incorrect input-axis permutation; it was corrected and all affected intermediate sums discarded before the final independent reassembly. The corrected eight-block class-12 regression has maximum total-matrix error 4.076600168545497e-17. Two additional reverse-direction checks passed exactly at stored numerical precision. The real, adjoint and tensor-leg accelerated evaluators were independently regression-tested. Memory-limit interruptions were recovered using atomic checkpoints and smaller batches. Numerical volume eigensolvers and the original small-term deletion remain; this is NOT a rigorous error bound for the complete KKV map.

## Coherent full current and normal-range projection

The representative current now includes 50/50 parity paths and 102 local tensor summands. Its maximum stabilizer covariance test error is 1.850643634587466e-15. All 96 original selected target sectors are assembled matrix-free from the 262144-dimensional input to the 6291456-dimensional output. Four tested full-sector adjoint errors were at most 8.673617379884035e-19.

The normal map B uses all 192 transported blocks from the SHA-256-verified V29 dyadic center; 192 duplicate transport checks had maximum difference 1.3260002554451306e-12.

On a single fixed normalized random input the full numerical Schur-complement G_D = C*(I - B(B*B)^-1 B*)C was applied. CG converged in 70 iterations, info=0; relative residual 6.61528935932382e-11 and normal-orthogonality residual 4.120169863338079e-11. The numerical projected Rayleigh sample was 5.9163942868028325 (unprojected norm squared 9.336896016623568), with zero displayed energy-identity discrepancy. This value is NOT the minimum eigenvalue of G_D.

## Additional interval checks

Two one-hit KKV blocks were independently evaluated using the archived exact 112-bit CG/volume inputs and outward binary64 interval arithmetic:
- 8331276ff3f266bd8b713bf202d6aac223c57ed840897dc0a9b071fbac647bf4: 1x16, max entry lower 0.10122918346424896, max radius 9.54873520016286e-11, numeric center regression 7.077671781985373e-16.
- e1117ffe970a509ec616fb72b4875a443a04e710898dd30dbfa0ef53a42ff558: 16x1, max entry lower 0.060716146742727996, max radius 3.9265104011284903e-11, numeric center regression 6.938893903907228e-17.

These certify individual blocks, not the entire KKV family. The original IEEE-arithmetic and operator-formula premises apply.

## Reproducibility archive

V1_V29_amplitudes_complete_numeric.zip: 43088463 bytes, 368 files, 367 SHA-256 manifest entries, all ZIP CRC and per-entry SHA-256 checks passed.
Archive SHA-256: 2df0c6d806ce33440cbcaf039509949c597f53ec522651c3b170ed1a75ccbcfe
FULL_AMPLITUDE_COMPLETION.json SHA-256: f0bf17faaa5a6715e7228d284374e2348b259e5bd1bb450d98fbc82677206068

The user-side archive contains original inputs, all canonical cache blocks, all pair matrices, matrix-free operator terms, independent assembly verifiers, projection sample, interval witnesses and computation logs. This commit publishes the result record, not the large binary archive.

## Remaining mathematical gate

All enumerated amplitudes have been computed numerically. Strict positivity of the actual G_D requires rigorous error enclosures for all numerical KKV blocks, their coherent propagation through the complete normal-range projection, and positive certified lower eigenvalue bounds on the 20 irreducible multiplicity blocks. No strict full Gram positivity or physical HH/DH/DD is claimed. The previous 122/122 audited Lean theorems and main are unchanged.
