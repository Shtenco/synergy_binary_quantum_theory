# Reverse V1–V29: interval and spectral verification progress, 2026-12-13

All 356 ordered two-hit contributions from the preceding complete numerical calculation remain available. The original square/spur operator conventions, V19 covariance, V29 selected target, and physical coefficients are unchanged. No V61 input. The previous 122 Lean declarations remain unchanged. No new successful Lean run is claimed.

## Complete certified local-volume layer

All 520 ordered local-volume inputs of the 187 canonical one-hit KKV amplitudes were enumerated. They reduce to 71 permutation classes, containing 640 magnetic blocks (469 nonzero). Exact integer ranks of the unnormalized magnetic matrices 32 Q/i fix the zero eigenspaces; a verified eigendecomposition residual and orthogonality enclosure separate the nonzero spectrum. The scalar spectral-square-root comparison then encloses each volume matrix, without a floating-point cutoff to declare exact zeros.

- Exact permutation checks: 520/520.
- Minimum certified nonzero local Q spectral gap: 0.04518750652915297.
- Maximum volume entry interval radius: 2.692388112384535e-11.
- Maximum regression against the archived numerical volumes: 2.886579864025407e-15.
- All bounds use the original operator conventions and outward binary64 error estimates, conditional on IEEE nearest rounding and no unsafe fast-math/flush-to-zero.

## Original amplitude intervals

40/187 canonical one-hit KKV blocks now have rigorous entrywise intervals or Frobenius norm-ball enclosures. These propagate to 30/350 ordered KKV products and 3/31 complete KKV pair sums, with unknown errors explicitly retained. The remaining amplitude error budget is not available for the full map.

The original certified selected V26/V29 64x64 block was transported by exact V19 axis covariance to canonical block ba96eb954a60f05c6664c4132dafeef4042f0a557407fc1db56a139604811aa1. The inherited dyadic-center radius and exact CG recoupling enclosures give a stored numerical center error upper bound 3.3047521672173033e-9. Independent interval reconstruction also completed. The repeated-square canonical block f4e2a0438d721918df60c1ec015f9b80bc5f69c7534326c3da8f4fc8e3219c80 has entrywise max radius 7.66363775613113e-9 and Frobenius radius upper bound 3.339303790977534e-8.

Three complete pair sums in orbit 11 (zero-based pairs 0,1,3) are exact zeros, not just small numerical entries: the respective active sets are disjoint, the original local spin labels and canonical transformations agree in the reversed order, and the two tensor factors commute. Six ordered contributions cancel. Interval propagation independently bounds the same pair sums.

## Four rigorous center spectral certificates

Write J=[4 B,C]. A uniform lower bound on J*J on a group-representation sector also lower-bounds the projected directional Gram: <y,G_D y>=inf_x ||4 Bx+Cy||^2.

For each of the four one-dimensional irreducible characters of the original Q4 symmetry group, construct an exact monomial-orbit basis of the entire joint input sector. Restrict output to 7168 fixed rows of the representative target. All input basis columns are included; this is not a random input sample. For the stored dyadic row matrix A, check the Cholesky witness by an outward Frobenius bound ||A*A-shift I-LL*||<shift, then subtract the rigorous basis/gauge and numerical assembly error from the certified singular lower bound. Exact group transport supplies the factor 96 for the full center map defined from that representative.

| Translation character mask | Axis sign bit | Directional dimension | Normal dimension | Certified ideal-center full joint Gram lower bound | Remaining true representative amplitude error budget |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 665 | 2864 | 0.00043475962457484264 | 0.0021280850756774925 |
| 0 | 1 | 697 | 2864 | 0.00008503776062676882 | 0.0009411748012610846 |
| 15 | 0 | 665 | 2864 | 0.00008496583517563888 | 0.0009407766913989589 |
| 15 | 1 | 697 | 2864 | 0.00040521522106215724 | 0.0020545052655235856 |

For any rigorous true representative amplitude-error bound delta smaller than the last-column budget b, the true Gram on that sector satisfies G_D >= 96 (b-delta)^2 I. This error condition has NOT yet been established. These are strict certificates for the ideal group-transported numerical center, not the actual full original Gram. 4/20 center sectors have lower certificates. Five translation-weight Lanczos tests were performed, but their unconverged Ritz values are NOT lower spectral bounds.

## Reproducibility

The local extension package V1_V29_interval_spectral_pass.zip contains 268 files, including exact primitive certificates, interval block data, sparse orbit bases and output row indices, independent Cholesky and error-propagation verifiers, and exact disjoint-support checks. CRC and 267/267 file SHA-256 entries verified.
Archive SHA-256: 4097acccb00df1d31af74304affe8006c41d9c54cfe4eb4e0a0f2edfb646c1f8
Size: 10487708 bytes.

Prerequisite: previous V1_V29_amplitudes_complete_numeric.zip. Large dyadic row matrices and Cholesky factors (approximately 2.4 GB total) remain local; their individual SHA-256 hashes, sizes and regeneration instructions are in INTERVAL_SPECTRAL_PROGRESS.json. This GitHub commit publishes the result record, not the binary archives.

## Remaining gate

147 canonical amplitude enclosures and 16 center spectral blocks remain, as well as a complete error propagation that meets the certified singular budgets. The original full Gram positivity and physical spatial-generator identification, and hence unconditional physical HH/DH/DD, remain unproved. No additional physical axiom or fitted coefficient has been introduced.
