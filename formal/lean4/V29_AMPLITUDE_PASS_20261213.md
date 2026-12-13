# Reverse V1–V29: actual two-hit amplitude evaluation

13 December 2026. Original V01 fixed-Q4 square-spur evaluator, V19 exact covariance/locality and V29 selected target. No V61 input, no new physical coefficient. The scope is the original declared square/spur endpoint rules, not an independent proof of full Lorentzian graph-changing dynamics.

## Verified computations

The 17 parity classes are further expanded into actual unordered square pairs, both root orders and admissible intermediate spin assignments. Under the original V01 endpoint rules there are 356 required ordered products (6 EE and 350 KKV–KKV) and 553 distinct required one-hit blocks. Intermediate doubled spins are 0..3 for this input and target. Two KKV classes (16,17) have empty support. Sixteen individual square-pair combinations commute by the root-star locality rule; one entire EE class (14) is exactly zero.

Reusing the original 112-bit dyadic E evaluator and outgoing Clebsch–Gordan recouplings, the four EE representatives have 64x64 active matrices, spectator dimension 1024. Certified nonzero entries and maximum-entry lower bounds:

| Class | Nonzero intervals | Lower bound |
|---|---:|---:|
| 2 | 256 | 689954474677665006672146775331317/5192296858534827628530496329220096 |
| 4 | 192 | 688926155901008636213812490697771/5192296858534827628530496329220096 |
| 8 | 192 | 688926155901008636213812490697771/5192296858534827628530496329220096 |
| 14 | 0 | 0 (exact locality) |

Maximum interval width 6.975718258570568e-31. The original evaluator's reverse blocks were checked against the adjoint intervals.

## Completed numerical KKV class 12

Both root orders and all four noncommuting intermediate products have been evaluated, including repeated-square terms. Product Frobenius norms: 0.012356849137907352, 0.02277254979337604, 0.03876686567821084, 0.12602262527557487.

The summed 256x256 active block has Frobenius norm 0.13263695173547235, maximum entry magnitude 0.01649118655738151, numerical minimum singular value 9.782966631791603e-05, numerical rank 256 at tolerance 1e-10. This is not an interval certificate: the archived numeric evaluator uses small-term deletion and floating-point eigensolvers. This block does not by itself prove the rank of the complete projected directional map.

## Scope and next actual calculation

Six classes resolved by exact support/locality or interval computation; one further class computed numerically. The ten remaining classes and ordered products are: 1:83, 3:32, 5:53, 6:32, 7:32, 9:53, 10:7, 11:18, 13:4, 15:32, for a total of 346. These must be assembled coherently before the normal-range projection and symmetry-block Gram calculation. Strict positivity of the actual G_D and unconditional physical HDA are not proved. The prior 122/122 audited Lean declarations are unchanged.

## Local reproducibility package

The calculations, full integer interval endpoints, surviving spin assignments, complete numerical class-12 matrix, checkpoints, original eight byte-identical archive inputs and verifiers have been packaged locally in V1_V29_amplitude_pass.zip (1007976 bytes, 25 files).
SHA-256: 6c9378c3cf7d109e4c2bae148532612b84b93503ef84ce1c1f513a7c1a74d69b.
The local amplitude_pass_results.json SHA-256 is 601a97b1523ad2f6c00ca535c2b7904051f63d7a3eae5e9c9e0116fd01801357.
This commit publishes the result record, not the binary package.

Original input SHA-256:
- e_pilot.py: 8811257d9598c8711596a79b58e8fd6628f136c30bf5dbad8307ed0731a9f675
- certify_unique.py: 75af92af70e496a0cbce531f763aa1b0343d29187ceba6fca72b245b670763d2
- parallel_B.py: 5edab0530f9249ea3b77b0c36f82d382f44d97dc27f4ab6ef6b8a8f78621b1c8
- parallel_E.py: ff90f692c7323e14cdd8b0abbc9355a48255af3428741e345df4847e4e64f5dc
- frontier.py: 1c7c91068fe274eaba058a1fe07d29d1ccfaed2990eba917ce5eab971e683ed6
- interval_b.py: d4aef9be23bb0a6e994e4e5bb1887888b29a63269313475fe2e69375db93bd35
- README.md: 45c071b765b75b8d902c5ccfe2beab7ded944e929d4a3384a87fbb6c26963db1
- kkv_interval_certificate.json: 9f6e754e0e141bab33dac31a5fb7b274c093375e112384735c7ca935a1d4397d
