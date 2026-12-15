# Exact invariant rank 528 — selected KKV82 source 669

15 December 2026. Starting from the archived KKV82 64×1 interval and its 1024 spectator coordinates, the global source orbit has size 192, stabilizer size 2, and invariant fiber dimension 528 by the exact character calculation. Its intersection with the complete necessary root-0 support comprises exactly 24 sectors, all a single free S4 orbit. This was checked by direct support enumeration.

Under the original signed Q4 covariance, the root-0 component of the unweighted stacked map applied to a globally averaged source vector is

    M = (1/384) sum_{h in H} sign(h) U_h B sum_{k in G_s} U_k.

Local leg permutations use exact 112-bit dyadic CG overlap intervals in outgoing bases, with the global edge orientation sign counted once. 384 distinct root-action/vertex orthogonality checks (repeated in each of three batches), eight source involution controls. Row sampling is only a means to select a minor; it is not a physical truncation. The rank upper bound 528 follows from the stabilizer projector. The interval inverse witness gives rank >=528 using 768 sampled output rows and all 1024 input columns. Exact integer recheck quantizes the candidate inverse and center, bounds the entry errors, and proves a defect of 69716849445/70368744177664 < 1. No overflowing integer dot products. Hence exact rank 528 on the selected source invariant subspace. The target sector dimension is 2864. This does not prove target surjectivity or eliminate any of the 18 outstanding joint rows.

## Reproduction

From this directory, with Python, NumPy, SciPy and SymPy installed:

```sh
for i in 0 1 2; do python project_kkv82.py --samples 768 --batch "$i"; done
python project_kkv82.py --samples 768 --assemble
python verify_invariant_integer.py KKV82_INVARIANT_MINOR.npz --out KKV82_INTEGER_CHECKS_768.json
```

Local execution used transcribed V01/V12 evaluator functions. The published script supports the original repository modules as a fallback; that native run has not yet been checked. The original 7.5 MiB binary minor is preserved locally; its SHA-256 is recorded in KKV82_INVARIANT_SUMMARY.json. This commit publishes the reproduction code and numerical summary, not that binary. No new physics coefficients, no new Lean compilation, no change to historical joint-orbit counts.
