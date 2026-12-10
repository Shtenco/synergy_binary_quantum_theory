# BQG V58 — exact rank and orbit elimination

2026-12-10. The declared V41/V42 square-spur candidate with symmetric V15 volume is unchanged. Signed covariance of all-root amplitudes and the conservative support rule remain operator hypotheses.

The V57 reverse frontier has 38 inputs at j<=1. One new E block is 16x16 and invertible (minimum singular value 0.15239065491743903 for -(2/3)E); four new overlapping-square B blocks were evaluated, each 64x4 rank 4. Independent direct tensor contraction for the first B block differs by 6.1924e-17. The remaining 33 B blocks are not claimed calculated.

The 29 extra symmetry orbits plus two V57 orbits and the all-half input yield 8281 spin assignments, Gauss dimension 170328064. Thirty-one sequential E-only witnesses and a final all-half witness have exact conservative preimage certificates. All 32 local amplitude maps were independently verified using exact dyadic interval arithmetic at scale 2^-112, exact rational Q^2 annihilating polynomials, and the left-inverse test ||I-YA||_infinity < 1. Maximum bound among the 31 is 9.449409e-14. The final all-half 16x16 block has defect bound 1.433051e-16; spectator dimension 4096; exact l2 lower bound is stored in proof_summary.json.

Under the declared operator hypotheses, the common kernel on this finite direct sum is zero, even without requiring invariant states. This does not exclude physical states on larger carriers. The external support graph at j<=1 contains 16269 additional orbits, of which 188 directly reach the anchor and 3158 indirectly reach it, with 12923 outside that necessary path filter. Reachability is not amplitude sufficiency.

witnesses.json lists all 32 ordered spin witnesses. proof_summary.json records compact exact defect bounds and observed result counts from the successful local run. The original independent verifier and full archive were generated locally; the full original source/data transfer is not yet included in this commit. Full physical H, D/HDA, physical graviton/infoton and continuum Einstein derivation remain open.
