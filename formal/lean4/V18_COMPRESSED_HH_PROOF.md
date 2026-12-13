# Reverse V18/V21/V27: exact projected residual and compensation criterion

Only Reverse V1–V29 sources used. The new calculation reconstructs the original V18 matrices from the SHA-256 verified monolith payload, checks the 700 stacked integer equations and obtains the 22-coordinate primitive intermediate kernel vector n1 with Gram norm squared 464. All its sectors are one-dimensional singlets.

For fixed cosine lapses along the first two coordinate axes, input k=0 and output k=e1+e2, the scaled residual on each sector is (3/320)(a-b-sqrt(c)(sqrt(a)-sqrt(b))), with a,b,c the original squared frequencies in units 3/20. The exact weighted groups (a,b,c,weight) are:
(0,0,0,8), (0,2,2,8), (0,3,3,16), (2,0,2,8), (2,1,3,16), (2,3,3,128), (2,4,4,64), (3,1,2,16), (3,1,4,64), (3,2,3,128), (3,3,0,8).

Thus the n1-to-n1 physical-corner coefficient is exactly
r = (81-21 sqrt(2)-21 sqrt(3)-6 sqrt(6))/9280
  = 0.000024947173978395713 > 46299/1856000000 > 0.000024.
The strict lower bound follows by rational upper bounds on the three square roots. The squared full residual norm on normalized n1 equals (1539-153 sqrt(2)-297 sqrt(3)-315 sqrt(6))/1484800. The full norm is 0.004966005540328682; leakage norm outside the kernel is approximately 0.004965942877750977 (the residual preserves spin masks and n1 is the only kernel vector supported on these intermediate masks). These are scaled coefficients, not the unscaled commutator at fixed regulator.

## Exact consequence
Let P be the original finite common-kernel projection. Every nonempty H-only word annihilates P on both sides. Consequently for arbitrary RN, RM and corrections BN, BM with P BN=BN P=P BM=BM P=0:
P [RN+BN,RM+BM] P = P [RN,RM] P.
This follows by expanding the commutator, not an asymptotic estimate. In particular the H-only vertical part of V21 and convergent H-only history sums cannot cancel the above compressed route defect merely by being added to the route Hamiltonian. Unitary conjugation of *all* old operators also preserves any nonzero defect. V21 independently cancels the bare microscopic commutator by clock derivatives on its supplied embedding; that is a different construction, not a derived cancellation of the fixed-route defect. The V27 modified clock extension is not an identification with the original microscopic physical space.

The result identifies exactly why the previous route ansatz fails even on its original finite common kernel. It does not exclude an independently reconstructed metric/history coupling, nor the full original Lorentzian BQG. Such a coupling must change the leading compressed bracket or independently establish a different physical shift/carrier; we do not insert a fitted counterterm. No unconditional microscopic-to-continuum HDA claim.

Reproduce from the repository root:
    OPENBLAS_NUM_THREADS=1 python formal/lean4/verify_v18_compressed_hh.py BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py results.json

Local exact reconstruction passed. ContinuumGR 9/9 already passed in run 49080753526, job 150975001304. Five added Lean declarations and repairs to the remaining two modules await CI.
