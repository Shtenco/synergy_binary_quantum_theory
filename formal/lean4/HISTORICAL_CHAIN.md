# Historical proof composition (V17/V18/V21/V27)

Recovered the V17 optical map from the original report at commit 86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9 and the archived monolith optical_matter routine. The original ZIP remains missing; this is reconstruction, not recovery of original archive bytes.

- OpticalV17: 27 screen contractions, 20 curvature coordinates, exact rank 19 (rational elimination), trace rank 9, tracefree rank 10. The inverse of the augmented 20-by-20 system was checked entrywise (400 equalities). All 27 rows annihilate the constant-curvature ray. Five Lean declarations encode the kernel and reconstruction. The appended gauge is coordinate 0, not the scalar curvature gauge of the historical report, so the determinant is different.
- HistoricalChain: four declarations reusing Core/Continuation: optical null-source Einstein components, associative radial clocks, faithful two-sided transport and bracket intertwining on the history image.
- The pointwise cosmological term is supplied through its trace relation; proving it is constant on a connected manifold requires differential Bianchi and stress conservation, not just this algebraic statement.
- Actual microscopic carrier equivalence and focusing remain explicit premises; the algebraic theorem does not derive these premises.
- No new physical axioms or placeholders are authored. All nine declarations passed compilation and axiom inspection with zero native compiler dependencies in https://github.com/Shtenco/synergy_binary_quantum_theory/actions/runs/49048477466/job/150871550371.
