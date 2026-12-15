# BQG reverse core: K5 -> causal refinement -> Q4/V46 -> selected E/KKV

Scope: exact K5 tensor contraction, an exactly isometric *defined* tree refinement model, exact local-channel contraction and exact rank-three overlap for one declared port and basis assignment. The original K5 Euclidean projector's numerical rank-one certificate is archived at https://github.com/Shtenco/synergy_binary_quantum_theory/blob/785363b61271/K5_ACTUAL_MASTER_PROJECTOR_RESULT_20261115.md . The tensor definition is archived at https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/five_tetrahedron_vertex_gate.py . This does not establish that the isometric tree model is the physical BQG dynamics, nor that the original full E+KKV and D constraints have a nonzero common kernel. The fixed port assignment and direct placement into the stored local basis are controls, not derived dynamical embeddings. The null directions are reference geometric directions, not measured characteristics.

Reproduction (Python 3.10+, numpy, scipy, sympy): from the archive directory run these in order:

```
python bqg_reverse_core.py
python bqg_reverse_overlap_exact.py
python bqg_reverse_geometry_gate.py
python bqg_reverse_match_three_rows.py
```

The first script creates the results JSON and the next three extend it. The last script independently reproduces the old 3-row cost before evaluating the reverse target. Prior input matrices are supplied unchanged. The extracted V12 dependency files are supplied in their original directory structure. No coefficients of the fixed Hamiltonian have been changed. The output JSON records scopes and limitations.

The exact four-root overlap Gram has determinant 739643/1020490422755328. Its smallest eigenvalue is approximately 6.61571780947e-5. A one-root depth-two tree only has dimension two. The 16-dimensional four-root tree permits a rank-three overlap. The old single selected KKV block excludes the undressed all-half tree carrier. Three-row finite dressing preserves the overlap rank, with numerical moment-13 smallest compressed overlap 1.24306980855e-7; this is not an infinite moment bound. Exact finite feasibility uses the previous selected-row surjectivity assumptions. The original full physical kernel, intrinsic time, off-shell HDA and microscopic Einstein limit remain open.
