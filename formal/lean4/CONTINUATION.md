# BQG Lean continuation

This supplement preserves the original certificate and historical manifest (now SHA256SUMS.original-c4d439d). It introduces ten theorem declarations in BQG/Continuation.lean.

| Result | Scope |
| --- | --- |
| ordered_structure_transport | Noncommuting ordered metric/constraint products are transported without a centrality assumption on the coefficient |
| commutator_intertwines | Exact compatibility of commutators with intertwiners |
| reverse_HDA_closed_iff | Necessary and sufficient cancellation of the algebraic vertical defect under the stated product-rule identities |
| potential_HH_invariant | Ultralocal potential cancellation, not a numerical mass derivation |
| radial_coefficients_zero, radial_coefficients_step, radial_coefficients_unique | Existence and uniqueness of the formal recursive coefficients at all degrees |
| weak_scalar_commutator_limit, weak_commutator_form, weak_commutator_limit | Weak-form limit criterion in a complex inner product space; no requirement of strong convergence of ordered second actions |

The source proofs are intended for Lean/Mathlib v4.19.0. The local runtime has no Lean installation and no network access to obtain it. CI has now established successful elaboration and axiom dependencies for all 10 declarations with no native compiler trust: https://github.com/Shtenco/synergy_binary_quantum_theory/actions/runs/49048477466/job/150871550434.

Build the original modules first, then:
```sh
lake env lean BQG/Continuation.lean
```

Historical source: research/reverse_core_v1_v29/reverse_hda/PROOF.md, research/reverse_core_v1_v29/mass_hda/REPORT.md and research/reverse_core_v1_v29/algebraic_limit/PROOF.md.

The original arbitrary graph-changing family still needs independent proofs of compatible refinement, first-action convergence and convergence of the physical metric-dependent targets. The formal recurrence alone is not a norm-convergent unitary continuation. No custom physics axiom or proof placeholder has been authored here.
