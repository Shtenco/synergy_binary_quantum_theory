# BQG — formal mathematical core in Lean 4

**Lean 4.19.0 / Mathlib v4.19.0.** Initial formalization of the December 11–12, 2026 BQG reverse-core certificates. This package contains proof scripts, exact rational data reconstructed from the original V4 archive, and the generation program. No experimental particle mass is inserted.

## Build

Install Lean using [elan](https://lean-lang.org/install/), then from this directory:

```sh
lake update
lake exe cache get
lake build
```

The root module prints the axiom dependencies of the main theorems. There are no proof placeholders or custom physics axioms in the authored Lean sources. The large finite V4 certificate uses `native_decide` (Lean's native computational reflection, with its associated trust in native evaluation); the algebraic proofs use ordinary tactics such as `ring`, `noncomm_ring`, `linarith`, and exact rewrites. Do not interpret an authored proof script as a successful kernel check before `lake build` succeeds.

## Theorem map

| Module | Declarations | Mathematical meaning |
|---|---|---|
| `BQG.Core` | `normal_coefficients`, `geometric_HH`, `geometric_DH`, `geometric_DD` | Exact pointwise V21 first/second-jet deformation identities with arbitrary inverse metric, not linearized |
| `BQG.Core` | `scalar_HH`, `scalar_HH_potential_independent`, `weyl_quadratic` | Local scalar HH cancellation, potential freedom, exact one-mode quadratic CCR identity |
| `BQG.Core` | `transport_HDA`, `reverse_HDA_defect` | All three bracket transport relations on a common associative operator algebra; exact defect identity |
| `BQG.Core` | `reconstruct_history`, `all_words_intertwine`, `refinement_defect` | V18 exact reconstruction, arbitrary finite history words and leakage criterion |
| `BQG.Core` | `master_zero_iff`, `physical_selector_gap`, `projected_clock_zero`, `clock_calibration_bound`, `two_projector_gap` | Master zero-set, selector gap, clock response, quantitative V29 and V16 inequalities |
| `BQG.Core` | `nine_null_directions`, `einstein_from_trace` | V17's actual six axial and three rational 3-4-5 null contractions; algebraic Einstein implication |
| `BQG.Core` | `higgs_neutral_mass_factor`, `yukawa_realizes_any`, `massless_pole`, `spectator_offset`, `hypercharge_trace_zero`, `hypercharge_cubic_zero` | Encoded SM mass-matrix factor, exact free-pole mass, flavor freedom and two anomaly sums |
| `BQG.Core` | `gw170817_sine_bound`, `walsh_inner` | Exact observational inequality reduction and Walsh tetrahedral Gram |
| `BQG.V4Data` | `active_intertwines`, `basis_left_inverse`, `basis_right_inverse`, `small_blocks_annihilator`, `gap_witness_equation` | Actual archived matrix certificate: 32x32 active block and all 25 nonzero small blocks, rational similarity and explicit witness |
| `BQG.V4Spectral` | `V4_exact_gaps` | Global gap 1152 and active gap 5760−1152√7, with lower bounds and attainment for the archived block spectrum |

## Original source and reproduction

`generate_v4.py` verifies the original archive SHA-256 manifest, reconstructs all raw master blocks from the original integer overlap records and the original Gram formula, and generates `BQG/V4Data.lean`. It verifies the similarity A B = B C, both inverse identities, all small annihilators and the global gap eigenvector by exact SymPy rational arithmetic. The master matrices are divided by 24 for the certificate; `V4_exact_gaps` restores the original scale. The 25 small blocks are padded to 4x4 by zeros; the 38 one-dimensional zero blocks are accounted for by the zero part of `OriginalSpectrum`.

```sh
python -m pip install sympy
python generate_v4.py original_v4.zip
```

The original archive is included unchanged. `V4_PROVENANCE.json` records the source archive hash, exact result hash, source generation checks and the emitted Lean file hash.

Historical sources:
- `research/reverse_core_v1_v29/reverse_hda/PROOF.md`
- `research/reverse_core_v1_v29/algebraic_limit/PROOF.md`
- `research/reverse_core_v1_v29/reverse_refinement/PROOF.md`
- `research/reverse_core_v1_v29/reverse_refinement/PHYSICAL_SELECTION_AND_CLOCK_BOUND.md`
- `research/reverse_core_v1_v29/standard_model/BQG_SM_THEOREMS.md`
- `research/reverse_core_v1_v29/predictive_equivalence/REPORT.md`
- V4 original archive (source commit 74a89b47e0a692509f5df4304e8192eb11bbde86)
- V17 original report (commit 86802d00cf24cc7b7bb8e43b4b7fb409e70ec1a9)

## Exact scope and verification status

The Python rational reconstruction has actually passed. **Lean compilation has not run locally:** Lean/Lake are not installed in the available container and the network cannot retrieve the toolchain. `LOCAL_CHECK.log` records that limitation. The supplied CI recipe is a build procedure, not evidence of an already completed build.

The formal statements concern the archived finite block spectrum and exact algebraic parts of the historical theorems. They do not prove the graph-to-block reduction from all microscopic tensor constraints inside Lean, analytic common-domain continuum convergence, the physical noncommuting metric identification, a full interacting Lorentzian quantum HDA, dynamical selection of the numerical SM Yukawa couplings, or experimental confirmation of a nonzero quantum-gravity effect. The observational input is an explicit inequality. Those are separate statements, not hidden axioms. The theorem map identifies exactly what is being formalized.
