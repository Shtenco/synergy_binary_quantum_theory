# BQG — formal mathematical core in Lean 4

## OMEGA V — triangular repair

200/200 declarations in 16 modules verified at 832675248322c5ff3e285426abf287cd6c7a40f1; [CI](https://github.com/Shtenco/synergy_binary_quantum_theory/actions/runs/49390247826), [axiom register](TRIANGULAR_REPAIR_REGISTER.json). Seven new declarations and no new native dependencies. OMEGA VI computations are separate interval/analytic evidence.


## OMEGA II common master — 14 December 2026

193/193 declarations in 15 modules verified at f3bcb9b068e80d047bdbfc7ccbc6f956d5eff0df, [successful CI run 49340493631](https://github.com/Shtenco/synergy_binary_quantum_theory/actions/runs/49340493631), [complete register](COMMON_MASTER_REGISTER.json). Six new CommonMaster theorems; all new are independent of Lean.ofReduceBool. OMEGA III interval computations remain separate from Lean.


## Gauge dynamics audit — 14 December 2026

**187/187 declarations in 14 modules compiled successfully**, including 18 new GaugeDynamics declarations. [CI run](https://github.com/Shtenco/synergy_binary_quantum_theory/actions/runs/49185803755), verified source commit `36dbd7c06fb63c9b22bbad07b082d1a4b4f70e73`, [complete audit register](GAUGE_AUDIT_REGISTER.json). No unexpected axiom dependencies; 14 historical native-dependent declarations and zero new. The original V6 matrix and Spin(10) integer checks are external computational evidence, not all internalized in Lean. The physical gauge symmetry selection and HDA remain open.


## Finite Q4 pass 6 and historical corpus

Historical commit `ad99db1342ade64e189eb2141db38d65d167e7e2` passed 125 declaration checks across 12 modules: [full build](https://github.com/Shtenco/synergy_binary_quantum_theory/actions/runs/49104999649), [continuum audit](https://github.com/Shtenco/synergy_binary_quantum_theory/actions/runs/49104999577). The earlier 81/81 release below is historical.

The new module `BQG.FiniteQ4Transfer` adds 44 successfully verified declarations; the root imports all 13 modules and prints the dependencies of all 169 named theorems. See `THEOREM_REGISTER_PASS6.json`. The [full build and axiom audit](https://github.com/Shtenco/synergy_binary_quantum_theory/actions/runs/49155428168) passed at `10205cec022e18d44559de49a7956500a924cd90`: **169/169 declarations**, including **44/44 new proofs**, all without `Lean.ofReduceBool`. Of all 169, 155 do not depend on `Lean.ofReduceBool`; 14 historical declarations do. No missing axiom reports, `sorryAx`, or unexpected axiom dependencies. The audit record contains all named dependencies.

The new rational common coercivity bound is 139/5000000000000000, given the exact original matrix/norm/covariance premises. Five direct and fifteen projected transfer checks, 45 PSD scalar checks bundled in 15 sector theorems, exact rational aggregate budget, dimension counts, and the scalar/norm and summation implications are included. The 187 interval recurrences and large matrix residuals remain independently computed evidence, not fully internalized in Lean. No physical HDA proof is asserted.



## Historical verified release — 13 December 2026 (81 declarations)

All **81/81 declarations** passed Lean 4.19.0 / Mathlib v4.19.0 compilation and independent axiom inspection in [run 49048477466](https://github.com/Shtenco/synergy_binary_quantum_theory/actions/runs/49048477466) and [full build 49048477516](https://github.com/Shtenco/synergy_binary_quantum_theory/actions/runs/49048477516), at source commit `3d70622e9eb46b78cfa6f9379aafee00ce76fa9f`.

| Module | Passed | Native compiler dependency |
|---|---:|---:|
| Core | 32/32 | 0 |
| Continuation | 10/10 | 0 |
| V4Data | 6/6 | 5 |
| V4Spectral | 24/24 | 9 |
| OpticalV17 | 5/5 | 0 |
| HistoricalChain | 4/4 | 0 |
| Total | **81/81** | **14** |

No proof placeholders, custom physics axioms, missing axiom reports or unexpected dependencies. The 14 native-dependent theorems use or inherit `Lean.ofReduceBool`; the other 67 do not. See [verification record](VERIFICATION_20261213.json). The archived V4 block-spectrum gap 1152 and active gap 5760−1152√7 are certified with attainment. The optical and continuum theorems have explicit hypotheses; the complete original microscopic physical theory is not thereby proved.

The original source manifest is preserved in `SHA256SUMS.original-c4d439d`, and refers to the unmodified sources at commit `c4d439defc30b701904e5940de0f8cb6c168ad04`. The current `SHA256SUMS` describes the updated formal directory. The original V4 ZIP and generator are unchanged; the generator reproduces the original pre-optimization source, not the updated release. Run it in a separate checkout of the original commit to avoid overwriting verified sources.

**Lean 4.19.0 / Mathlib v4.19.0.** Verified continuation of the December 11–12, 2026 BQG reverse-core certificates. This package contains proof scripts, exact rational data reconstructed from the original V4 archive, and the generation program. No experimental particle mass is inserted.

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

In a separate checkout of the original commit:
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

The original Python rational reconstruction passed. `LOCAL_CHECK.log` records the historical limitation of the original local environment. The independent GitHub Actions runs linked above now provide actual successful Lean compilation and axiom audits of all 81 declarations.

The formal statements concern the archived finite block spectrum and exact algebraic parts of the historical theorems. They do not prove the graph-to-block reduction from all microscopic tensor constraints inside Lean, analytic common-domain continuum convergence, the physical noncommuting metric identification, a full interacting Lorentzian quantum HDA, dynamical selection of the numerical SM Yukawa couplings, or experimental confirmation of a nonzero quantum-gravity effect. The observational input is an explicit inequality. Those are separate statements, not hidden axioms. The theorem map identifies exactly what is being formalized.
