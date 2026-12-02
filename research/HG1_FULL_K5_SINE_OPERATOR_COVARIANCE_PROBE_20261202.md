# HG-1A/1B: Single-Column Full-K5 Sine-Constraint Covariance Probe

**Date:** 2026-12-02  
**Related PR:** #91  
**Status:** probe and workflow added; numerical execution pending

## 1. Test identity

The kinematic basis-action gate tests the induced S4 action on all ten edge labels and all five intertwiner factors. The next diagnostic applies that action to an actual production constraint column.

For the reference state
\[
|\psi\rangle:
\quad s_e=\tfrac12\ \text{for all ten edges},\qquad K_v=0
\ \text{for all five vertices},
\]
and finite link cutoff \(J_{\max}=3/2\), the probe evaluates the production safe sine-ordered local constraint \(H^{\mathrm{sine}}_{E,0}\).

For each of the 24 permutations \(p\in S_4\) fixing vertex 0, it compares
\[
U_{\mathrm{K5}}(p)\,H^{\mathrm{sine}}_{E,0}|\psi\rangle
\quad\text{with}\quad
H^{\mathrm{sine}}_{E,0}\,U_{\mathrm{K5}}(p)|\psi\rangle.
\]
The sparse-state transport relabels every edge and transforms each of the five local intertwiner labels using the same production-oriented tensors and epsilon orientation conversion as the full basis-action gate.

The relative defect is the Hilbert-space sparse coefficient norm of the difference divided by the larger output norm.

## 2. Implementation

- \`scripts/bqg_k5_full_s4_sine_operator_covariance_probe.py\` computes the reference constraint image, transports it under every S4 element, recomputes the constraint on the transformed input, and records all 24 defects.
- \`.github/workflows/bqg-k5-full-s4-sine-operator-covariance.yml\` runs the probe and uploads its JSON artifact.

The probe uses the zero-aware volume convention through the existing migration helper and the repository's \`safe_H_sine\` implementation. It is deliberately a one-column falsifier/control, not a full matrix construction.

## 3. Interpretation

A small defect for this column is evidence only for covariance on this one finite input and cutoff. It does not prove:
- covariance on every source spin sector or every basis column;
- covariance of each primitive \(T\)-sequence independently;
- covariance of the complete multi-vertex sum or actual master operator;
- preservation of the physical kernel or physical inner product;
- a continuum or refinement statement.

A non-small defect is a useful counterexample to the proposed full K5 action/operator covariance at this finite regulator and must be diagnosed rather than averaged away.

**Status:** numerical result pending. HG-1A/1B remain OPEN.
