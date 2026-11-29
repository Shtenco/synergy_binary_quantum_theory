# Changelog — TSCO contractive core v1

## Deliberate mathematical changes from the audited source

1. **Metric restoring term added.** The source metric update has only dissipative positive terms and a lower clipping boundary. The replacement uses a strongly convex restoring potential centered at \(g=1\), plus a nonnegative field source proportional to \(\psi^2\).
2. **Hard metric clipping removed.** The invariant interval follows from positivity and row sums of an M-matrix resolvent; no post-update clipping is used.
3. **Memory compressed to a Markov state.** The exponential memory is represented by an explicit state variable with a stable affine recurrence.
4. **Field feedback made globally bounded.** A tanh activation defines the field update on all real inputs and supplies a global 1-Lipschitz bound.
5. **All assumptions are explicit.** The graph Laplacian, row-stochastic kernel, state domain, forcing, and parameter values are part of the model definition.
6. **Proof obligations are separated.** Finite-graph existence/stability is proved; continuum and physical interpretation are not claimed.

This is a replacement theory branch, not a source-compatible patch.
