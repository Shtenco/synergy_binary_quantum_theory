# Prospective analysis registration: BQG reduced-TT isotropic quartic benchmark (2026-12-12)

## Scope and chronology

This registration fixes a new quantitative comparison with external astronomical observations before retrieving their numerical quartic-dispersion bounds in this analysis. The astronomical publications are public historical data, not newly acquired detector observations. The analyst knows that existing GR tests generally report no evidence of dispersion. This is therefore a prospectively frozen analysis of public held-out quantities, not a guarantee of fully blinded human knowledge or independent replication. The BQG full physical six-vector and microscopic absolute normalization are not yet derived. We test a specific conditional reduced-model completion, BQG-TT-ISO-P, not full BQG.

Historical prediction source: [TT_PROPAGATOR_FIRST_PASS.md](https://github.com/Shtenco/synergy_binary_quantum_theory/blob/b46dbad39e4c9b3de08a45742604d0a9cb973fec/TT_PROPAGATOR_FIRST_PASS.md), Git blob 936aadcb4c27da467d01074a46a41c08939444dd. Its already-frozen two-polarization transfer is
```math
4\sin^2(\omega/2)=\frac13\sum_i4\sin^2(k_i/2),
\qquad e_4(\hat n)=\frac{1/3-\sum_i n_i^4}{12}.
```
The angular average is -1/45; the cubic coefficient is -1/12. The original source explicitly says these are bare reduced transfer coefficients, not the final physical poles.

## Frozen hypothesis, units and prediction

H_P: the IR restores spatial SO(3) and eliminates the cubic anisotropy while retaining the bare scalar coefficient eta=-1/45 unchanged. The one common spatial scale is chosen as the Planck length a_*=ell_P (equivalently lambda_R_eff=1/(8*pi)). Both are declared benchmark hypotheses, not claimed as dynamically derived. No dispersion measurement is used to select or modify them. The leading light cone uses measured c. The quartic modified dispersion convention is E^2=(pc)^2+A_4(pc)^4+..., giving
```math
A_4=-\frac{1}{45E_P^2}=-\frac{a_*^2}{45(\hbar c)^2},
\quad E_P=\sqrt{\hbar c^5/G}.
```
The prediction is negative (subluminal), same for both polarizations and directions. Constants are SI c=299792458 m/s, h=6.62607015e-34 J s, elementary charge 1.602176634e-19 C, G=6.67430e-11 m^3 kg^-1 s^-2 (standard uncertainty 0.00015e-11). Use hbar=h/(2*pi), convert E_P to eV and A_4 to eV^-2. Propagate G uncertainty linearly (A_4 is proportional to G). Higher-order terms are not evaluated as new independent fitting parameters.

## Frozen external data selection and statistic

Primary: most recent publicly accessible LIGO-Virgo-KAGRA catalog-level tests-of-GR paper, with combined gravitational-wave modified-dispersion result for alpha=4 and A_alpha<0, and its official data release if available. Catalog chosen by publication/coverage, never by agreement. If primary does not publish a usable alpha=4 negative-sign combined constraint or samples, use the LVK GWTC-3 tests-of-GR release (arXiv:2112.06861, PRD 109 022001) and its combined alpha=4 negative-sign result. If neither provides a usable bound, report unavailable. Do not substitute an isotropic bound for a generic anisotropic physical BQG vector. Do not combine catalogs by multiplying overlapping posteriors.

Use published combined sign-specific 90% upper credible limit B90 on |A4|. If the release gives the associated dispersion length/energy, convert using its exact definition; do not assume units. If only samples are available compute the weighted 0.9 quantile of |A4| restricted to the negative-sign posterior using the release's documented combination and prior. If only a published numerical table/figure exists use its bound, recording precision and source, not invented raw samples. No waveform refit required for this bound-level test. This is a Bayesian exclusion comparison, not a frequentist rejection p-value.

Predeclared decision:
- |A4_pred| > B90: excluded by that published 90% credible limit under the adopted observational model/prior (not a universal exclusion of BQG).
- |A4_pred| <= B90: not excluded by this bound. Never call this empirical confirmation or a detection.
- unavailable or convention mismatch: inconclusive/no valid comparison.
Report R=|A4_pred|/B90, log10(B90/|A4_pred|), and the equivalent upper scale a90=hbar*c*sqrt(45 B90) for the fixed scalar coefficient, in meters, using consistent eV units. The scale bound is an observational inference under the stated hypothesis, not a measurement of BQG's fundamental scale.

An all-catalog bound including zero is not evidence that a nonzero benchmark is favored over GR; if sensitivity is insufficient, explicitly conclude the test is non-discriminating. No post-hoc change to eta, scale, catalog preference, sign, confidence level or acceptance rule. Record exact source URLs, release data provenance and code. Comparison with GW170817 and previously known graviton-mass constraints is excluded as the primary target because those were already discussed.

## Limitations

No observed particle masses or astronomical bounds calibrate this benchmark. The angular-isotropic completion and Planck scale are explicit extra hypotheses. A full six-Wilson-vector, dynamical vacuum selection and microscopic-to-physical scale derivation are prerequisites for an unconditional model-specific BQG test. This test can constrain the reduced completion, not establish a quantum-gravity discovery or worldwide priority.
