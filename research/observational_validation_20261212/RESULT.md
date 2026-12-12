# Observational comparison: BQG-TT-ISO-P

The protocol was committed before retrieving the numerical target: [49f6547](https://github.com/Shtenco/synergy_binary_quantum_theory/commit/49f65476507299e4f7b5295e7d8fcf868c9acdc7). This is a registered comparison with published astronomical inference, not a new detector experiment or an independent blind replication.

## Selection and data

GWTC-5.0 Tests of General Relativity (arXiv:2607.19293v1, July 2026), introduction and Table 1, explicitly omits the dispersive propagation test while methodology is refined. The May 2026 GWTC-5.0 cosmology paper arXiv:2605.27227 concerns luminosity-distance propagation rather than the requested quartic dispersion. Therefore use the registered fallback, GWTC-3, arXiv:2112.06861v3, Table VII and Fig. 12, 43 events. The 2026 Baka et al. reanalysis (doi:10.1103/bgvh-c1wj) is a separate methodological study, not a new LVK catalog-level release.

Source: https://arxiv.org/pdf/2112.06861v3 (printed p.24); independent accessible copy https://cris.unibo.it/retrieve/c3866eea-3e45-41f5-9ccd-2abc045cd998/2112.06861v3.pdf . Figure 12 negative-sign panel and the earlier table convention assign the 0.30 times 10^4 eV^-2 bound to A4<0; the v3 table caption reverses the signs relative to the figure/earlier convention. PDF screenshot retrieval failed; the sign assignment was cross-checked against the plotted values reported in https://events.ncbj.gov.pl/event/323/attachments/712/1111/TDent_PoToR2024.pdf (slide 31). To avoid overstating precision, retain both 3000 and 7400 eV^-2 as sign-label sensitivity controls; the decision is unchanged. The 3000 value is the nominal negative-sign bound, not a raw detector fit performed here. Official GWTC-3 release: https://dcc.ligo.org/LIGO-P2100456 . No raw posterior samples downloaded or fitted.

## Result

Frozen eta=-1/45 and a*=ell_P are conditional assumptions. E_P=1.2208901285838957e28 eV (approximately); with the registered SI constants the calculation yields A4=-1.4908512769403236e-58 eV^-2, uncertainty from G=3.350578960206292e-63 eV^-2. The nominal published B90=3000 eV^-2 gives |A4|/B90=4.969504256467745e-62 and log10(B90/|A4|)=61.303686933081345. Conditional upper length a90=7.25025621914157e-5 m. Using 7400 gives a90=1.13869807645938e-4 m. The published bounds are rounded.

**Decision: not excluded; non-discriminating.** The prediction is about 61 orders of magnitude below the nominal upper bound. This does not detect the predicted correction, favor BQG over GR, or validate the full six-coefficient physical model. The older LVK dispersion parameterization has propagation-convention limitations (see Baka et al. 2026); a group-velocity-consistent waveform reanalysis is not performed. Thus the comparison is at published coefficient-bound level only. The full BQG microscopic physical pole and absolute scale are not fixed by this test.

## Reproduction

Run compare.py with Python 3. No external dependencies. The two numbers from the published table are explicitly transcribed, not fitted.
