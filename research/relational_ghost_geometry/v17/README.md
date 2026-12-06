# V17 — Binary exchange volume and exact charge spectra

2026-12-06. Research result, not physical closure.

For spin-half constituents, P_ab=I/2+2 J_a dot J_b and T_abc=i[P_ab,P_bc]/4. The orientation-alternating combination T_*=(T123-T124+T134-T234)/4 equals the Weyl-ordered determinant of the three relative fluxes divided by four. For collective faces the triple is the sum over triples of distinct constituents on those faces. This is an exact construction given the SU(2) lift, not derivation of the lift from commuting Walsh characters or selection by microscopic histories.

On four spin halves Q=J_tot^2=sum_{a<b}P_ab, P_G=(Q-2I)(Q-6I)/12. Exact integer matrices give T_*^2=3P_G/16 and V_*=3^(1/4)P_G/2. On one-hit charge J=1/2, changing one face to j=0 yields signed eigenvalues +/-sqrt(3)/16 each twice; changing it to j=1 yields +/-5sqrt(3)/16 and 0 each twice. See exact_exchange.py and exact_exchange_results.json. The local NumPy diagnostic binary_volume.py gives maximum residual 6.88e-16 across nine named checks.

The ambiguity is not removed by symmetry and a leading classical limit: f=1+J_tot^2/(1+sum_a J_a^2)^2 is positive, equals 1 on Gauss states and approaches 1 uniformly as sum_a j_a(j_a+1) grows (J_tot^2 <= 4 sum_a j_a(j_a+1)). Yet it changes charged volume at finite spins. Cubic minimality remains an additional hypothesis.

The original MICRO_WALSH_QGEOM_BRIDGE.md explicitly declares the Pauli lift rather than deriving it. An illustrative twisted binary translation X|a,b>=|a xor 1,b>, Y|a,b>=(-1)^a|a,b xor 1> obeys X^2=Y^2=I, XY=-YX, XYXY=-I and spans M2(C) as an abstract algebra represented with multiplicity two. Untwisted translations commute. The minus plaquette phase is a candidate necessary feature of this projective translation construction, not evidence that original BQG histories select it. Need to derive actual route amplitudes and the gauge-invariant square holonomy. No physical gate promoted.

Run python exact_exchange.py and python binary_volume.py (NumPy). Full open KKV, physical kernel, projector, metric/HDA, GR and independent infoton remain open.