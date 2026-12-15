# BQG Reverse Core V18: inverse microscopic HDA reconstruction

Scope: frozen finite SO(5) vector-link K5 oriented Euclidean node sums on the 140-dimensional Gauss carrier; all 32 fully active boundary states. Not the full Lorentzian Peter-Weyl Hamiltonian. The explicit 3D route/habitat extension is a candidate model, not a derivation of the route sector, inverse metric, or physical continuum limit from the frozen binary dynamics.

## Source provenance

Original source repository: https://github.com/Shtenco/synergy_binary_quantum_theory

- scripts/su2_quantum_link_vector5_gate.py (blob 8190134276d57864ff5a24b074366c2d78a208d5)
- scripts/k5_quantum_geometry_bridge.py (blob 12c973ec3e03ef1c1c2a9b4b449342e4d363ed0c)
- scripts/k5_thiemann_constraint_gate.py (blob e926cf9c02529560d5aeba2b34f482cde908cfbb)
- scripts/k5_oriented_quantum_hda_gate.py (blob 38226e5033b965738e03a34c871460639b6816ca)
- scripts/peter_weyl_route_dressed_local_gate.py (blob 4523a3e517dde836d763a712b9a5aa8f83eac616)
- scripts/peter_weyl_three_node_graph_hda_gate.py (blob 54de6d6bd040b8b158ff5b83d8dd9c4c86e903ff)

The local implementation transcribes the source definitions independently using exact integer endpoint contractions rather than the original sparse magnetic-state iteration. Historical independent regression: all ten projected HH graph-leakage squared fractions 37/69, projected spectrum {-768 x6, 0 x20, +768 x6}. The exact symbolic link check separately establishes that all four transporter components are sqrt(2) times their integer matrices, and all unnormalized local Gauss Gram factors are exact.

## New inverse test

Define H_v = (T_v + T_v^dagger)/2 using the original oriented sum. Let C_vw = -i[H_v,H_w] (hbar=1). Five H and ten C are linearly independent. For D=sum d_vw C_vw, the stacked equations [D,H_v] in span{H_j} have 35 independent columns (10 candidate coefficients, 25 lapse coefficients). Thus only D=0 is possible in this constant-coefficient ansatz. The 45 DD commutators add 45 independent directions to the span of the ten C operators (modular rank 55). These are rational rank lower certificates after removing common scalar factors; full column rank gives equality.

More strongly, H_v changes only one triangular edge mask. An arbitrary graph-preserving coefficient operator cannot enlarge that support in products with H_v. The stacked DH residual on forbidden mask transitions has rank 10, certified by a 10x10 rational minor with determinant 430003 mod 1000003. This excludes every nonzero constant combination of the ten C operators even if the normal-side coefficients are arbitrary graph-preserving matrices. Leakage from the full graph for all ten HH candidates has rank 10 (minor 46269). DD produces 24 independent off-support directions at mask xor all ten edges (minor 72867). These conclusions do not rule out graph-changing operator coefficients, graph-dependent D combinations, refinement, or full Lorentzian dynamics.

## Constructive quantum HH extension

Define Q^{ab} as the matrix-valued flux Gram (average of five nodes, first three ordered legs in a chosen chart; not an inverse-volume-normalized physical inverse metric). Off-diagonal intertwiner matrix elements are retained. Q is independent of route coordinate and its matrix pencil is positive by construction. Metric components do not all commute. Let Omega(k)=sqrt(k_a Q^{ab} k_b), R_e[N]={N,Omega}/(2e), H_e[N]=sum_v N(y_v) H_v + R_e[N]. Coordinates y_v are chosen, not dynamically derived. All graph sectors retained.

For N=N0+e*n, M=M0+e*m, the exact identity [Omega,{f,Omega}/2]=[Omega^2,f]/2 gives the leading operator-valued metric shift even for noncommuting Q components. On any fixed finite Fourier input span with trigonometric lapses, the route term after subtracting the independently calculated metric shift is O(1), geometry-route cross term O(1), pure geometry term O(e), and the nonzero leading shift O(1/e). Hence normalized HH defects scale respectively O(e), O(e), O(e^2). This is a local small-patch scaling theorem for the defined extension, not full HDA with arbitrary lapse profiles. Two lapse pairs, three carrier modes and three vectors per carrier, 14 regulators from 1/4 to 1/32768. Max batch relative combined defect at final regulator 0.0008914454182046322. No fitted metric coefficient.

## DH negative control and remaining gap

A scalar route shift xi=(sin y1,0,0) and constant lapse 1 should give DH=0. The route-only D does not transport internal metric geometry and has nonzero commutator with H[1]. Four fixed Fourier carriers show relative defects 0.1321--0.7085 at e=1, normalized by the normal action, not by the zero target. Further, the trace of Q11 is 69.75; for a local traceless coordinate stretch the tensor law requires a variation +/-2 Q11. No finite internal commutator alone can realize that variation since trace of a commutator vanishes. A changing frame/graph or enlarged geometric domain is needed. Full DH/DD on a common physical geometry, production Lorentzian H, and physical metric/refinement remain OPEN. No unconditional proof of BQG or empirical confirmation.

## Reproduce

Python 3.10+, numpy, sympy. Run from this directory:

    OPENBLAS_NUM_THREADS=2 python micro_inverse.py
    OPENBLAS_NUM_THREADS=2 python verify_exact_link.py
    OPENBLAS_NUM_THREADS=2 python support_inverse.py
    OPENBLAS_NUM_THREADS=2 python verify_minors.py
    OPENBLAS_NUM_THREADS=2 python route_metric.py
    OPENBLAS_NUM_THREADS=2 python dh_metric_obstruction.py

The NPZ files contain original new integer matrix reconstruction and numerical matrices, full matrix-valued flux components, and results JSON files and logs. Exact modular minors independently rechecked with symbolic integer determinants. The external route is an explicit proposed completion, not part of the unchanged production Hamiltonian. No repository mutation was performed in this turn.
