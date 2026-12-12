# SYNERGY BQG: Reverse Core V1–V29 + Standard Model representation

12 December 2026. This is an exact encoded representation theorem and a reference continuum extension, not a derivation of the physical Standard Model or of the full original quantum HDA. The original archive payload and previous scalar matter checks are unchanged.

## Reproduction

Python 3.10+, NumPy, SciPy, SymPy.

```
python -m pip install numpy scipy sympy
python BQG_REVERSE_CORE_V1_V29_SM_MONOLITH.py standard-model --output results.json
python BQG_REVERSE_CORE_V1_V29_SM_MONOLITH.py self-test --output full_results.json
```

The second command re-runs the original V21, V24, V26, V27 and V29 verifiers, alongside the V6 reconstruction, scalar-matter, optical and new gauge representation tests. No new original production amplitudes or complete historical re-execution claimed. V17 original ZIP remains missing; its optical theorem is reproduced independently. `BQG_SM_RESULTS.json` and `BQG_SM_FULL_RESULTS.json` report the actual runs. `sm_module.py` is the readable new module (embedded into the executable, not needed separately). The original monolith metadata records exact hashes of embedded source files. No GitHub writes.

## 1. Encoding into the V6 logical kernel

The original V6 rational computation reconstructs a three-dimensional common kernel of the five corrected constraints in the 140-dimensional carrier. Gram matrix diag(57344/9,1,928). Let J0 be its normalized isometry and E_ab=J0|a><b|J0*. Matrix units multiply exactly and are annihilated on both sides by the five corrected constraints. This is V6's kernel, not a claimed identification with the later Peter–Weyl physical kernel.

Use five copies of the existing V6/V15 logical qutrit and select states 0,1 in each. Their tensor product embeds the 32 occupation states into a 243-dimensional logical carrier. With z=diag(1,-1,1), c=|1><0| on one qutrit, define C_i=z_0...z_(i-1)c_i. On the 32-dimensional code these satisfy {C_i,C_j}=0 and {C_i,C_j*}=delta_ij. The 10 Majorana matrices C_i+C_i*, i(C_i-C_i*) realize Cl(10). Their even products preserve occupation parity. The even 16-dimensional spinor is Lambda^even C^5 = 1+10+5bar under SU(5); the odd sector is the conjugate. This is internal spinor chirality, not automatically four-dimensional Weyl chirality. A physical fermion field additionally requires its Lorentz spinor, anticommutation between spatial modes and a physical chiral continuum regulator. The construction uses additional copies of already existing code cells, not five spatial coordinates or new fundamental particles. The physical dynamical selection of these copies and of the even sector is not established.

## 2. Gauge group, hypercharge and matter weights

Select the internal splitting C^5=C^3+C^2. The stabilizer of the splitting in SU(5) is S(U(3)xU(2)), with Lie algebra su(3)+su(2)+u(1). Explicit map (A,B,z)->diag(z^(-2)A,z^3 B) from SU(3)xSU(2)xU(1) is onto; its kernel is the six elements z^6=1, A=z^2 I3, B=z^(-3) I2. This gives the usual Z6 quotient in this embedding. The trace-free central generator must have 3 yc+2 yw=0, fixing relative weights -2:3. Normalization yw=1/2 is the conventional weak doublet normalization, not a dynamical prediction. Y=diag(-1/3,-1/3,-1/3,1/2,1/2). T3 acts with +/-1/2 on the weak block. For any occupation set S, Y(S)=sum_i in S Y_i and Q(S)=Y(S)+T3(S).

The 16 states give (3,2)_(1/6), (3bar,1)_(-2/3), (3bar,1)_(1/3), (1,2)_(-1/2), (1,1)_1, (1,1)_0. These are the 15 SM Weyl species counted by internal color/isospin states and an additional sterile neutrino singlet, expressed entirely as left fields. The six representations are computed from exterior powers, not independent per-species charges. The 12 complexified gauge generators close exactly, as do their adjoint matrices. Their compact real form has 8+3+1 gauge directions. There is no physical derivation that the split is preferred, that the extra SU(5)/Spin(10) directions have a mass, or that only these 12 gauge bosons propagate.

Known mathematical precedent: J. Baez and J. Huerta, The Algebra of Grand Unified Theories, https://math.ucr.edu/home/baez/guts.pdf . The exterior-algebra binary encoding and 16 spinor are known; the current contribution is their exact integration with the V6/V15 encoding.

## 3. Anomaly cancellation and three-generation reference

Computed all 12^3=1728 cubic coefficients tr(T_a{T_b,T_c}) in the 16 representation using integer matrices (the complexified basis spans the compact generators after complex linear combination). All vanish. Also tr(T_a)=0 for each generator; sum Y=sum Y^3=0. With 3 colored doublets and one lepton doublet there are 4 SU(2) doublets, even, so the ordinary Witten SU(2) mod-2 anomaly cancels. This covers the conventional perturbative gauge and mixed gravitational-U(1) anomalies and the ordinary Witten test for these field assignments, not all possible global anomalies of arbitrary background structures. A separate retained logical qutrit provides three identical copies of the representation (48 internal states); this is a chosen encoding, not a derivation of the observed generation number. The ratio tr(T3^2)/tr(Q^2)=3/8 is the conventional unification-normalization trace identity, not a low-energy Weinberg-angle prediction.

## 4. Gauge-invariant Higgs and Yukawa tensors

Select the colorless weak doublet H=(1,2)_(1/2) in the fundamental 5. It can be represented by two one-excitation states in a logical qutrit; arbitrary bosonic field occupation requires further construction. The wedge-volume form on C^5 gives the up-type invariant on Q,u^c,H (Lambda^2 x Lambda^2 x Lambda^1 -> Lambda^5). The identification Lambda^4 C^5 with (C^5)* through the volume form gives the down-type and charged-lepton invariants by contraction of Lambda^2 with two dual vectors. The neutrino invariant pairs L in the dual with H and the singlet. Explicit tensors have 6,6,2,2 nonzero components respectively. All 4*12 generator identities on the tensors verified exactly. Coupling matrices, Higgs potential and VEV are free reference parameters; no observed masses or mixing predicted.

For the standard Higgs kinetic term with neutral VEV v/sqrt(2), the reference neutral gauge mass-squared matrix is v^2/4 [[g^2,-gg'],[-gg',g'^2]]. Eigenvalues 0 and (g^2+g'^2)v^2/4. Charged W mass squared g^2 v^2/4. The color group remains unbroken. This is the conventional Higgs mechanism for the selected field content, not a BQG dynamical vacuum derivation. No claim of confinement or running couplings.

## 5. HDA and the common reference cone

For a smooth positive spatial metric q, let E^i_a be the canonical Yang–Mills electric density and F^a_ij its curvature. The minimally coupled classical Hamiltonian density is g^2/(2 sqrt(det q)) q_ij E^i_a E^j_a + sqrt(det q)/(4 g^2) q^ik q^jl F^a_ij F^a_kl. Variation of magnetic term by A_j gives the derivative-lapse term -sqrt(det q)/g^2 F^{ij}_a partial_i N. In the antisymmetrized HH Poisson bracket all nonderivative lapse terms cancel. Therefore {H_YM[N],H_YM[M]}=D_cov[beta], beta^i=q^ij(N partial_j M-M partial_j N), D_cov[beta]=integral beta^i F^a_ij E^j_a. The ordinary spatial Lie-derivative generator differs from D_cov by the appropriate Gauss term, so equality to D holds modulo Gauss. There are 192 exact rational samples of this algebraic identity for general positive non-diagonal q. The original scalar HH proof is retained; we do not claim a complete canonical fermion constraint calculation, let alone a quantum chiral gauge regulator. The Weyl principal symbol p0 I-sigma.p has determinant p0^2-|p|^2 in the normalized orthonormal Lorentz frame. This is a shared characteristic cone in the chosen minimally coupled continuum reference, not a proof of physical cone universality from the production BQG dynamics.

The existing V17 optical implication remains valid for a conserved stress tensor T: if R_kk=8 pi G T_kk for the nine independent null directions of one common smooth metric, the null contractions determine R_ab-8 pi G T_ab up to a multiple of g_ab; Bianchi and conservation give Einstein+Lambda with sources. The source condition is not derived here from a microscopic gauge/fermion stress tensor.

## 6. Exact historical HDA scope (original archive text)

V9: "полная нелинейная квантовая HDA на физическом гильбертовом пространстве и вывод единственной динамики не установлены". It proves the DD Fock algebra and a nonlinear prequantum representation.

V21: "an exact constructive embedding extension ... not an unconditional proof of microscopic physical HDA". It proves normal variation and the complete geometric nonlinear algebra with the metric structure function; the conjugation W preserves it exactly. The W representation is not automatically equivalent to the original graph dynamics. 9061 tests passed again.

V27: "Theorem for an explicitly modified extension, not a proof of the original BQG Hamiltonian kernel or physical continuum HDA." The original verifier was repeated.

V28: "No physical equivalence of the V27 clock extension, no proof of a nonzero original regular kernel, and no unconditional physical HDA claimed."

V29: "NOT a full common physical kernel, not a physical proper-time identification, not off-shell continuum HDA." Exact internal clock construction and calibration are retained and the verifier was repeated. These quotes are included to preserve the scope of the genuine theorems and avoid extending an archive statement beyond its hypotheses. They are not an argument against graph-changing histories. No claim of world priority for known classical HDA or prequantization.

## 7. Exact execution results and open physical conditions

50 CAR identities; 100 Clifford identities; 625 gl(5) matrix-unit commutators; 10 code-embedding relations; 144 gauge and 144 adjoint commutators; 1728 anomaly tensor entries; 12 trace tests; 48 Yukawa identities; 192 exact YM HH tests. Original V6/V15 and all selected original verifiers pass in full self-test. See JSON for details. These checks establish an exact kinematical SM representation and a mathematically consistent reference set of interactions. They do not establish physical chiral continuum fermions, dynamical selection of the gauge group/generations/Higgs potential, values of masses or couplings, equivalence of all historical carriers or a quantum continuum HDA for the unchanged constraints. A genuine derivation would have to establish those relations on a common physical graph-changing domain rather than insert them as reference choices.
