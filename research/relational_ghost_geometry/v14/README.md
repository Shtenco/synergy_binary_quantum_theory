# V14 — KKV regulator falsifier (2026-12-06)

## Scope
A complete finite one-node calculation on K5 with every link cut off at doubled spin 1. All 24 epsilon-ordered terms were evaluated using local V6 primitive transcription, magnetic source tensors, and complete target J=1/2 magnetic components. This is NOT the untruncated KKV operator or a physical kernel. The exact executed Python and full matrices are preserved as conversation artifacts (hashes in measured_summary.json); only measured summary and analytical report are presently archived here.

## Exact cutoff identity
For unitary auxiliary holonomy h and orthogonal cutoff P (acting also on the auxiliary identity), h_P=P h P, D=P-h_P h_P*=P h (1-P) h* P >=0. For X acting on the cutoff space, C_delta=X-h_P X h_P*, C_literal=h_P[h_P*,X], hence C_delta-C_literal=D X. Thus one may NOT use the untruncated delta identity at a hard cutoff without verifying D on every relevant intermediate state. C_delta retains the adjoint type of X, whereas C_literal need not when D and X do not commute. Final Hermitian completion does not repair this truncation defect.

## Results
[Measured summary](measured_summary.json). At one node, dimensions 140 Gauss, 752 source magnetic, 1796 charged per edge. Both orderings use all 24 terms. The holonomy product defect is 29.69848 in auxiliary Frobenius norm despite exact hit adjoint check. Literal CV agrees with direct primitive expansion to 1.87e-14; delta CV differs by 11.84467. Raw KKV norms 0.06821745 (delta) and 0.21437366 (literal), difference 0.24030587. After S=-i(L-L*)/2 and H=-2E/3-32S/9, the H matrices differ by 0.69071199. Their numerical single-node compressed kernels at singular threshold 1e-9 have dimensions 20 and 10; E alone 54. These are regulator-dependent numerical zeros, not common constraint solutions. No new physical gate promoted.

## Conservative path-safe bound
In each primitive Euclidean word, a triangle contributes at most one fundamental hit per edge; the separate out/back leg contributes at most two hits on a distinct edge. K=[V,E] has the same spin-hit bound. C_a(K) adds at most two hits on a, C_b(K) likewise on b, C_c(V) at most two on c. In each ordered KKV term a,b,c are distinct, so each individual edge receives at most 2+2+2=6 hits, including in the reversed adjoint word. Starting from maximum doubled input spin s_max, the wall s_max+6 is sufficient for every primitive route of this declared operator on fixed K5, provided there is no other intermediate pruning. This bound is sufficient, not minimal; does not bound H acting repeatedly or new graph-changing terms. For all-jhalf input use cutoff2>=7; for all-j2 input cutoff2>=10. Calculate open-output columns (not square compression to the input). Cross-check wall+1. Compare literal and delta on the actual intermediate support, not on the entire cutoff carrier. Independently validate charged route amplitudes and adjoint columns against production. Only then assemble joint E/L Gram for all node constraints and test geometric kernel and refinement.

## Noncommuting Pauli trace
For A=a0 I+a_i sigma_i, B=b0 I+b_i sigma_i, C=c0 I+c_i sigma_i, with operator-valued coefficients in fixed product order, Tr_aux(ABC)/2=a0 b0 c0+sum_i(a_i b_i c0+a_i b0 c_i+a0 b_i c_i)+i sum_ijk epsilon_ijk a_i b_j c_k. No commutation or cyclic trace of quantum operator coefficients assumed. Dropping vector channels is not generally legitimate.

## Status
V12/V13 gave finite Gauss and charged suboperator results. V14 demonstrates regulator failure, not full physical KKV. Full open-output Hermitian Lorentzian columns, joint kernel, metric/HDA, Einstein and independent infoton remain open.
