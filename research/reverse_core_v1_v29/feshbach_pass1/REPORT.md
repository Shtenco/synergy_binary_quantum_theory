# OMEGA I — exact Feshbach diagnostics on V1–V29 archives

Baseline 20d42c4996ab045b7c0e6f48238c27244b6b6577. 14 December 2026. V6, V15 and V18 are distinct finite reference carriers, not identified with the full physical Lorentzian graph-changing domain. No new physical coefficients or PDG/GW fitting.

## V6

33/33 input manifest records. P is the 3D corrected code in the positive D metric on 140D. H_v=iG_v, original G_v D-skew. PHP=0 and both other code vectors are killed by every H_v, so all exact self-energies of any real lapse are supported on the first projector, at all z in the Q resolvent set. A real 137D D-skew Q block is singular. Coupled skew-Lanczos dimensions: five individual nodes 7 each; alternating lapse 11; uniform at least 25 (not closed in the bounded run). 18 exact direct rational Schur evaluations. Individual node scalar self-energy:
```
(115964116992*z^5-90360330538262200320*z^3+4874410930123308270826291200*z)/
(189*z^6-156498177280*z^4+12538164849027907584*z^2-5866090036175952674816)
```
Exact coupled Q spectral lower bounds 1118947/51731 and 1132/33457 for individual and alternating lapses. Zero-pole weights 27787327/23089828593727 and 203/239144208957643. These are not particle masses.

## V15

14/14 input manifest records. Exact original 64D hard-core three-rail two-site network with lambda=3/5. Individually conserved charges give 27 blocks. For n singly occupied and d doubly occupied rails, Walsh-bonding coordinates give diagonal n+4d+2j+lambda[d(d+n)+n(n-1)/4], pair flips -lambda/2. P is the all-bonding state in each fixed charge block; QHQ >= n+4d+2+lambda*d(d+n) and PHP strictly below this for all 19 nontrivial blocks. 27 exact block identities, 57 direct rational Schur checks and 19 pole norm/residue bounds. No one global IR band asserted.
For distinct singly occupied rails E0=0, E1=1, E2=(43-sqrt(409))/10, E3=(28-sqrt(79))/5. C2=0.2776251583843316. C3=E3-3E2+3E1-E0=(-43+3sqrt(409)-2sqrt(79))/10, strictly between -5259/500000 and -10513/1000000 by rational square comparisons. P residues 1/2+10/sqrt(409), 1/2+17/(4sqrt(79)). This is an induced three-body energy, not a fitted parameter. Effective operator on the 27 chosen states is diagonal by the exact rail charges.

## V18

19/19 input manifest records. The original 140D SO(5) K5 Gauss diagnostic has rational scaled A_v=D^{-1}(raw_v+raw_v^T) similar to H_v/(2sqrt(2)). P is archive's fully active 32D sector, not a proved IR projector. Q is 108D. All five PHP vanish. Q A_v Q nullity 64, rank B_v=Q A_v P=21, and (Q A_v Q) B_v=0 exactly. Consequently F_v(z)=M_v/z, M_v=P A_v Q A_v P. Ten nonzero commutators, e.g. [M_0,M_1]_(0,1)=-1458. At z=355 (above row-sum bound 354), six full resolvent identities checked exactly, [F_0,F_1]_(0,1)=-1458/126025. Lie-word modular lower ranks 5,15,55,205; 205x205 minors at prime 1009 have determinants 936 and 774 for M and F(355). Lower bounds only, not total dimension or exclusion of a physical subalgebra. These effective matrices do not by themselves generate precisely spin(10).

Uniform A=sum A_v: Q nullity 20, coupling to zero modes rank 15. K is D_Q-orthogonal projector onto Q kernel. S=(QAQ+K)^(-1)-K, with S QAQ=QAQ S=I-K and SK=KS=0. Exact ||S||_infty=185/36 gives |lambda_nonzero|>=36/185. Keep all 20 zero modes in extended P of dimension 52; remove only 88 nonzero modes. F(z)=C K B/z+F_reg(z), with rank of residue 15. F_reg(0)=-C S B=0; F_reg'(0)=-C S^2 B has rank 30, negative semidefinite by the weighted Gram identity. Regular expansion converges for |z|<36/185. Extended P effective matrix at zero has rank 30; full A rank 118, kernel 22. This is one finite uniform sum, not the joint kernel and not a physical IR identification.

## Free V15 axial scale step

L(t)=4 sin^2(t/2), t=ak. Decimating odd sites of the squared free axial symbol gives s(z,q)=z-2-(2+2cos(q))/(z-2). (z-2)s=2-2cos(q)-(4z-z^2); on the dispersion branch q=2t, z_coarse=4z-z^2. At z=0 the decimated spatial Laplacian is half the coarse Laplacian. This is not an interacting Wilson RG. Absolute a remains undetermined by a dimensionless symbol without physical length normalization.

The 3D free speed magnitude obeys |v|²/c²=1-sum sin^4(ak_i/2)/sum sin²(ak_i/2). For 0<a|k|<=pi the axial case bounds the norm deficit from above: |v|/c>=cos(a|k|/2). This does not derive directional propagation times, photon dispersion or physical Lorentz invariance.

## Provenance and limits

Exact computations performed locally on the recovered original collection, SHA256 3c8a1d28792aa4ccbc1ab1a2c3045f786512ebc1e30ee26e626522b0ff22e434. The complete local reproducibility package is BQG_OMEGA_PASS_I_FESHBACH.zip, including 5 scripts, 5 full result ledgers and original V6/V15/V18 inner archives. LOCAL_SHA256SUMS records its constituent hashes; it is not a claim that those binary and full result files were uploaded to GitHub. The included three V18 scripts are independently reproducible with the original V18 archive inside a ZIP collection. Next: common physical V19–V29 carrier, spectral partition preserving zero modes, physical gauge intertwiner, scale identification. No new Lean verification in this pass; the existing 187 declarations remain verified at the prior CI commit. No absolute masses, interacting RG, physical gauge dynamics or HDA claimed.
