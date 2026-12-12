# BQG Reverse Core V21–V29: reverse reconstruction of mixed histories and all-order internal clocks

12 December 2026. This supplement uses the archived V18 amplitudes, the V21 deformation and multi-clock theorem, and the V29 internal-clock construction. It does not change production constraints, impose a global fixed graph, assert a preferred physical clock, or claim a proof of full original physical quantum HDA. The original V21 and V29 README texts are included unchanged. V17 original ZIP is still missing. This pass is a targeted proof and local regression, not a fresh execution of all V1–V29.

## 1. Exact reverse reconstruction and uniqueness

Let H_i be Hermitian microscopic generators on a finite common history carrier. Set X_i=-i H_i/hbar, X(tau)=sum_i tau_i X_i. A differentiable anti-Hermitian right connection C_i is assumed to obey the full radial law sum_i tau_i C_i(tau)=X(tau). This is the law of evolution by each constant linear combination along its own ray. It is stronger than the separate clock axes and equal-clock line tested in V21. Define its curvature residual

F_ij = partial_i C_j - partial_j C_i - [C_i,C_j].

The canonical completion W=exp(X) has C_i^can=(partial_i W) W^-1. The exact Duhamel formula gives C_i^can=int_0^1 exp(s X) X_i exp(-s X) ds. It obeys the radial law and F=0. Conversely, differentiating the radial law gives sum_i tau_i partial_j C_i = X_j-C_j. Contract F with tau and write E=sum_i tau_i partial_i. Then

(E+1) C_j - X_j - [X,C_j] = R_j, R_j=sum_i tau_i F_ij.

If F=0 and C is regular at the origin, this ODE uniquely determines the connection on every radial segment. Its homogeneous Taylor coefficients are (n+1) C_j^(n)=[X,C_j^(n-1)], C_j^(0)=X_j. Thus the V21 exponential completion is forced by the full radial law AND flatness, not by isolated axes or the graph support alone. This is an all-order inverse theorem, not a proof that the physical amplitudes have zero curvature.

Subtract the canonical solution. Along s*tau set Y(s)=s(C_j-C_j^can)(s*tau). The same exact differential equation is Y'(s)=[X(tau),Y(s)]+R_j(s*tau), Y(0)=0. Hence

C_j(tau)-C_j^can(tau) = int_0^1 exp((1-s) X(tau)) R_j(s*tau) exp(-(1-s) X(tau)) ds.

Since X is anti-Hermitian, conjugation is isometric in operator norm (also Frobenius norm in the finite test). Thus ||C_j-C_j^can|| <= int_0^1 ||R_j(s*tau)|| ds. The same argument applies on any compatible finite history carriers, independent of their graph topology. In an infinite setting one must justify the common domain and unitary propagator; no boundedness on the whole physical continuum is asserted here.

The unaltered V18 integer numerators and Gram matrix are used to reconstruct the local H_i. Modular verification checks 55 radial matrix coefficients and 60 Maurer–Cartan matrix coefficients through degree 4 (curvature through degree 3), with three selected actual generators, prime 1000003. The all-order proof is analytic, not a modular extrapolation. All ten pairs of the five original V18 local matrices have a nonzero mixed-word witness modulo the prime: the ordered product exp(t X_i)exp(s X_j) and the coherent exp(t X_i+s X_j) differ by [X_i,X_j]/2 at order ts. This is a local illustration of why mixed-history coefficients must be specified, not a global graph or HDA obstruction. Four numerical tests of the integral reconstruction use explicit nonflat radial perturbations made from the archived matrices; the maximum Frobenius discrepancy is below 2e-16. These perturbations are controls, not measured physical curvature.

## 2. Exact all-order internal-clock chart (upgrade of V29 first-order chart)

Let the bounded Hermitian internal clocks T_i and an anchor isometry J satisfy J* T_i J=0 and J* [T_i,H_j] J=i hbar delta_ij I. These are the V29 calibration assumptions. For every normalized anchor a in ran J, define t_i(tau)=<W(tau)a,T_i W(tau)a>, W=exp(-i sum tau_j H_j/hbar). Then t(0)=0 and Dt(0)=I exactly. This uses the full coherent exponential word flow rather than the V29 normalized first-order tangent. For h an upper bound on ||sum u_i H_i|| for ||u||=1, Duhamel differentiation of the exponential gives ||DW[u]||<=h||u||/hbar and ||D^2W[u,v]||<=h^2||u||||v||/hbar^2 (two ordered integration simplices). Differentiation of the expectation gives ||D^2 t||<=L=4 h^2 sqrt(sum ||T_i||^2)/hbar^2. On the ball ||tau||<=1/(2L), ||Dt-I||<=1/2; integrating along the straight segment gives

(1/2)||tau-sigma|| <= ||t(tau)-t(sigma)|| <= (3/2)||tau-sigma||.

The chart is injective on this ball and a smooth local diffeomorphism on its interior. These estimates are uniform over normalized anchor vectors, with fixed calibrated operators. Pulling back the canonical connection through the inverse tau(t) gives C^t_i=sum_j (partial tau_j/partial t_i) C_j; curvature transforms as a two-form, hence the canonical connection remains exactly flat in the internal clock coordinates. This is an all-order relational chart for the stipulated unitary flow, not a claim of physical proper time or of an on-shell CCR.

### Actual local archived test and exact certificate

Use all 140 states of the original V18 local matrix, five local H_i. Choose zero-based basis vector a=e_69 by maximizing the smallest tangent Gram eigenvalue among basis vectors; it is not a claimed physical vacuum. B_i=(I-aa*)H_i a. Direct rational reconstruction from the original numerator and Gram diagonal gives Gram B*B:

```
768   0    0    0    0
0     1008 0    144  0
0     0    768  0    0
0     144  0    1008 0
0     0    0    0    768
```

Its exact minimum eigenvalue is 768. Define L0=B(B*B)^-1, c=1/384. The orthogonal complement of span(a,B) has dimension 134, enough for an isometric Q:C^5->complement and an additional four orthogonal directions Z. Put L'=L0+Q(cI-(B*B)^-1)^(1/2); then L'*B=I, L'*L'=cI. Map the uniform direction of a 10-dimensional signed label space to a, its five odd pair directions to -i L'_i/sqrt(c), the four remaining even directions to Z. This is an exact isometry F. For diagonal M_i with values +/-alpha on label i and zero elsewhere, alpha=sqrt(5c)/2, T_i=F M_i F* commute and T_i a=-i L'_i/2. In hbar=1 units this gives <a,[T_i,H_j]a>=i delta_ij. This is V29's internal clock method applied to the original V18 local amplitudes, not an assertion that these two historical physical carriers are identified. No extra physical Hilbert factor is needed for this finite test.

The exact squared Frobenius sum of all five H_i is 391680, hence h^2<=391680. Since sqrt(c)<1/19, L<=2*5*391680/19. Therefore the radius r=19/7833600 is strictly positive and exactly certified. Numerical clock commutation, isometry, calibration and Newton inversion of the all-order flow are independently checked by clock.py. The exact radius is conservative; samples outside it are reported as numerical only.

## 3. Reverse HDA identity on a common family of moving cuts

The original V21 gives [delta_A,delta_B]=-delta_C for normal/tangent geometric deformations, C the appropriate nonlinear HDA bracket. Q_A=-i hbar delta_A then obeys [Q_A,Q_B]=i hbar Q_C. In its smooth embedding representation the structure function q is a multiplication function. For a differentiable vertical history connection B_A on the same domain define G_A=Q_A+B_A. Product differentiation gives the exact anomaly

[G_A,G_B]-i hbar G_C = [B_A,B_B]-i hbar(delta_A B_B-delta_B B_A+B_C).

This is one identity for all HH, DH and DD, not three independent fitting problems. When B_A=i hbar(delta_A W)W^-1 it vanishes identically, since G_A=W Q_A W^-1. This works on any common moving-cut family where the derivative and embeddings exist, and does not need a fixed graph. Under refinement maps I that intertwine both H_i and the clock operators and are constant with respect to the geometric labels, the finite W, C, and t formulas intertwine by the exponential power series and differentiation. Thus the exact statements are compatible with directed limits on the algebraic union IF the original refinement maps and operators intertwine. In the V21 geometric representation q is commuting; for a genuine operator-valued metric one must transport the structure operator itself and preserve its ordering/domain, not replace it by a chosen multiplication function.

This closes the algebraic reverse reconstruction under explicit hypotheses. It does not establish that the actual original arbitrary graph-changing microscopic history amplitudes obey this connection, nor that the independently obtained metric and spatial-deformation generator are their actual common-domain limits. The original V21/V29 explicitly distinguish these claims. The archived mixed words, initial clock calibration, positivity of local metric forms, and embedding HDA do not imply that missing identification. In particular it is not legitimate to set F=0 as a premise and announce it as a derivation from the original constraints. The problem is not a new fixed-topology no-go. The full physical quantum HDA remains unproved in the inspected originals.

## Reproduce

Python 3.10+, NumPy, SciPy. Run `OPENBLAS_NUM_THREADS=1 python verify.py` and `OPENBLAS_NUM_THREADS=1 python clock.py`. `micro_matrices.npz` is the byte-identical archived V18 matrix. No GitHub writes, no source model alterations. Results and logs included. This supplement is not a replacement for the previous Standard Model monolith.
