# BQG V7: exact uniform-square tail and protected paired-ray solution

2026-12-11. Scope: the fixed Q4 V41/V42 square-spur candidate with unchanged V15 symmetric volume and coefficients. This result concerns two complementary uniform-square row families at one root; it does not establish the full weak H kernel, independent D, HDA, graph refinement, physical particles, or the Einstein limit.

## Exact reduction and asymptotics

Let n>=1 be the integer output spin; the input spins on the four square edges are n-1/2 or n+1/2, all other edges spin 1/2. Use the usual real pair-coupling bases with incoming epsilon. At nonroot vertices the spectator-pair Casimir is preserved; at the root the signed difference of the two passive spur contributions is odd under exchange of the two equal passive legs. Thus the two blocks are monomial, with row c xor 8 for column c. The active pair has coupled spin k<=2 on every required total-J=0 or J=1/2 space.

For equal active spins j, put M=2j+1. The matrix element of D_z=(J1-J2)_z is

    <k+1,p|D_z|k,p> = sqrt((M^2-(k+1)^2)*((k+1)^2-p^2)/((2k+1)*(2k+3))).

This is the standard SU(2) vector-operator recoupling formula: exchange parity excludes the same-k term, Wigner-Eckart fixes the p dependence, and D^2=4j(j+1)-K^2 fixes the reduced coefficient recursively from k=0 (phase fixed by the Condon-Shortley convention). Other magnetic components follow from the total-spin raising/lowering commutators. Use the V5 identity Q=[h,D_A dot D_B]/(8i). The normalized Q/M on each required space is an even analytic function of 1/M near zero. The charged (0,1/2) spectrum of (Q/M)^2 at infinity is 1/256 twice; the charged (1,1/2) spectrum is (69 +- 3sqrt(129))/512, each twice. Both are positive. Hence V/sqrt(M)=(Q^2/M^2)^(1/4) has an even analytic expansion. The finite Racah sums for the two active spin-half insertions cancel all growing factorials, leaving finite rational products and square roots, analytic in 1/n near zero. The spin-half edge normalization and incoming-epsilon signs are included.

Write X=((69-3sqrt(129))/512)^(1/4), Y=((69+3sqrt(129))/512)^(1/4),
A=(X+Y)/3+sqrt(129)(X-Y)/387-1/6,
B=(X+Y)/8-21sqrt(129)(X-Y)/344-1/16.
The exact first-order calculation in ray_asymptotic.py and certify_ray.py gives

    r_n(c)=1+alpha(c)/n+O(n^-2),
    alpha(c)=2B/A for c=0..7,
    alpha(c)=-1/2-2B/A for c=8..15.

The expansion is for the original frozen Euclidean transfer, not a fitted extrapolation. Exact interval arithmetic gives 1.756<alpha_g<1.757 and -2.257<alpha_s<-2.256. Eventually nonzero stable tails obey |x_n|=Theta(n^alpha_s); a tail terminating at a zero lower coefficient is also regular. Thus sum n^3|x_n|^2 converges. Nonzero growing tails do not have finite ordinary norm. This asymptotic statement does not assert that every arbitrary initial growing component reaches the tail without a zero link.

## Stable upper blocks at every n>=1

The exact root factorization separates the two input/output charged volume contributions from positive remote factors. For normalized charged volume in the spin-one intermediate use a I+b (Q/M)^2, where a,b are the secant interpolation coefficients of t^(1/4) on its two positive eigenvalues. For the spin-zero intermediate v=(1-z^2)^(1/4)/4, z=1/M. The two stable upper-root terms are strictly negative provided

    a+(81-249*z^2)*b/256-v > 0,
    4*(a-v)-b*(5/8-25*(1-z^2)/64) > 0.

The exact symbolic factorization is verified in certify_ray.py; the second estimate uses a remaining square-root ratio <=1. Both z_i=1/(2n+2) and z_o=1/(2n+1) lie in [0,1/3]. The two eigenvalues follow from the 2x2 even-k block with entries 25(1-z^2)/256, 11(1-4z^2)/64 and squared off-diagonal 50(1-z^2)(1-4z^2)/16384. The verifier covers z^2 in [0,1/9] by 512 closed rational intervals; square roots are enclosed by integer isqrt at dyadic precision 2^-80. Both sign bounds and the eigenvalue and gap bounds are strictly positive on the full continuous interval. Therefore all eight stable upper transfer entries are nonzero for every n>=1. The lower transition at n=1 uses the physical truncated k space (the extra k=2 coordinate in the small formula decouples at M=2). Direct V4 regressions for n=1,2,3,5 and both transitions agree below 6e-15 Frobenius norm. This is a cross-check, not the basis of the interval proof.

## Two complementary ray families: three regular anchored directions and spin-label protection

Use q1=(1,2), q2=(4,8) at root 0. Their edges are disjoint. The even permutation swapping the axis pairs preserves the frozen E0 formula (edge orientation preserved, oriented triple signs covariant, absolute volume invariant). The root Gauss coupling labels of complementary active pairs agree. Transport local real pair bases along this permutation. Choose k_root=1 and nonroot triple code indices {1,2,3,4,5,6} on each square. These are six of the eight stable channels, excluding the lower-boundary index c=8. The triple mask is parity-balanced (three even, three odd). The projector P on the seven-node union has rank 36. The V46 code W is the isometry of the three 96-word orientation orbits. The exact integer enumeration finds only 16 pairs of distinct words agreeing outside this union, all within the same logical orbit and differing precisely at the six nonroot nodes (mask 4382). In a real local basis each orientation eigenstate has equal squared coordinates. Diagonal weights on the union therefore have word-diagonal trace/128. For offdiagonal pairs a balanced nonroot triple contributes the alternating sum zero. Thus W* P W=(9/32)I exactly, independent of real basis phases. Set F_0=(32/9)PW, so W*F_0=I. Extend separately on each square by its diagonal stable transfer at all n>=1. Every selected even uniform-square row, including the zero-square lower boundary, vanishes. At m=0, remote Gauss singlets require passive k=0, root exchange requires input k=1; the only possible all-half column is c=8, excluded by P. A distinct square-only ray cannot reach a selected row of the other square: E changes only the edges of one elementary square, while the changed edges of the two complementary squares are disjoint; B preserves the square grade, hence is excluded on all these selected rows. All nonzero input sectors have the anchor grade. The selected rows are exact equations of the frozen candidate, not all equations. In each ray shell, the other balanced triple makes every six-flip offdiagonal term vanish even with arbitrary diagonal weights on the propagated square. Each occupied spin sector Gram is scalar. All spin-label projectors thus have scalar compression after common normalization. This is exact KL for the commutative algebra of spin-label measurements, not for arbitrary local errors. Moment 3 is finite for this constructed state. The all-half contribution alone supplies a strictly positive normalized absolute-volume expectation at every vertex, since all other volume contributions are nonnegative. No physical metric or uniform numerical volume lower bound is claimed.

This establishes rank-three anchored regular solutions of the two infinite uniform-square row families, not rank three for the full constraint intersection. Other rows at root 0, other roots, opposite-grade sectors, independent D and graph refinement are not controlled. The V5 closure-of-minimal-operator implication requires all full weak equations, so it cannot be applied to claim H F=0 here.

## Reproduce

Run `python certify_ray.py` in this directory with Python 3.10+, numpy, scipy, sympy. All symbolic assertions and exact interval checks must pass. v7_certificate.json and verification.log are provided. The original V4 reduced_ray.py and its two required dependency modules are included unchanged, with their original SHA256 values. The archived original binary V4 matrices are not included or needed by the new verifier. `reduced_ray.py`'s original standalone main, which expects the historical NPZ, is not the reproduction command. The new verifier calls its block function only.
