# Strongly nonuniform coupled fixed point: local numerical stability study

Date: 2026-11-30

## 1. Question

The global small-gain theorem from the previous note only certifies a weakly heterogeneous regime. It does not imply that strongly coupled states are unstable. This study asks a narrower question:

> Does the existing finite-cycle model exhibit a strongly nonuniform stationary metric whose full coupled one-step Jacobian is numerically locally stable?

The answer for the parameter instance below is yes, at floating-point numerical precision. This is evidence for a promising regime, not yet an analytic stability theorem.

## 2. Reproducible parameter instance

Use the same synchronous coupled update and all field-core parameters from \`coupled_metric_core.py\), with
\[
n=16,\quad q_0=0.01,\quad\chi=10,\quad\theta=0.05,
\]
and fixed forcing
\[
u_i=4\sin(2\pi i/16).
\]
The metric update is still the unique minimizer of the same strictly convex \(\tau=0\) variational functional. No equations were changed to obtain this result.

The fixed-point iteration from the standard initial state converges to a stationary state. The measured metric contrast is
\[
\boxed{\ell_{\max}/\ell_{\min}\approx27.92897.}
\]
This is strongly nonuniform compared with the earlier certified example, whose contrast was close to one.

For this parameter choice, the global small-gain condition is not satisfied:
\[
60\chi/q_0=60000,
\]
far above the certified field margin \(1-q\approx0.107\). Therefore the previous global Banach theorem does not apply.

## 3. Local Jacobian calculation

The normalized length vector lies on the open simplex. To compute a Jacobian without introducing a spurious normalization direction, use \(n-1\) log-ratio coordinates
\[
z_i=\log(\ell_i/\ell_n),\quad i=1,\ldots,n-1,
\]
with inverse softmax
\[
\ell_i=\frac{e^{z_i}}{1+\sum_{j<n}e^{z_j}},
\quad
\ell_n=\frac{1}{1+\sum_{j<n}e^{z_j}}.
\]
The complete state coordinates are
\[
y=(\psi,I,g,z)\in\mathbb R^{4n-1}.
\]
The numerical Jacobian is obtained by centered finite differences of the complete one-step map in these coordinates.

For \(n=16\), the largest computed eigenvalue modulus is
\[
\boxed{\rho_{\rm num}(DF(y^*))\approx0.89285715<1.}
\]
The next largest moduli in the same calculation are approximately 0.8036, 0.8019, and 0.8003. The leading value is consistent with the slow metric-field relaxation mode in the model.

The finite-difference calculation is repeated at multiple step sizes in the accompanying script. The script also checks the fixed-point residual and convergence from several independent initial conditions.

## 4. Interpretation

The experiment supports the following limited statement:

- The present model can select a strongly nonuniform metric.
- For this forcing and parameter instance, several initial conditions numerically converge to the same stationary state.
- The full finite-dimensional Jacobian at that state has numerically estimated spectral radius below one.

It does **not** establish:
- global convergence for these parameters;
- uniqueness of the fixed point outside the tested trajectories;
- a rigorous local stability theorem;
- robustness under arbitrary forcing perturbations;
- a continuum limit with internally selected geometry;
- emergent topology or a physical spacetime metric.

A numerical spectral radius below one is not a proof. A rigorous local result would require an analytic derivative formula and a certified bound on the spectrum or a positive-definite discrete Lyapunov matrix satisfying
\[
J^\top HJ-H\prec0.
\]
For a computer-assisted proof, all rounding and finite-difference errors would need interval enclosure; the current finite-difference result is exploratory only.

## 5. Next proof obligation

The immediate next task is to derive the exact Fréchet derivative of the optimizer \(M(\psi)\) from the differentiated KKT system, combine it with derivatives of the two metric resolvents, and construct a block Lyapunov certificate at the computed fixed point. This is the shortest route from the current numerical discovery to a theorem.

