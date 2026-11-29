# Findings 031 — exact finite-dimensional memory compression and the true TSCO outer map

Date: 2026-11-30  
External source: `homoastricus/emergent_graph_theory@cef073201bb087d02f292243a9fe8400dc6d6e57`  
Files: `draft/tsco.py`, `draft/tsco_6.py`

## Executive result

The temporal memory kernel in the public TSCO code is a single exponential:
\[
e^{-|t-\tau|/2},\qquad \tau<t.
\]
On the uniform time grid used by the code, the entire history sum can therefore be represented exactly by one N-dimensional memory vector. The apparent full-history dependence is reducible to a 2N-dimensional augmented state (previous field plus memory vector), with fixed parameters \(\psi_0,g,P\).

This gives an explicit outer recurrence. It also exposes the role of the 15-step inner solver: the exact fixed-point solve would remove dependence on the previous field, but the actual finite-iteration code retains a calculable dependence through \(A^{15}\).

The code's stopping test \(\|x_{m+1}-x_m\|<10^{-6}\) is not a 10^{-6} fixed-point error guarantee. With the source contraction bound it guarantees at best approximately \(9.01\times10^{-6}\) absolute error in the same norm, provided the contraction estimate applies. The fixed 15-step cap, absent an early stop, permits about 20.6% of the initial error to remain.

## 1. Compressing the temporal memory exactly

Let
\[
G(\psi)=P\psi+F(\psi),
\]
where P is the row-normalized spatial kernel and F is the componentwise cubic/clipped function in the source.

The history term at outer index t is
\[
I_t=\Delta t\sum_{\tau=0}^{t-1}
e^{-(t_t-t_\tau)/2}G(\psi_\tau).
\]
The source time grid is uniform with actual spacing
\[
h=\frac{T\Delta t}{T-1},
\]
even though its quadrature multiplier remains the declared \(\Delta t\). Define
\[
r=e^{-h/2}.
\]
Then
\[
I_t=\Delta t\sum_{\tau=0}^{t-1}r^{t-\tau}G(\psi_\tau).
\]
Set \(I_0=0\). Directly separating the last term gives the exact recursion
\[
\boxed{I_{t+1}=rI_t+\Delta t\,rG(\psi_t).}
\]
No approximation or truncation of the history is involved. This is an exact state-space realization of the exponential memory kernel.

Therefore the source does not require storage/re-evaluation of the entire past to compute this particular memory term. It can be implemented with one N-vector I_t, reducing per-step history evaluation from a growing O(tN²) spatial multiplication workload to one O(N²) application of P (or less if P is sparse/structured), plus O(N) memory update.

## 2. Exact fixed-point form of the inner solver

At outer step t, define
\[
b_t=\psi_0+\alpha_{time}I_t,
\qquad G_g=\operatorname{diag}(g_i).
\]
The inner loop before the final tanh limiter is
\[
x_{m+1}=A x_m+d b_t,
\qquad
A=(1-d)I+d\lambda_{coupling}\Delta t G_g,
\]
with \(d=0.1\), \(x_0=\psi_{t-1}\).

When \(I-A\) is invertible, its exact fixed point is
\[
x_t^*=(I-\lambda_{coupling}\Delta t G_g)^{-1}b_t.
\]
The finite-m iteration has the exact closed form
\[
\boxed{x_m=x_t^*+A^m(x_0-x_t^*).}
\]
Thus for the code's maximum m=15, the pre-limiter output still depends on the previous field through A^{15}. This dependence disappears only in the infinite-iteration limit (or if x_0 already equals x_t^*).

The actual outer update after m inner iterations is
\[
\psi_t=\tanh(x_m)
\]
componentwise, because the source's real soft limiter \(x\tanh|x|/|x|\) equals \(\tanh x\), including the continuous value at x=0.

## 3. The complete 2N-dimensional augmented recurrence

Combine the memory recursion and the inner solver. For a fixed number m of inner iterations (m=15 if the cap is reached), define
\[
\begin{aligned}
x_t^*&=(I-\lambda\Delta t G_g)^{-1}
       (\psi_0+\alpha I_t),\\
x_t&=x_t^*+A^m(\psi_{t-1}-x_t^*),\\
\psi_t&=\tanh(x_t),\\
I_{t+1}&=rI_t+\Delta t\,rG(\psi_t).
\end{aligned}
\]
Hence
\[
(\psi_{t-1},I_t)\longmapsto(\psi_t,I_{t+1})
\]
is a closed 2N-dimensional nonlinear autonomous map for fixed source parameters and uniform h. The initial vector \(\psi_0\) enters as a fixed parameter, not as a growing memory list.

If the loop exits early based on its data-dependent stopping test, m becomes state-dependent; the map is then piecewise-defined by the stopping rule. It remains representable using the same 2N state, but its smooth Jacobian changes across stopping regions.

This is a major simplification: the public TSCO implementation can be analyzed as a finite-dimensional nonlinear state-space system, without retaining an ever-growing history buffer.

## 4. What the stopping threshold actually guarantees

For a contraction with factor q<1, the Banach a posteriori estimate is
\[
\|x_m-x^*\|\le
\frac{q}{1-q}\|x_m-x_{m-1}\|.
\]
The source breaks when the last step is below \(\varepsilon=10^{-6}\). With
\[
q_{max}=0.9000325,
\]
the multiplicative factor is
\[
\frac{q_{max}}{1-q_{max}}\approx9.00325.
\]
Thus the stopping test implies only
\[
\|x_m-x^*\|\lesssim9.01\times10^{-6},
\]
not \(10^{-6}\). The componentwise tanh is 1-Lipschitz, so this pre-limiter bound also bounds the difference between the returned state and \(\tanh(x^*)\).

If the loop simply reaches its 15-iteration cap, the exact error is
\[
x_{15}-x^*=A^{15}(x_0-x^*),
\]
with worst-case relative factor \(q_{max}^{15}\approx0.2060\). No fixed-point tolerance is then certified.

## 5. Jacobian structure and the next stability calculation

Away from stopping-rule boundaries, and for fixed m, define
\[
B=(I-\lambda\Delta t G_g)^{-1},
\qquad
C=A^m.
\]
Then
\[
x_t=(I-C)B(\psi_0+\alpha I_t)+C\psi_{t-1}.
\]
Let
\[
D_t=\operatorname{diag}(\operatorname{sech}^2(x_t)).
\]
The differential of the field update is
\[
d\psi_t=D_t\left(C\,d\psi_{t-1}
+\alpha(I-C)B\,dI_t\right).
\]
For the memory update,
\[
dI_{t+1}=r\,dI_t+\Delta t\,r\,DG(\psi_t)d\psi_t,
\]
where
\[
DG(\psi)=P+\operatorname{diag}(F'(\psi_i))
\]
wherever F is differentiable. The implemented F is also discontinuous at zero; therefore this Jacobian is only a local formula on regions separated from zero and the clipping thresholds.

Therefore the augmented Jacobian is the explicit block matrix
\[
J_t=
\begin{pmatrix}
D_tC & \alpha D_t(I-C)B\\
\Delta t\,r\,DG(\psi_t)D_tC &
rI+\Delta t\,r\,\alpha DG(\psi_t)D_t(I-C)B
\end{pmatrix}.
\]
This is the exact local linearization for a fixed inner-iteration count, away from nonsmooth clipping boundaries.

A stability theorem now has a precise target: bound the spectral radius or an induced norm of J_t uniformly over the invariant state region. The fact that the inner solver contracts does not itself prove that this 2N-dimensional outer map contracts.

## 6. Verdict

**Established from the public code:**
- the exponential temporal memory is exactly compressible into one N-vector;
- the full outer state can be represented in dimension 2N;
- the inner loop has a closed-form affine solution and exact finite-m error;
- the tanh limiter is componentwise and 1-Lipschitz;
- the stopping threshold is not itself the fixed-point error tolerance;
- the complete outer-map Jacobian has the displayed 2×2 block structure away from clipping/stopping boundaries.

**Not yet established:**
- a global invariant bounded set for the 2N map;
- a uniform contraction or Lyapunov function for the outer map;
- norm/current conservation;
- equivalence to the article's spinor unitary dynamics;
- a unique physical fixed point of the raw article TSCO.

**Next gate:** use the explicit block Jacobian to compute rigorous parameter-dependent stability bounds, first for the exact-inner-solve map and then for the actual 15-step map. Keep the theorem scoped to this real-valued public implementation.


## 7. A subtle discontinuity in the implemented cubic term

The source defines
\[
F(x)=\beta\,\operatorname{clip}(|x|,10^{-8},10)\operatorname{sign}(x)
-\gamma\left(\operatorname{clip}(|x|,10^{-8},10)\operatorname{sign}(x)\right)^3.
\]
At x=0, NumPy's sign returns zero, so F(0)=0. But for x→0⁺,
\[
\lim_{x\to0^+}F(x)=\beta\,10^{-8}-\gamma\,10^{-24},
\]
and for x→0⁻ the limit is its negative. With the source default \(\beta=0.9\), the one-sided limits are approximately ±9×10⁻⁹, not zero. Thus F is discontinuous at zero (although the jump is numerically small).

Consequences:
- the outer augmented map is not globally continuous as written;
- the Jacobian in §5 is valid only away from zero and clipping boundaries;
- a global Banach fixed-point theorem cannot be applied to this exact outer map without repairing or otherwise handling the discontinuity;
- replacing the lower clipping bound by a smooth odd regularization, or using \(F(x)=\beta x-\gamma x^3\) with a separately justified saturation, would change the model and must be documented as a repair rather than silently assumed.

The inner affine solver remains a contraction because F is frozen in its history term during that inner loop. This discontinuity concerns the outer dependence on past states.
