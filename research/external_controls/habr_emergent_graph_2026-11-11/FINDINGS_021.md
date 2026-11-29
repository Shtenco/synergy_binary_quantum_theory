# Findings 021 — source-level audit of the public TSCO implementations

## Frozen source identity

The audit inspected the public repository `homoastricus/emergent_graph_theory`, branch `main`:
- `draft/tsco.py`, blob `9758ff5949e127ada8b1a951e8fd41e15f00bdda`, 539 lines.
- `draft/tsco_6.py`, blob `c78ebdf44de60e7827be8bff81b54cdee6465a5b`, 542 lines.
- `draft/fixed_point.py`, blob `c1a56c89baa019592129dd2958e191b699631a50`, 194 lines.
- `draft/fixed_point_2.py`, blob `0d163d5c075cd32b59ba471f5cbd238fd35ef0c0`, 919 lines.
- `draft/find_fixed_points.py`, blob `223a97d29f935a200fa14cce67bafc4729701c8d`, 484 lines.

These are source facts, not claims about any private or later revision.

## 1. The simulator is not an implementation of the article's stated spinor TSCO

The simulator evolves a real array `psi[t,node]`, not a two-component complex spinor at each vertex. It constructs a Watts–Strogatz graph with NetworkX, a shortest-path kernel, a hand-selected cubic nonlinearity, a damping coefficient, and a separate scalar metric field. It does not implement the article's declared `S_uv in SL(2,C)` edge spinor transport, nor the displayed decomposition into the stated local, nonlocal, and variational/meta operators.

Consequently, successful execution of this simulator cannot validate the article's spinor TSCO theorem, its SL(2,C) covariance, or its claimed unitary evolution.

## 2. The inner iteration is an affine scalar contraction only in a narrow conditional sense

At a fixed outer time index, all history terms in the source code are computed from already stored `self.psi[tau_idx]` values. They are constant during the inner loop. Let their sum plus the initial field be `a`, let `c=lambda_coupling*g*dt` componentwise, and let damping be d=0.1. The inner update is

    x_(k+1) = (1-d)x_k + d(a + c*x_k)
            = q*x_k + d*a,
    q = 1-d+d*c.

For scalar constant c, this map has a unique fixed point iff q != 1, and converges iff |q|<1. This is an elementary affine iteration result, not a proof of the article's TSCO uniqueness. For the nominal values lambda_coupling=0.05, dt=0.005, g≈1, q≈0.900025, so after 15 iterations the remaining error ratio is approximately q^15≈0.2059. A 15-step cap does not certify convergence to 1e-6. The stopping condition can pass for an initial guess already close to the update even when the fixed-point residual is not independently bounded.

The vector-valued case needs a matrix norm/spectral-radius bound for the actual diagonal coupling and damping; checking a scalar nominal value is not enough.

## 3. The post-iteration tanh changes the solution

After the inner loop, the code returns `tanh(|x|)/|x| * x`. Unless the fixed point happens to lie at zero or satisfies a special equation, this post-map does not preserve the fixed point of the affine inner iteration. Thus even exact convergence of the inner loop would not imply that the returned value solves that inner fixed-point equation. The output clipping is a heuristic stabilization, not a theorem-preserving projection onto a stated invariant set.

## 4. The time grid and quadrature are inconsistent

The code defines `time=np.linspace(0,time_steps*dt,time_steps)`. Its actual spacing is `time_steps*dt/(time_steps-1)`, which is not `dt`. The history sum then multiplies every sample by `dt`. This is a systematic quadrature scale error by factor `time_steps/(time_steps-1)` for a simple rectangular sum; endpoint conventions and the intended quadrature rule must be specified before calling it an integral.

The kernel uses `exp(-abs(t_current-tau)/2)`; it is symmetric in time difference rather than explicitly causal, although the loop only sums prior indices. The code must state whether the intended memory is retarded and derive the discretization accordingly.

## 5. The graph ensemble and reported parameters do not match the article's ensemble

The code calls `watts_strogatz_graph(N,K,p)`; the article's stated distance-dependent shortcut law and scaling `p=1/(K N^(1/3))` are not implemented by that generator. The main executable uses parameters different from the constructor defaults (including K=8 in the displayed run), while the article's numerical claims use K=6. The graph ensemble therefore cannot reproduce the article's asymptotic claims merely because both are described as small-world graphs.

The kernel is based on shortest-path distance on the already-generated graph and normalized row-wise. This is a new model choice, not the article's inverse-square shortcut law.

## 6. The metric and physical observables are heuristic diagnostics

- The scalar field `g` is initialized by solving a chosen elliptic linear system and clipped to [0.7,1.3].
- The metric update is another hand-selected reaction/diffusion step, then clipped to [0.5,2.0].
- Effective dimension is estimated by a log-log regression over a small selected radius window and a small random set of centers; the accepted slope is itself clipped by a hard filter.
- The reported inverse fine-structure constant is computed from a hand-written function of the mean degree; it is not derived from the simulated dynamics or an independently measured observable.
- The Planck-scale output is a clipped average of a formula with a hard-coded `lambda_eff=3`.

These outputs are diagnostics of the selected numerical recipe. They are not proofs of emergent geometry or predictions from a derived action.

## 7. The fixed-point search scripts do not establish a fixed point or uniqueness

`draft/find_fixed_points.py` searches generated algebraic expressions for numerical proximity to a library of mathematical constants, then optimizes selected input parameters. It is a formula-mining/curve-fitting procedure, not a fixed-point theorem. Two particularly decisive defects:
- `extract_equation` returns a generic objective identically equal to zero for unrecognized formula strings, so a numerical optimizer can report zero objective without solving a meaningful equation.
- Several extracted equations hard-code K=8 even though the class accepts `base_K`; this disconnects the optimization from the supplied model parameter.

The scripts also vary the formula set and select matches after looking at the target constants. Their apparent stability cannot be interpreted as independent physical evidence without a preregistered search space, null model, multiplicity correction, and held-out targets.

`fixed_point.py` and `fixed_point_2.py` evaluate hand-selected identities near a chosen `ln N`; they do not define or analyze the operator fixed point `Psi=T(Psi)`.

## 8. Corrective actions required before using these files as evidence

1. Keep these public scripts frozen as historical reference; do not silently edit upstream author files.
2. Replace the inner-loop claim with a residual-controlled solver and report `||T(x)-x||`, iteration count, and certified contraction bound.
3. Remove post-solve tanh clipping, or incorporate it into a newly stated operator and prove its properties.
4. Define the time grid with an explicit `dt`-consistent endpoint convention and a specified quadrature rule.
5. Implement the article's actual graph ensemble and spinor edge transport if that is the intended model; otherwise relabel the code as a distinct phenomenological simulator.
6. Derive metric and coupling equations from an explicit action; do not call hand-selected clipped updates Einstein equations.
7. Remove the generic zero-objective fallback and hard-coded K values from formula search; treat that tool only as exploratory symbolic regression.
8. Keep all fitted identities out of validation data and report the complete search multiplicity.

## Verdict

- Public `tsco.py` / `tsco_6.py` implement a heuristic real-scalar simulation, not the article's stated spinor TSCO: **CONFIRMED**.
- The 15-step damped inner loop is guaranteed to converge to its affine fixed point: **ONLY IF** a verified norm/spectral bound holds; 15 iterations alone do not certify tolerance.
- The post-tanh output remains the inner-loop fixed point: **FALSE IN GENERAL**.
- The time grid uses the declared dt as its exact spacing: **FALSE**.
- The formula-search scripts prove uniqueness/physicality: **FALSE**.
- The repaired proximal theorem in FINDINGS_020 is a separate rigorous model; equivalence to the public code and article remains **NOT ESTABLISHED**.
