#!/usr/bin/env python3
"""V30 two known full H columns and finite-output norm/residual dual bounds."""
import json,math,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
p=ROOT/'bqg_v26/joint_even_maps.npz';q=ROOT/'bqg_v27/B_triangle_open.npz';f=HERE/'finite_output_test.npz'
with np.load(p) as z:
    A=z['A'];b=z['Bvac'];x=z['solution'];c=np.linalg.norm(x);T=x/c;v=A@T
with np.load(q) as z:
    ks=z['keys'];assert all(sum(k)%2 for k in ks)
    d2=5*sum(float(np.vdot(z[f'b{i}'],z[f'b{i}']).real) for i in range(len(ks)))
M=np.array([[np.vdot(b,b),-np.vdot(b,v)],[-np.vdot(v,b),np.vdot(v,v)+d2]])
e,U=np.linalg.eigh(M);t=np.array([1,c])/math.sqrt(1+c*c)
assert e[0]>0
with np.load(f) as z:F=z['C'].conj().T;y=z['y']
U2,s,Vh=np.linalg.svd(F,full_matrices=False);assert s[-1]>1e-8;a=U2.conj().T@y;optimal=np.linalg.norm(a/s)
rows=[]
for R in [0.,.5,.7565258146180309,1.,c,1.6,1.7,optimal,2.]:
    if R==0:xx=np.zeros_like(a);lam=None
    elif R>=optimal:xx=a/s;lam=0.
    else:
        lam=brentq(lambda l:np.linalg.norm(s*a/(s*s+l))-R,0,1000,xtol=1e-15);xx=s*a/(s*s+lam)
    w=U2@(a-s*xx);res=np.linalg.norm(w);bound=max(0.,(abs(np.vdot(w,y))-R*np.linalg.norm(F.conj().T@w))/res) if res>1e-10 else 0.
    rows.append(dict(radius=float(R),residual=float(res),dual_lower=float(bound),joint_lower=float(math.sqrt(5)*bound),lambda_=lam,actual_norm=float(np.linalg.norm(xx))))
    assert abs(res-bound)<1e-9
# An exhaustive finite set of output rows gives a bound for any input of bounded norm,
# not merely the previously selected 2503-state carrier. With invariant source,
# group averaging reduces norm and residual, and all five node residuals are equal.
r=dict(scope='Fixed K5 symmetric candidate, full H only on vacuum and normalized V26 triangle direction, finite-output norm bounds for second correction. Conditional on archived amplitudes and signed covariance. No interval certificate.',first_correction_norm=float(c),joint_compensation_error=float(np.linalg.norm(A@x-b)),master=[[ [float(z.real),float(z.imag)] for z in row] for row in M],master_eigenvalues=e.tolist(),master_min_residual=float(math.sqrt(e[0])),min_state_coefficients=[[float(z.real),float(z.imag)] for z in U[:,0]],first_continuation_residual=float(math.sqrt(np.vdot(t,M@t).real)),B_triangle_joint_norm=float(math.sqrt(d2)),finite_output_rows=len(y),minimum_exact_norm=float(optimal),norm_residual_tradeoff=rows,source_sha256={str(t.relative_to(ROOT)):hashlib.sha256(t.read_bytes()).hexdigest() for t in (p,q,f)})
(HERE/'master_and_norm_results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
