"""Cholesky residual tests, first-layer prediction and numerical conditional response."""
import numpy as np,json
from fractions import Fraction as F
import math
k=F(179,10000)**2/3
z=np.load('K.npz');H=z['H'];active=z['m']>0
adj=lambda x:x.conj().T
norm=np.linalg.norm
def check(mode,low,high,assembly):
    K=np.load('extended_'+mode+'.npy')
    tests=[]
    for target,sg in [(low,1),(high,-1)]:
        M=sg*(K-float(target)*np.eye(len(K)))
        L=np.linalg.cholesky((M+adj(M))/2)
        err=norm(M-L@adj(L))
        assert norm(L)<math.sqrt(len(K)*float(high))+1
        # Conservative complex-product and residual budget including assembly.
        bound=F(64*(2864+2),2**53)*4*(2864*high+1000)+assembly
        assert F(float(err))*2+bound<F(1,10000) if mode=='raw' else F(float(err))*2+bound<1
        tests.append(dict(witness_norm=float(norm(L)),defect=float(err),budget=str(bound)))
    a=low-(F(1,10000) if mode=='raw' else 1)
    b=high+(F(1,10000) if mode=='raw' else 1)
    s=1-k/a
    delta=2*s/(1+s)
    S=np.eye(active.sum())-float(k)*np.linalg.inv(K)[active,:][:,active]
    h=H[active,:]
    D=np.eye(len(h))-h@adj(h)
    w=np.linalg.solve(D+S,h)
    y=(D-S)@w
    m=y+h
    assert norm(adj(h)@m)<1e-11 and norm(adj(y)@y-np.eye(171)-adj(m)@m)<1e-11
    sv=np.linalg.svd(m,compute_uv=False)
    print(mode,sv[[0,-1]],flush=True)
    return dict(mode=mode,spectral_bounds=[str(a),str(b)],checks=tests,delta_lower=str(delta),
        delta_display=float(delta),delta_rank_without_anchor=2126,
        prediction_mixing_numeric=[float(min(sv)),float(max(sv))],
        prediction_flux_numeric=[float(7/32*t*t/(1+t*t)) for t in [min(sv),max(sv)]])
out=[check('raw',F(29,100),F(274,100),F(1,100000)),
     check('weighted',F(45),F(716000),F(1,100))]
open('prediction.json','w').write(json.dumps(out,indent=2)+'\n')
