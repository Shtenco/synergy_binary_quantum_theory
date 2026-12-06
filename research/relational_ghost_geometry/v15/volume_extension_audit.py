#!/usr/bin/env python3
"""Compare original V123 to a symmetric charged extension. Diagnostic only."""
import itertools as it, functools as ft, json, math, sys
from pathlib import Path
import numpy as np
from scipy import sparse as sp
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE));import safe_kkv as A
F=A.F;P=F.P
@ft.lru_cache(None)
def Q(s,tri):
    m=[P.spin_mats_cached(k) for k in s];d=math.prod(k+1 for k in s);z=np.zeros((d,d),complex)
    for p in it.permutations(range(3)):
        mats=[np.eye(k+1) for k in s]
        for l,k in enumerate(tri):mats[k]=m[k][p[l]]
        t=mats[0]
        for x in mats[1:]:t=np.kron(t,x)
        z+=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*t
    return (z+z.conj().T)/2
@ft.lru_cache(None)
def V(s,kind):
    q=Q(s,(0,1,2)) if kind=='original' else sum((-1)**(r+1)*Q(s,tuple(i for i in range(4) if i!=r)) for r in range(4))/4
    ev,U=np.linalg.eigh(q);tau=1000*np.finfo(float).eps*len(ev)*max(1.,max(abs(ev)))
    return (U*np.where(abs(ev)>tau,np.sqrt(abs(ev)),0))@U.conj().T

def symapply(T,s,v):
    x=T
    for l,w in enumerate(P.NEIG[v]):
        if w<v:x=P.apply_axis_np(x,l,P.epsilon_j(s[l]).conj().T)
    x=(V(tuple(s),'symmetric')@x.ravel()).reshape(x.shape)
    for l,w in enumerate(P.NEIG[v]):
        if w<v:x=P.apply_axis_np(x,l,P.epsilon_j(s[l]))
    return x

def main():
    rows=[];err=0.;ve=0.
    for s in [(1,)*4,(2,)*4,(3,)*4,(0,1,1,2),(1,1,2,2),(0,0,1,1),(3,2,2,1)]:
        B=F.localbasis(0,s,'G').toarray();x=Q(s,(0,1,2));q=sum((-1)**(r+1)*Q(s,tuple(i for i in range(4) if i!=r)) for r in range(4))/4
        e=np.linalg.norm((x-q)@B);e2=np.linalg.norm((V(s,'original')-V(s,'symmetric'))@B);err=max(err,e);ve=max(ve,e2);rows.append({'spins2':s,'gauss_dim':B.shape[1],'signed_Q_difference_on_Gauss':float(e),'volume_difference_on_Gauss':float(e2)})
    assert max(err,ve)<1e-10
    # Full 32-dimensional input, free source and Gauss spectators.
    s=(1,)*10;m=A.modes();src=F.localbasis(0,(1,)*4,'G');emb=F.kron([src]+[sp.eye(2,format='csr')]*4).toarray();X=A.trlift({s:emb});orig={};ids={}
    for c in (1,2,3,4):
        ids[c]=A.identity(X,m,c);assert ids[c]<1e-10
        orig[c]=A.apply(lambda k:A.cv(k,m,c),X)
    save=P.apply_volume_tensor_oriented
    try:
        P.apply_volume_tensor_oriented=symapply
        F.mag_local.cache_clear();F.block_local.cache_clear();A.vv.cache_clear();A.volmat.cache_clear();A.cv.cache_clear()
        sy={c:A.apply(lambda k:A.cv(k,m,c),X) for c in (1,2,3,4)}
    finally:P.apply_volume_tensor_oriented=save
    legs=[{'edge':c,'hh_identity_error':ids[c],'original_CV_frobenius':A.norm(orig[c]),'symmetric_CV_frobenius':A.norm(sy[c]),'difference_frobenius':A.norm(A.lin(orig[c],sy[c],-1))} for c in (1,2,3,4)]
    assert legs[3]['original_CV_frobenius']<1e-10 and min(x['symmetric_CV_frobenius'] for x in legs)>1e-3
    charged=[]
    for j in (0,2):
        for k in range(4):
            s=tuple(j if l==k else 1 for l in range(4));B=F.localbasis(0,s,'half').toarray();charged.append({'spins2':s,'charge_half_dim':B.shape[1],'V_difference_on_charged_F':float(np.linalg.norm((V(s,'original')-V(s,'symmetric'))@B))})
    result={'scope':'Original vs alternative charged volume extension, not an approved operator change. Open CV on fixed all-jhalf K5 input, 32 columns, all four edges.','gauss_checks':rows,'max_Q_gauss_error':float(err),'max_V_gauss_error':float(ve),'legs':legs,'charged_checks':charged}
    (HERE/'volume_extension_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
