#!/usr/bin/env python3
"""Independent S4 sign-projector test of restored V42 E uniform correction.
Phase of the unpublished historical Xi convention is not assumed.
"""
import itertools as it, json
from pathlib import Path
import numpy as np
from reconstruct_open_E import E,V,N,basis,local,edge,square
D=Path(__file__).resolve().parent
with np.load(D/'open_E_columns.npz',allow_pickle=False) as f:
    cols={tuple(s):f['b'+str(i)] for i,s in enumerate(f['keys'])}
    total_cols=len(f['input_spins'])
assert total_cols==25
# Exactly three pairings of the four coordinate axes through the source.
pairs=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
blocks=[tuple(a+b for a,b in zip(square(*p),square(*q))) for p,q in pairs]
for s in blocks:
    assert basis(0,local(s,0)).shape[1]==2
    assert all(basis(v,local(s,v)).shape[1]==1 for v in V if v)

def pv(v,p):return sum(((v>>a)&1)<<p[a] for a in range(4))
def ps(s,p):
    t=[0]*32
    for j,(x,y) in enumerate(E):t[edge(pv(x,p),pv(y,p))]=s[j]
    return tuple(t)
def rep(p):
    R=np.zeros((6,6),complex)
    for i,s in enumerate(blocks):
        t=ps(s,p);j=blocks.index(t);L=np.eye(2,dtype=complex)
        for v in V:
            w=pv(v,p);old=local(s,v);new=local(t,w);B=basis(v,old)
            axes=[list(map(lambda x:pv(x,p),N[v])).index(x) for x in N[w]]
            a=B.reshape(*(x+1 for x in old),B.shape[1]).transpose(*axes,4).reshape(-1,B.shape[1])
            Z=basis(w,new).conj().T@a
            L=L@Z if v==0 else L*Z[0,0]
        R[2*j:2*j+2,2*i:2*i+2]=L
    return R
perms=list(it.permutations(range(4)));Rs={p:rep(p) for p in perms}
err=max(np.linalg.norm(a.conj().T@a-np.eye(6)) for a in Rs.values());assert err<1e-10
law=max(np.linalg.norm(Rs[p]@Rs[q]-Rs[tuple(p[q[i]] for i in range(4))]) for p,q in it.product(perms,repeat=2));assert law<1e-10
sign=lambda p:(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
P=sum(sign(p)*Rs[p] for p in perms)/24
assert np.linalg.norm(P@P-P)<1e-10 and np.linalg.matrix_rank(P,tol=1e-9)==1
x=np.concatenate([basis(0,local(s,0)).conj().T@cols[s][:,1:].sum(axis=1) for s in blocks])
rest=sum(np.linalg.norm(z[:,1:].sum(axis=1))**2 for s,z in cols.items() if s not in blocks)**.5
res=np.linalg.norm(P@x-x);assert rest<1e-10 and res<1e-10
r={'scope':'Independent reconstruction of E uniform square correction; archived KKV magnitude only; no new B amplitude or phase comparison', 'sign_projector_rank':1,'group_unitarity_defect':err,'group_law_defect':law,'E_uniform_norm':float(np.linalg.norm(x)),'off_target_output_norm':float(rest),'sign_projection_residual':float(res),'scaled_correction_norm':float(np.linalg.norm(x)*2/3*.47291187558574616),'historical_KKV_norm':.38465633861985987}
(D/'sign_channel_results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
