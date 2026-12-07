#!/usr/bin/env python3
"""All 24 targeted adjoint KKV terms, fixed Q4 V41 candidate."""
import itertools as it,json,time
from pathlib import Path
import numpy as np
import targeted_kkv as T
P,A,F=T.P,T.A,T.F
HERE=Path(__file__).resolve().parent

def run():
    start=time.monotonic();m=A.modes();g,l=T.seed_sign();X=A.trlift({T.zero:np.ones((1,1),complex)});Y=A.trlift(l)
    support=set()
    for u,v in it.combinations(P.NEIG[0],2):
        s=[0]*32
        for k in T.sqidx(u,v):s[k]=1
        support.add(tuple(s))
    CV={};CK={};rows=[];terms=[]
    for c in P.NEIG[0]:
        CV[c]=A.apply(lambda s:A.cv(s,m,c),Y)
        CK[c]=A.CK(X,m,c,support)
    for r in range(4):
        tri=tuple(c for i,c in enumerate(P.NEIG[0]) if i!=r)
        for a,b,c in it.permutations(tri):
            sig=(-1)**(r+sum(p>q for i,p in enumerate((a,b,c)) for q in (a,b,c)[i+1:]))
            CK2=A.CK(CK[a],m,b,set(CV[c]));val=A.inner(CV[c],CK2)
            z=A.untrace(A.apply(lambda s:A.cv(s,m,c),CK2,set(l)))
            direct=A.inner(l,z)
            row=dict(legs=[a,b,c],sign=sig,amplitude=[val.real,val.imag],signed=[sig*val.real,sig*val.imag],direct_error=abs(val-direct),second_norm=A.norm(CK2),second_blocks=len(CK2))
            rows.append(row);terms.append(sig*val);print(row,flush=True)
    L=sum(terms);H=-16j/9*L
    E=A.E({T.zero:np.ones((1,1),complex)},m)
    cvvac={c:A.norm(A.apply(lambda s:A.cv(s,m,c),X)) for c in P.NEIG[0]}
    result=dict(scope='All 24 targeted adjoint KKV terms on Q4 V41 fixed-graph candidate; full vacuum column conditional on exact support and S4 sign covariance; floating point.',terms=rows,adjoint_amplitude=[L.real,L.imag],H_amplitude=[H.real,H.imag],H_abs=abs(H),max_direct_error=max(r['direct_error'] for r in rows),signed_term_spread=max(abs(z-L/24) for z in terms),E_vac_norm=A.norm(E),CV_vac_norms=cvvac,CK_vac_norms={c:A.norm(x) for c,x in CK.items()},seconds=time.monotonic()-start)
    (HERE/'full_kkv_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='terms'},indent=2),flush=True)
if __name__=='__main__':run()
