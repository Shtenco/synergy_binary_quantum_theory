#!/usr/bin/env python3
"""Exact integer matrix identities for spin-half exchange volume, no physical selection claim."""
import itertools as it
import json
from pathlib import Path
import numpy as np

def swap(n,a,b):
    P=np.zeros((2**n,2**n),dtype=np.int64)
    for x in range(2**n):
        y=x
        if ((x>>a)^(x>>b))&1:y^=(1<<a)|(1<<b)
        P[y,x]=1
    return P
def C(n,groups):
    Z=np.zeros((2**n,2**n),dtype=np.int64)
    for r in range(4):
        for a,b,c in it.product(*(groups[k] for k in range(4) if k!=r)):
            A,B=swap(n,a,b),swap(n,b,c)
            Z+=(-1)**(r+1)*(A@B-B@A)
    return Z
def run():
    n=4;I=np.eye(2**n,dtype=np.int64);Q=sum(swap(n,a,b) for a,b in it.combinations(range(n),2));Z=C(n,[[0],[1],[2],[3]])
    G12=(Q-2*I)@(Q-6*I)
    assert np.array_equal(G12@G12,12*G12)
    assert np.trace(G12)==24
    assert np.array_equal(Z@Z,-4*G12)
    assert np.array_equal(Z@G12,12*Z)
    assert np.trace(Z)==0
    n=5;I=np.eye(2**n,dtype=np.int64);Z=C(n,[[0,1],[2],[3],[4]]);Q4=4*sum(swap(n,a,b) for a,b in it.combinations(range(n),2))-5*I
    P384=(Q4-15*I)@(Q4-35*I)
    P768=P384@(I+swap(n,0,1));assert np.array_equal(P768@P768,768*P768)
    assert np.trace(P768)==768*6
    assert np.array_equal(Z@P768,P768@Z)
    A=-Z@Z
    assert np.count_nonzero(A@(A-75*I)@P768)==0
    assert np.trace(A@P768)==75*4*768
    assert np.trace(Z@P768)==0
    n=3;I=np.eye(2**n,dtype=np.int64);Z=C(n,[[],[0],[1],[2]]);Q4=4*sum(swap(n,a,b) for a,b in it.combinations(range(n),2))+3*I
    P12=15*I-Q4
    assert np.array_equal(P12@P12,12*P12)
    assert np.trace(P12)==4*12
    assert np.array_equal(-Z@Z@P12,3*P12)
    assert np.trace(Z@P12)==0
    I=np.eye(4,dtype=np.int64);X=np.zeros((4,4),np.int64);Y=np.zeros_like(X);Yt=np.zeros_like(X)
    for a,b in it.product(range(2),repeat=2):
        i=2*a+b;X[2*(a^1)+b,i]=1;Y[2*a+(b^1),i]=1;Yt[2*a+(b^1),i]=(-1)**a
    assert np.array_equal(X@Y,Y@X)
    assert np.array_equal(X@X,I) and np.array_equal(Yt@Yt,I)
    assert np.array_equal(X@Yt,-Yt@X)
    assert np.array_equal(X@Yt@X@Yt,-I)
    W=np.stack([M.ravel() for M in (I,X,Yt,X@Yt)])
    assert np.array_equal(W@W.T,4*np.eye(4,dtype=np.int64))
    return {'route_cocycle':{'untwisted_commutator':'I','twisted_commutator':'-I','twisted_algebra_dimension':4,'physical_selection':'not derived'},'scope':'Exact integer exchange identities on finite binary carriers, not physical dynamics','integer_checks_passed':19,'floating_point_used':False,'four_half':{'dimension':16,'gauss_rank':2,'T_squared':'(3/16) P_G','T_spectrum':{'-sqrt(3)/4':1,'0':14,'sqrt(3)/4':1}},'one_hit_spin_0':{'charge_J':'1/2','dimension':4,'T_spectrum':{'-sqrt(3)/16':2,'sqrt(3)/16':2}},'one_hit_spin_1':{'charge_J':'1/2','dimension':6,'T_spectrum':{'-5 sqrt(3)/16':2,'0':2,'5 sqrt(3)/16':2}}}
if __name__=='__main__':
    r=run();p=Path(__file__).with_name('exact_exchange_results.json');p.write_text(json.dumps(r,indent=2)+'\n');print(p.read_text())
