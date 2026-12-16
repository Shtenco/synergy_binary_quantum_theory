"""Exact arithmetic for the V28/V29 frame lift and small control systems."""
import json
from fractions import Fraction as F
import sympy as s
from itertools import product
from pathlib import Path
prior=Path(__file__).resolve().parent.parent/'roots.json'
data=json.loads(prior.read_text())
assert data['first_layer_rank']==4594 and data['zero_each']==567
k=F(179,10000)**2/3
gap=k*F(131,200)
C2=16*10**18*19**15
w2=3**13
lower=gap/(gap+w2*C2+k)
def gram(H,W):
    n=H.cols
    U=s.Matrix.hstack(*H.nullspace()) if H.nullspace() else s.zeros(n,0)
    P=U*(U.T*U).inv()*U.T
    return W.T*P*W,P
# Coordinates (anchor, odd, even, free, exterior). B*=(2,0,3).
# k=4, K=13; the comparator mimics a padded dual at a different scale.
W=s.eye(5)[:,:3]
cases=0
for m,d in product(range(-3,4),[1,2,5]):
    H=s.Matrix([[m*d,2,0,3,0]])
    L=W-s.eye(5)[:,3]*(H*W)/3
    assert H*L==s.zeros(1,3) and W.T*L==s.eye(3)
    G,P=gram(H,W)
    assert G.inv()==L.T*L
    assert min(G.eigenvals())==s.Rational(9,13+(m*d)**2)
    extra=s.Matrix([[1,-1,2,0,1]])
    G2,P2=gram(H.col_join(extra),W)
    assert G2.inv()==G.inv()+(extra*L).T*(extra*L)
    # Another independent row with zero free component destroys a direction.
    G3,_=gram(H.col_join(extra).col_join(s.Matrix([[0,1,0,0,0]])),W)
    assert G3.rank()==2
    cases+=1
# Sharp loss in the commutator bound. a active anchors, b inactive.
checks=0
for a in range(1,6):
    for b in range(a+1):
        n=2*a+2*b
        E=s.eye(n)
        J=E[:,:a]*E[:,a:2*a].T
        O=J+J.T
        A=s.diag(*([1]*a+[0]*a+[1]*b+[0]*b))
        P=E.copy()
        for i in range(b):
            v=E[:,a+i]-E[:,2*a+i]
            P-=v*v.T/2
            u=E[:,i]-E[:,2*a+b+i]
            P-=u*u.T/2
        assert P*P==P and P[:2*a,:2*a].det()>0
        B=P*A*P;T=P*O*P
        assert (B*T-T*B).rank()==2*(a-b)
        checks+=1
# Projected clock pair: a diagonal shift leaves the clock derivative unchanged.
X=s.Matrix([[0,1],[1,0]]); Z=s.diag(1,-1)
def dot(H,B):return s.I*(H*B-B*H)
assert dot(Z,X)==dot(Z+X,X)
assert dot(Z,Z)!=dot(Z+X,Z)
assert dot(Z,dot(Z,X))!=dot(Z+X,dot(Z+X,X))
print(json.dumps(dict(clock_frame=4594+2*567,KKV_gap=str(gap),
    first_rows_weighted_lower=str(lower),decimal=float(lower),
    physical_limit_positive_proven=False,conditional_anchor_commutator_lower=2*(171-72),
    conditional_extended_commutator_lower=342,frame_lift_controls=cases,
    sharp_rank_controls=checks,clock_ambiguity=True),indent=2))
