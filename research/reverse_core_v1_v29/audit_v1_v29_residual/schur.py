"""Exact check of the required range criterion and a combined Q4 necessary estimate."""
from fractions import Fraction as F
from pathlib import Path
import json
import sympy as s
root=Path(__file__).resolve().parent
r=json.loads((root/'residual.json').read_text())
b=json.loads((root/'bridge.json').read_text())
assert b['covered'] and F(b['center_sigma_gt'])-F(33,10**10)>=F(179,10000)
q=F(1335157,10**7)
assert 4*F(r['cube']['lower'])>q
combined=q+192*F(179,10000)**2/81
assert combined>F(134275,10**6)
M2=sum(F(16*10**18*(m+18)**15,max(1,m)**13*16) for m in range(6))
# For each input shell the bound used is for the whole output word, with
# outputs n>=2. This requires the V27 word estimate before shell projection.
print('combined',combined,float(combined),'mixed norm squared',float(combined/M2))
def short(K,k):
    A,C,D=K[:k,:k],K[:k,k:],K[k:,k:]
    return A-C*D.pinv()*C.T
e=s.eye(2)[:,0]
S=s.ones(2)
assert (e.T*S*e)[0]==1 and short(S,1)==s.zeros(1) and S*S.pinv()*e!=e
for dim in (3,5,7):
    for n in (1,2,3,5,8,13):
        L=s.eye(dim)
        L[0,1]=1
        L[0,0]=s.Rational(1,n)
        L[-1,-1]=0
        K=L*L.T
        H=short(K,1)
        assert H[0]==s.Rational(1,n*n)
        assert (K.pinv())[0,0]==n*n
print('18 exact finite checks and singular limit passed')
