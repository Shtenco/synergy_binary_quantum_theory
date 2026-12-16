"""Integer-only residual tests on exported dyadic boxes. BLAS proposes Y only."""
from pathlib import Path
from ast import literal_eval
import json, numpy as np
from fractions import Fraction as F
assert __debug__
d=json.loads((Path(__file__).parent/'blocks.json').read_text())
C=np.zeros((80,80),object)
R=np.zeros_like(C)
D=2**50
for key,t in d.items():
    i,j=literal_eval(key)
    assert t['denominator']==D and 1<=j<i<=5 and i-j<=2
    idx=np.s_[16*i-16:16*i,16*j-16:16*j]
    C[idx]=t['center'];R[idx]=t['radius']
C=C-C.T
R=R+R.T
assert (R>=0).all()
def norm(A):return max(sum(map(abs,row)) for row in A)
def test(c,r):
    n=len(c)
    a=2**42
    Y=np.array([[round(float(x)*a) for x in row] for row in np.linalg.inv(c.astype(float)/D)],object)
    residual=abs(a*D*np.eye(n,dtype=object)-Y@c)+abs(Y)@r
    err=F(norm(residual),a*D)
    assert err<1
    return dict(rank=n,defect=str(err),defect_display=float(err),lower_infinity=str((1-err)*a/norm(Y)))
out={'off_diagonal':test(C,R)}
for i,j in map(literal_eval,d):
    t=np.s_[16*i-16:16*i,16*j-16:16*j]
    out[str((i,j))]=test(C[t],R[t])
for i in (0,16):
    t=np.s_[i:i+32,i+32:i+64]
    out['cut'+str(i//16+2)]=test(C[t],R[t])
print(json.dumps(out,indent=2))
