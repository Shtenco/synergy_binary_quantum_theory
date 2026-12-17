"""Schur enclosure, integer arithmetic except for inverse proposals."""
import numpy as np
from fractions import Fraction as F
import math
def N(X):return max(map(sum,abs(X)))
def enclose(A,W,d,saved=None):
    # All input midpoints and radii have denominator d.
    def blocks(T):return T[:16,:16],T[:16,16:],T[16:,:16],T[16:,16:]
    U,K,V,L=blocks(A)
    u,k,v,l=blocks(W)
    m=1<<60
    def propose(X):
        return np.array([[round(float(a)*m) for a in row] for row in np.linalg.inv(X.astype(float)/d)],object)
    Y=propose(V) if saved is None else np.array(saved["Y"],object)
    I=np.eye(16,dtype=object)
    e=F(N(abs(d*m*I-Y@V)+abs(Y)@v),d*m)
    assert e<1
    ny=F(N(Y),m)
    # Expand (U+du) Vtrue^-1 (L+dl) around U Y L.
    err=F(N(k),d)+F(N(u),d)*ny/(1-e)*F(N(abs(L)+l),d)
    err+=F(N(U),d)*ny*(e/(1-e)*F(N(abs(L)+l),d)+F(N(l),d))
    r=K*d*m-U@Y@L
    den=d*d*m
    C=np.array([[round(F(x*m,den)) for x in row] for row in r],object)
    radius=math.ceil(m*err+8)
    Z=np.array([[round(float(a)*m) for a in row] for row in np.linalg.inv(C.astype(float)/m)],object)
    if saved is not None:Z=np.array(saved["inverse"],object)
    h=F(N(m*m*I-Z@C)+N(Z)*radius,m*m)
    assert h<1
    lower=(1-h)*m/N(Z)
    assert lower>F(10233,100000) and h<F(35,10**9)
    print('Schur radius inf',radius/m,'defect',float(h),'lower inf',float(lower))
    return dict(Y=Y.tolist(),denominator=m,center=C.tolist(),radius_infinity=radius,inverse=Z.tolist(),defect=str(h),lower_infinity=str(lower))
