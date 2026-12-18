"""Regression of exact contraction identities on original CK blocks and one original saved KKV."""
import sys
from projected_kkv import *
q=(4,8)
s=(1,)*32;t=tuple(2 if k in N.ed(q) else 1 for k in range(32))
def embed(s,q):
 return I.eye(2).kron(I.basis(0,P.local(s,0))).kron(I.eye(math.prod(N.gd(s,v) for v in N.nodes(q)[1:])))
for c in (1,4):
 M=I.CK(s,t,q,c)
 # In mode, root fundamental/latent factors in the same order as CK.
 for cv_axis in (0,1):
    R=I.bmat(I.cv(P.local(s,0),cv_axis))@rootbasis(s)
    R=R.kron(I.eye(math.prod(N.gd(s,v) for v in N.nodes(q)[1:])))
    A=M@R;B=cks(s,t,q,c,'in',cv_axis)
    assert np.all(abs(A.c-B.c)<=A.r+B.r)
 A=embed(t,q).T@M;B=cks(s,t,q,c,'out')
 assert np.all(abs(A.c-B.c)<=A.r+B.r)
print('original CK projection interval overlap 6/6',flush=True)
