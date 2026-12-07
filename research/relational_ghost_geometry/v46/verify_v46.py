"""Exact V46 continuation of V45; Python 3.10+, sympy.
No physical Hamiltonian is assumed. Run: python verify_v46.py
"""
import itertools as it
from collections import Counter
import sympy as sp

vs=range(16)
G=[]
for p in it.permutations(range(4)):
    odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
    for t in vs:
        q=tuple(t^sum(((v>>i)&1)<<p[i] for i in vs if i<4) for v in vs)
        G.append((q,65535*odd))
def orbit(s):
    ones=[i for i in vs if s>>i&1]
    return sorted({sum(1<<q[i] for i in ones)^c for q,c in G})
O=[orbit(s) for s in (1782,6030,1020)]
assert all(len(o)==96 for o in O)
assert len(set().union(*map(set,O)))==288
assert min((s^t).bit_count() for s in set().union(*map(set,O))
           for t in set().union(*map(set,O)) if s!=t)==4
logical={s:i for i,o in enumerate(O) for s in o}
def comp(f,z):
    # Numerator of compression of X^f Z^z; Y adds a scalar phase.
    A=[[0]*3 for _ in range(3)]
    for j,o in enumerate(O):
        for s in o:
            i=logical.get(s^f)
            if i is not None:
                A[i][j]+=(-1)**((s&z).bit_count()%2)
    return sp.Matrix(A)
def scalar(A):
    return A==A[0,0]*sp.eye(3)
counts=[]
for k in range(4):
    n=0
    for sites in it.combinations(vs,k):
        for labels in it.product("XYZ",repeat=k):
            f=sum(1<<i for i,p in zip(sites,labels) if p in "XY")
            z=sum(1<<i for i,p in zip(sites,labels) if p in "YZ")
            assert scalar(comp(f,z))
            n+=1
    counts.append(n)
assert counts==[1,48,1080,15120]
def mask(sites): return sum(1<<i for i in sites)
assert comp(0,mask((0,1,6,7)))==sp.diag(0,32,32)
A=comp(0,mask((0,1,2,3)))
X=comp(mask((0,1,6,7)),0)
assert A==sp.diag(0,-64,64)
assert X==sp.Matrix([[0,16,16],[16,16,0],[16,0,16]])
print("Pauli counts:",counts,"exact code distance=4")
print("Four-site logical algebra: distinct diagonal eigenvalues and connected X witness")

S=[s for s in range(65536) if s.bit_count()==8]
R=[]; owner={}
for s in S:
    if s in owner: continue
    o=orbit(s); j=len(R); R.append(o)
    owner.update({x:j for x in o})
assert len(S)==12870 and len(R)==72
E=[(1<<a)|(1<<(a^(1<<d))) for a in vs for d in range(4) if not (a>>d)&1]
T=sp.zeros(len(R))
for i,o in enumerate(R):
    s=o[0]
    for e in E:
        if (s&e).bit_count()==1:T[i,owner[s^e]]+=1
D=sp.diag(*map(len,R))
assert D*T==T.T*D
V=sp.eye(len(R))[:,[owner[o[0]] for o in O]]
assert V.T*D*V==96*sp.eye(3)
mom2=V.T*D*T**2*V/96
mom4=V.T*D*T**4*V/96
assert V.T*D*T*V==sp.zeros(3)
assert mom2==sp.Matrix([[16,8,8],[8,24,0],[8,0,24]])
assert mom2.eigenvals()=={8:1,24:1,32:1}
assert mom2*mom4-mom4*mom2==sp.Matrix([[0,1024,3072],[-1024,0,2048],[-3072,-2048,0]])
W=V; cols=V; ranks=[3]
while True:
    W=T*W; c=cols.row_join(W); piv=c.rref()[1]
    ranks.append(len(piv))
    if len(piv)==cols.cols:break
    cols=c[:,list(piv)]
assert ranks==[3,6,9,12,15,18,21,24,27,30,33,36,39,41,43,43]
K=sp.Matrix.hstack(*T.nullspace())
assert K.cols==20
U=K*(K.T*D*K).inv()*K.T*D*V
assert T*U==sp.zeros(72,3)
Gram=V.T*D*U/96
assert Gram==U.T*D*U/96
assert Gram.det()==sp.Rational(4000327579157,29700832767392)
# Physical observability is not preserved by the collective projector.
z=mask((0,1))
diag=sp.diag(*[sum((-1)**((s&z).bit_count()%2) for s in o) for o in R])
Q=U.T*diag*U/96
w=Q[0,0]*Gram[1,1]-Q[1,1]*Gram[0,0]
assert w==sp.Rational(-7172974888038411716550295,882139467076586329178481664)
# One-site detection remains by translation symmetry and fixed weight.
assert min(sum((s&e).bit_count()==1 for e in E) for s in S)==8
print("Krylov ranks:",ranks)
print("B invariant kernel dimension:",K.cols)
print("Projected logical Gram:",Gram)
print("Gram determinant:",Gram.det())
print("Two-site non-scalar witness:",w)
print("Local exchange master constraint lower bound: 8")
print("PASS; kinematic collective shape operator ONLY, not the BQG physical constraints.")
