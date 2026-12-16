"""Transport at the four corners. Fixed order of tensor factors: 0,4,8,12."""
import sys,math,itertools as it,json
from pathlib import Path
sys.path.insert(0,sys.argv[1])
import interval_b as I, parallel_B as N,numpy as np
from fractions import Fraction as F
from functools import lru_cache
import sympy as sp
from sympy.physics.wigner import clebsch_gordan as cg
R=sp.Rational
AX=(1,2,4,8); edges=sorted({tuple(sorted((v,v^a))) for v in range(16) for a in AX});idx={e:i for i,e in enumerate(edges)}
nb=lambda v:sorted(v^a for a in AX)
local=lambda s,v:tuple(s[idx[tuple(sorted((v,w)))]] for w in nb(v))
@lru_cache(None)
def basis(js):
 a,b,c,d=js;ks=sorted(set(range(abs(a-b),a+b+1,2))&set(range(abs(c-d),c+d+1,2)));states=list(it.product(*[range(j,-j-1,-2) for j in js]));cols=[]
 for k in ks:
  col=[]
  for m in states:
   q=m[0]+m[1]
   col.append(cg(*[R(j,2) for j in (a,b,k,m[0],m[1],q)])*cg(*[R(j,2) for j in (c,d,k,m[2],m[3],-q)])*(-1)**((k-q)//2)/sp.sqrt(k+1) if sum(m)==0 and abs(q)<=k else sp.S.Zero)
  cols.append(sp.Matrix(col))
 return states,sp.Matrix.hstack(*cols)
def rec(s,g,v):
 js=local(s,v);perm=[nb(g(v)).index(g(w)) for w in nb(v)];ip=[perm.index(i) for i in range(4)]
 a,X=basis(js);b,Y=basis(tuple(js[k] for k in ip));lookup={m:i for i,m in enumerate(b)};Z=sp.zeros(Y.rows,X.cols)
 for i,m in enumerate(a):Z[lookup[tuple(m[k] for k in ip)],:]=X[i,:]
 M=sp.simplify(Y.T*Z);assert sp.simplify(M.T*M)==sp.eye(2);return M
root=Path(__file__).parent
def block(name):
    o=json.loads((root/(name+'.json')).read_text())
    D=o['denominator']
    assert D==2**60
    x=np.array(o['center'],float)/D
    r=np.array(o['radius'],float)/D
    return I.B(x,I.up(r*(1+1e-14)+abs(x)*1e-14+1e-300))
nodes=(0,4,8,12)
@lru_cache(None)
def transport(j,h):
    s=tuple(j if i in N.ed((4,8)) else 1 for i in range(32))
    g=lambda v:v^h
    assert sum(s[k] for k,(a,b) in enumerate(edges) if g(a)>g(b))%2==0
    perm=[nodes.index(g(v)) for v in nodes]
    U=sp.kronecker_product(*[rec(s,g,v) for v in nodes])
    rows=np.arange(16).reshape([2]*4).transpose(np.argsort(perm)).ravel()
    U=U.extract(list(map(int,rows)),range(16))
    return enclose(U)
def enclose(U):
    D=2**44
    def integer(x):
        x=sp.simplify(x)
        u=round(float(x)*D)
        assert sp.sign(x)==0 or u*sp.sign(x)>0
        num,den=map(int,sp.fraction(sp.simplify(x**2)))
        assert max(0,abs(u)-1)**2*den<=num*D**2<=(abs(u)+1)**2*den
        return u
    return I.B(np.array([integer(x) for x in U],float).reshape(U.rows,U.cols)/D,1/D)
def stack(tag,j,k):
    return I.bmat([[transport(k,h)@block(tag)@transport(j,h).T] for h in nodes])
