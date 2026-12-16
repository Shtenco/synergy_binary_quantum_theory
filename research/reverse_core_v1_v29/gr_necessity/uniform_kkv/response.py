"""Homogeneous root direction, with exact Q4-invariant anchor partial trace."""
import numpy as np
import sympy as sp
from fractions import Fraction as F
import itertools as it, json, hashlib, math, runpy, contextlib, io, tempfile, shutil
from pathlib import Path
from functools import lru_cache
here=Path(__file__).resolve().parent
# Archived V29 copies in the directory produced by restore_originals.py
import sys
src=Path(sys.argv[1])/'V29/bqg_reverse_v29'
with tempfile.TemporaryDirectory() as tmp:
    for name,sha in [('verify_v26_return.py','1db6204f7fe834e2d676ff1a52ef73c6086d8f286203addc53b4458c9c06bffe'),
                     ('kkv_center_sparse.txt','fe11518b68f0bde28ee4e7c1dce58ed3a535e8841e952b12ee5470323ea3d987')]:
        assert hashlib.sha256((src/name).read_bytes()).hexdigest()==sha
        shutil.copy(src/name,tmp)
    with contextlib.redirect_stdout(io.StringIO()):
        v=runpy.run_path(str(Path(tmp)/'verify_v26_return.py'))
assert v['inv_anchor']==243 and v['inv_kernel']==13648
nodes,nb,edges=v['nodes'],v['nb'],v['edges']
C,Bw,D=v['C'],v['Bw'],v['D']
# Local matrices in Z[sqrt(3)] / 2. Compose leg permutations before recoupling.
@lru_cache(None)
def rep(p):
    M=v['rec'](v['src'],lambda x:0 if not x else 1<<p[x.bit_length()-1],0)
    a=np.zeros((2,2),dtype=np.int64); b=a.copy()
    for i,j in it.product(range(2),repeat=2):
        for r in [0,1,-1]:
            y=sp.expand(2*M[i,j]-r*sp.sqrt(3))
            if y.is_Integer:
                a[i,j]=int(y); b[i,j]=r;break
        else:raise ValueError(M)
    return a,b
def legs(g,x):
    return tuple(nb(g[x]).index(g[t]) for t in nb(x))
def compose(p,q):
    return tuple(p[j] for j in q)
def trace_active(g):
    # Contract spectator output indices with corresponding input indices.
    seen=set(); perm=[]; a=np.array([[1]]); b=np.array([[0]])
    for start in nodes:
        x=start; p=legs(g,x); x=g[x]
        while x not in nodes:
            seen.add(x);p=compose(legs(g,x),p);x=g[x]
        perm.append(nodes.index(x))
        u,w=rep(p)
        a,b=np.kron(a,u)+3*np.kron(b,w),np.kron(a,w)+np.kron(b,u)
    assert sorted(perm)==list(range(6))
    factor=1
    for start in range(16):
        if start in nodes or start in seen:continue
        x=start;p=tuple(range(4))
        while x not in seen:
            seen.add(x);p=compose(legs(g,x),p);x=g[x]
        factor*=v['chi'][v['cycles'](p)]
    assert len(seen)==10
    axes=[perm.index(i) for i in range(6)]+list(range(6,12))
    def order(t):
        return factor*t.reshape([2]*12).transpose(axes).reshape(64,64)
    return order(a),order(b)
A=np.zeros((64,64),dtype=np.int64);B=A.copy()
for t,p in it.product(range(16),it.permutations(range(4))):
    g=tuple(t^sum(((x>>i)&1)<<p[i] for i in range(4)) for x in range(16))
    assert sum(g[x]>g[y] for x,y in edges)%2==0
    r,s=trace_active(g)
    assert np.trace(r)==64*math.prod(v['chi'][v['cycles'](v['power'](p,k))] for k in v['cycles'](g))
    assert np.trace(s)==0
    A+=r;B+=s
assert np.array_equal(A,A.T) and np.array_equal(B,B.T)
norm=64*384*243
assert np.trace(A)==norm and np.trace(B)==0
def contraction(M):
    x=int(np.sum(M*A.astype(object)));y=int(np.sum(M*B.astype(object)))
    d=10**30;t=math.isqrt(3*d*d)
    return sorted(F(x*d+y*i,norm*d) for i in (t,t+1))
# Uniform unit direction 1/4 at each of 16 roots. 96 congruent outputs.
W=C*D**2+Bw
lo,hi=contraction(W.T@W)
lo*=F(6,D**6);hi*=F(6,D**6)
# Error propagation in Frobenius norm, including recoupling dyadic rounding.
eps=F(33,10**10); r=F(64,D); b=F(813,1000)
e=2*eps+(2*r+r*r)*b
err=6*e*(4*b+e)
lo-=err;hi+=err
k=F(32041,300000000);U=24*b*b
assert k<lo<=hi<U
def outward(x,y):
    scale=10**12
    return [str(F(x*scale//1,scale)),str(F(-((-y*scale)//1),scale))]
def interval(x,y):
    return {'outer':outward(x,y),'approx':[float(x),float(y)]}
# Trace fraction of clock tangent left in ker B* is bounded using functional calculus.
survive=(lo-k)/U
out=dict(anchor_invariants=243,target_invariant_kernel=13648,group_elements=384,
         gram_uniform=interval(lo,hi),flux_second_derivative=interval(7*lo/8,7*hi/8),
         clock_reserve_fraction=interval(survive,1-k/hi),
         orbit_operator='V26 selected T, not all outputs',full_physical_mode=False)
print(json.dumps(out,indent=2))
