"""Verify V16 gap using the pinned original V12 archive."""
import hashlib,io,itertools as it,sys,zipfile
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as sp
p=Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=="b7c36ddac897488399643189a48ac7524be9fc070ed5577990e634ad45c333e4"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    with np.load(io.BytesIO(z.read("bqg_v12/boundary_anchor_interval.npz"))) as a:
        C,R,Y=(a[k] for k in ("center","radius","left_inverse"))
assert C.shape==R.shape==Y.shape==(64,64) and (R>=0).all()
W=np.zeros((2,)*16+(3,),dtype=np.int64)
orbits=[]
for k,s in enumerate((1782,6030,1020)):
    o=set()
    for p in it.permutations(range(4)):
        odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
        for t in range(16):
            q=[t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in range(16)]
            o.add(sum(1<<q[i] for i in range(16) if s>>i&1)^(65535*odd))
    assert len(o)==96
    orbits.append(o)
    for s in o:W[tuple((s>>i)&1 for i in range(16))+(k,)]=1
assert len(set.union(*orbits))==288
active=[0,1,2,8,9,10]
T=W.transpose(active+[i for i in range(16) if i not in active]+[16]).reshape(64,-1)
p=sp.Matrix((T@T.T).tolist()).charpoly()
m={1:4,2:16,4:8,5:24,7:4,9:8}
assert sp.expand(p.as_expr()-sp.prod((p.gen-v)**n for v,n in m.items()))==0
tail=F(sum(sorted(v for v,n in m.items() for _ in range(n))[:28]),96)
assert tail==F(17,24)
def rational(a):
    return np.array([F(float(x)) for x in a.flat],dtype=object).reshape(a.shape)
C,R,Y=map(rational,(C,R,Y))
E=abs(np.eye(64,dtype=np.int64)-Y@C)+abs(Y)@R
def normprod(A):
    return max(sum(abs(A[:,j])) for j in range(64))*max(sum(abs(A[i,:])) for i in range(64))
assert normprod(Y)<F(278,5)**2
assert normprod(E)<F(4,10**8)**2
s=F(179,10000)
assert (1-F(4,10**8))/F(278,5)>s
assert sum(x*x for x in (abs(C)+R).flat)<F(813,1000)**2
gap=s*s*tail
assert gap==F(544697,2400000000)
assert gap>F(1506509,10**8)**2
assert gap*F(50,59)>F(1386854,10**8)**2
assert gap>(F(813,1000)*F(1853,10**5))**2
print("Exact V16 checks passed; gap squared =",gap)
