"""Enclose the sorted spectrum of each subset via a verified eigenbasis residual."""
import itertools
"""Exact integer residual checks. NumPy chooses witnesses only."""
import sys,math,json,hashlib
from pathlib import Path
from fractions import Fraction as F
from flint import fmpz_mat as Z
import numpy as np
root=Path(__file__).resolve().parent
p=Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='6c0f85c9058de5931b5469ae337150629f83063ceaa5562ab5c54b2227e6d5e3'
d=json.loads(p.read_text());D=2**60
weights=[F(b['weight_square']) for b in d['blocks']]
W=math.lcm(*(x.denominator for x in weights))
def mat(a):return Z(a.tolist())
def norm(z):return max(sum(abs(int(t)) for t in row) for row in z.tolist())
def absolute(z):return Z([[abs(t) for t in row] for row in z.tolist()])
def read(b):
    v=json.loads((root/'intervals.json').read_text())[b['token'][:16]]
    assert v['token']==b['token'] and v['shape']==b['shape'] and v['denominator']==D and v['default']==[0,1]
    x=np.zeros(b['shape'],object);r=np.ones_like(x)
    used=set()
    for i,a,h in v['entries']:
        assert 0<=i<x.size and h>=0 and i not in used
        used.add(i);x.flat[i]=a;r.flat[i]=h
    return x,r
def expand(t,b):
    ix=[d['active'].index(k) for k in b['active']]
    order=ix+[j for j in range(9) if j not in ix]
    perm=np.argsort(np.arange(512).reshape([2]*9).transpose(order).ravel())
    return np.kron(t,np.eye(512//len(t),dtype=object))[np.ix_(perm,perm)]

sys.path.insert(0,sys.argv[2])
import interval_b as I
blocks=[]
for b,w in zip(d['blocks'],weights):
    x,r=read(b)
    m=int(w*W)
    blocks.append((m*expand(x@x.T,b),m*expand(abs(x)@r.T+r@abs(x).T,b)))
den=W*D**2

def enclose(pair):
    m,r=pair
    x=np.array(m,float)/float(den)
    y=np.array(r,float)/float(den)
    return I.B(x,I.up(y*(1+1e-14)+abs(x)*1e-14+1e-300))
ops=list(map(enclose,blocks))
E=ops[0]
for z in ops[1:6]:E=E+z
rows={}
for n in range(6):
    for sub in itertools.combinations(range(5),n):
        G=E
        for i in sub:G=G+ops[6+i]
        lam,V=np.linalg.eigh(G.c)
        U=I.B(V)
        err=(U.T@U-I.eye(512)).normbound()
        assert err<.5
        residual=G@U-U.mul(I.B(lam.reshape(1,-1)))
        # ||V^-1||2<2; norm2 of residual <=max(row sum,column sum)
        rad=2*F(max(residual.normbound(),residual.T.normbound()))
        print(sub,float(rad),min(abs(lam-1e-14)),file=sys.stderr)
        threshold=F(1,10**14)
        q=sum(F(float(v))>threshold for v in lam)
        assert all(abs(F(float(v))-threshold)>rad for v in lam)
        rows[''.join(map(str,sub)) or 'none']=dict(above=int(q),below=512-int(q),radius_upper=float(np.nextafter(float(rad),np.inf)))
assert len(rows)==32
print(json.dumps(rows,indent=2))
