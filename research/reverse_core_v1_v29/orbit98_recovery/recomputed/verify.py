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
G=np.zeros((512,512),object);R=np.zeros_like(G);rows=[]
for b,w in zip(d['blocks'],weights):
    x,r=read(b)
    y=np.linalg.pinv(np.array(x,float)/D)
    # rounded binary64 inverse on an exact grid, 2^32
    H=2**32
    Y=Z([[round(float(t)*H) for t in row] for row in y])
    defect=norm(Y*mat(x)-D*H*mat(np.eye(x.shape[1],dtype=object)))+norm(absolute(Y)*mat(r))
    ratio=F(defect,D*H)
    rec=dict(token=b['token'][:16],shape=b['shape'],nonzero=int(np.sum(abs(x)>r)),defect_upper=float(ratio))
    if ratio<1:
        rec.update(rank=x.shape[1],lower_inf_exact=str((1-ratio)*H/norm(Y)))
    rows.append(rec)
    m=int(w*W)
    G+=m*expand(x@x.T,b)
    R+=m*expand(abs(x)@r.T+r@abs(x).T+r@r.T,b)
den=W*D*D
a=np.array(G,float)/float(den)
Yf=np.linalg.inv(np.linalg.cholesky(a))
H=2**24
Y=Z([[round(float(t)*H) for t in row] for row in Yf])
A=absolute(Y)
defect=Y*mat(G)*Y.transpose()-den*H**2*mat(np.eye(512,dtype=object))
rad=A*mat(R)*A.transpose()
eta=F(norm(defect)+norm(rad),den*H**2)
assert eta<1,eta
lower=(1-eta)*H**2/sum(int(t)**2 for row in Y.tolist() for t in row)
M=Y*Y.transpose()
power=M*M
n2=norm(power)
cap=math.isqrt(n2)+1
tight=(1-eta)*H**2/cap
assert tight>lower
print(json.dumps(dict(stronger_bound=str(tight),stronger_decimal=float(tight),blocks=rows,local_rank=512,defect_exact=str(eta),defect=float(eta),
    gram_lower_exact=str(lower),gram_lower=float(lower),reproduces_bound=lower>=F(d['conservative_Gram_lower']),
    numeric_min=float(np.linalg.eigvalsh(a)[0]),joint=False,tail_proved=False),indent=2))
