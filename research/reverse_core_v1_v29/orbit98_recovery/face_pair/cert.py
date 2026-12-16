"""Repeated-square KKV, one copy per ordering for identical squares."""
from fractions import Fraction as F
import json,sys,math
from pathlib import Path
import numpy as np
def read(j,k):
    z=np.load(str(j)+k+'.npz')
    return [np.vectorize(lambda x:F(float(x)),otypes=[object])(z[t]) for t in ['c','r']]
def norm(a):return max(sum(map(abs,row)) for row in a)
def cert(j):
    a,r=read(j,'f');b,s=read(j,'r')
    # raw repeats both identical orders. Retain exactly one.
    c=(a-b.T)*F(8,9);h=(r+s.T)*F(8,9)
    assert c.shape==(16,16)
    D=2**60
    m=np.vectorize(lambda x:round(x*D),otypes=[object])(c)
    w=np.vectorize(math.ceil,otypes=[object])(h*D+abs(c*D-m))
    out=dict(face=j,denominator=D,center=m.tolist(),radius=w.tolist())
    return out
def check(o):
    D=o['denominator'];m=np.array(o['center'],object);w=np.array(o['radius'],object)
    assert m.shape==w.shape==(16,16) and np.all(w>=0)
    c=m.astype(float)/D
    Y=np.vectorize(lambda x:round(float(x)*2**40),otypes=[object])(np.linalg.inv(c))
    err=F(norm(Y@m-np.eye(16,dtype=object)*D*2**40)+norm(abs(Y)@w),D*2**40)
    assert err<1
    inf=(1-err)*2**40/norm(Y)
    return dict(j=o.get('face','E4to3'),min_singular_numeric=float(min(np.linalg.svd(c,compute_uv=False))),
                strict_entries=int(np.sum(abs(m)>w)),defect_exact=str(err),
                sigma_lower_exact=str(inf/4),sigma_lower=float(inf/4),max_radius=float(w.max()/D))
if __name__=='__main__':
    for j in map(int,sys.argv[1:]):
        p=Path(__file__).parent/('face'+str(j)+'.json')
        if not p.exists():p.write_text(json.dumps(cert(j),separators=(',',':'))+'\n')
        print(json.dumps(check(json.loads(p.read_text())),indent=2))
