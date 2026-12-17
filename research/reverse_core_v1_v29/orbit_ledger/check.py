from frontier94 import *
import base64,gzip,hashlib
import numpy as np
from fractions import Fraction
if not __debug__:raise RuntimeError('assertions required')
here=Path(__file__).parent
data=gzip.decompress(base64.b64decode((here/'rows.gz.b64').read_bytes()))
rows={r[0]:r for r in map(json.loads,data.splitlines())}
assert len(rows)==len(data.splitlines())==94 and rows[84]==json.loads((here/'row084.json').read_bytes())
def decode(shape,entries):
    C=np.zeros(shape,object);R=C.copy();seen=set()
    for i,l,h in entries:
        l,h=int(l),int(h)
        assert 0<=i<C.size and i not in seen and l<=h
        seen.add(i)
        C.flat[i]=(l+h)//2
        R.flat[i]=h-C.flat[i]
    return C,R
def lift(M,s,t,q,u):
    a,b=q
    ns=sorted([0,a,b,a^b])
    other=sorted(set(u)-set(ns))
    order=ns+other
    assert sorted(order)==u
    def dims(x):return [f.dl(tuple(x[i] for i in f.L[v])) for v in order]
    dt,ds=dims(t),dims(s)
    assert dt[4:]==ds[4:] and M.shape==(math.prod(dt[:4]),math.prod(ds[:4]))
    z=np.kron(M,np.eye(math.prod(ds[4:]),dtype=object)).reshape(dt+ds)
    p=[order.index(v) for v in u]
    return z.transpose(p+[len(u)+k for k in p]).reshape(math.prod(dt),math.prod(ds))
def certify(blocks):
    d=math.lcm(*(w for C,R,w in blocks))
    G=sum((C@C.T)*(d//w) for C,R,w in blocks)
    H=sum((abs(C)@R.T+R@abs(C).T+R@R.T)*(d//w) for C,R,w in blocks)
    den=d<<224
    n=len(G)
    scale=1<<64
    Y=np.array([[round(float(x)*scale) for x in row] for row in np.linalg.inv(G.astype(float)/den)],object)
    norm=lambda A:max(map(sum,abs(A)))
    residual=abs(den*scale*np.eye(n,dtype=object)-Y@G)+abs(Y)@H
    err=Fraction(norm(residual),den*scale)
    assert err<1
    return n,(1-err)*scale/norm(Y),err
def gram(st):
    i,key,u,items=rows[st['row']]
    t=reps[i]
    assert key==f.key(t) and u==st['union'] and [z[:2] for z in items]==st['sources']
    assert len(set(z[0] for z in items))==len(items)
    blocks=[]
    for word,q,shape,entries in items:
        s=f.parse(word)
        assert f.dim(s)>0 and set(k for k in range(32) if s[k]!=t[k])==set(f.QS[tuple(q)])
        assert all(abs(s[k]-t[k])==1 for k in f.QS[tuple(q)])
        C,R=[lift(M,s,t,q,u) for M in decode(shape,entries)]
        blocks.append((C,R,max(t)**4*max(s)**13))
    return certify(blocks)
if __name__=='__main__':
    print('data SHA256',hashlib.sha256(data).hexdigest())
    results={s['row']:gram(s) for s in plan['stages']}
    assert set(results)==set(rows)
    for i,(n,b,e) in results.items():
        assert b>Fraction(125,10**15)
        if i==84:assert b>Fraction(125054,10**18) and b==min(v[1] for v in results.values())
        if i==84:print(i,n,float(b),float(e))
    print(len(results),sum(n for n,b,e in results.values()),min((float(b),i) for i,(n,b,e) in results.items()))
    C,R=decode(*json.loads((here/'cut.json').read_bytes()))
    assert C.shape==(16,16)
    n,b,e=certify([(C,R,1)])
    print('cut',n,float(b),float(e))
