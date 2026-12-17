"""Support audit of a compression from shell five to shell six."""
from check import *
C,R=decode(*json.loads((here/'cut.json').read_bytes()))
assert C.shape==(16,16) and certify([(C,R,1)])[1]>Fraction(1238,10000)
def state(q,m,j):
    d=15^q[0]^q[1]
    near=set(f.QS[q])
    far={f.edge(a^d,b^d) for k in near for a,b in [f.ED[k]]}
    assert not far.intersection(k for op in ops for k,_ in op)
    s=tuple(j if k in near else m if k in far else 1 for k in range(32))
    assert f.dim(s)==65536
    return s
labels=list(it.product(f.QS,range(1,6)))
for q,m in labels:
    x=state(q,m,5)
    for r,n in labels:
        y=state(r,n,6)
        diff={k for k in range(32) if x[k]!=y[k]}
        paths=[op for op in ops if diff<=dict(op).keys() and all(y[k]-x[k] in ds for k,ds in op)]
        assert paths==([f.EOP[q]] if (q,m)==(r,n) else [])
print('rank >=',len(labels)*65536,'invariant trace codim >=',15*len(labels)*65536)
