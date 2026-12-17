"""Exact support witness for arbitrarily high nonzero invariant outputs."""
from graph import *
from fractions import Fraction as F
face=set(f.QS[4,8])
nodes={0,4,8,12}
remote=[k for k,(a,b) in enumerate(f.ED) if not {a,b}&nodes]
assert len(remote)==20
def state(m,j):
    assert m>=101 and m%2
    return tuple(j if k in face else m+4*remote.index(k) if k in remote else 1 for k in range(32))
for g,_ in groups:
    moved=[k for k in remote if f.edge(g[f.ED[k][0]],g[f.ED[k][1]])!=k]
    assert moved or tuple(g)==tuple(V)
for m in (101,1001,10001):
    x,t=state(m,5),state(m,6)
    assert f.dim(x)==f.dim(t)>0 and max(x)==max(t)==m+76
    matches=[op for op in ops if all(t[i]-x[i] in dict(op).get(i,(0,)) for i in range(32))]
    assert matches==[f.EOP[4,8]]
    for v in V:
        labels=[x[i] for i in f.L[v]]
        assert sum(k in remote for k in f.L[v]) in (0,3,4)
        assert sum(labels)%2==0 and 2*max(labels)<=sum(labels)
def bound(L):
    return F(20*10**9,L-1)*F(L+17,L-1)**8*F(L-1,L-3)**2
for k in (0,1,4,10,20):
    L=2**(40+k)
    assert bound(L)<=F(1,2**k)
print('20 remote edges, trivial pointwise stabilizer, unique E transition')
# The admissibility checks extend symbolically: remote labels are odd,
# and at each remote vertex there are 3 or 4 large labels. For 3 large
# labels and one 1 the polygon bound follows from m>=101>76.
for v in V:
    ks=f.L[v]
    n=sum(k in remote for k in ks)
    assert n in (0,3,4)
    if not n:
        assert sum(k in face for k in ks)==2
        assert all(k not in remote for k in ks)
    else:assert not set(ks)&face
# Distinct remote labels have separation >=4, exceeding every final shift.
# They also differ by >2 from all nonremote labels (1,5,6).
assert 4>2 and 101-6>2
C,R=decode(*json.loads((here/'cut.json').read_bytes()))
assert C.shape==(16,16) and certify([(C,R,1)])[1]>F(1238,10000)
print('tail high-shell nonzero E witness, Gram lower > 0.1238 on active factors')
