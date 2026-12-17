"""Exact obstruction to unrestricted continuation on D up to shell 26."""
from pathlib import Path
import json, itertools as it, math
from fractions import Fraction as Q
import numpy as np
assert __debug__
here=Path(__file__).resolve().parent
# Standalone replay of interval Gram with an integer residual.
shape,entries=json.loads((here.parent/'orbit_ledger/cut.json').read_text())
assert shape==[16,16]
C=np.zeros(shape,object); R=C.copy();seen=set()
for i,l,h in entries:
    l,h=int(l),int(h)
    assert 0<=i<256 and i not in seen and l<=h
    seen.add(i)
    C.flat[i]=(l+h)//2
    R.flat[i]=h-C.flat[i]
G=C@C.T
E=abs(C)@R.T+R@abs(C).T+R@R.T
den=1<<224;scale=1<<64
Y=np.array([[round(float(a)*scale) for a in row] for row in np.linalg.inv(G.astype(float)/den)],object)
norm=lambda A:max(map(sum,abs(A)))
defect=Q(norm(abs(den*scale*np.eye(16,dtype=object)-Y@G)+abs(Y)@E),den*scale)
lower=(1-defect)*scale/norm(Y)
assert defect<1 and lower>Q(1238,10000)
print('Gram > 0.1238; weighted squared minimum >',Q(1238,10000)/23**17)
axes=(1,2,4,8)
V=range(16)
edges={tuple(sorted((v,v^a))) for v in V for a in axes}
def face(v,a,b):
    corners={v,v^a,v^b,v^a^b}
    return frozenset(e for e in edges if set(e)<=corners)
F=face(0,4,8)
fs=[face(0,a,b) for a,b in it.combinations(axes,2)]
assert sum(p==F for p in fs)==1
assert all(p^q!=F for p,q in it.combinations_with_replacement(fs,2))
corners={0,4,8,12}
remote={e for e in edges if not (set(e)&corners)}
legs=edges-remote-F
assert (len(F),len(legs),len(remote))==(4,8,20)
def multiplicity(labels):
    a,b,c,d=sorted(labels)
    if sum(labels)%2:return 0
    return max(0,(a+b-max(b-a,d-c))//2+1)
for j in [5,6]:assert multiplicity([j,j,1,1])==2
# Every possible input to output y has all 16 vertices marked.
assert all(any(v in e for e in F|remote) for v in V)
assert 6-2>1
counts={k:sum(sum(v in e for e in remote)==k for v in V) for k in (0,3,4)}
assert counts=={0:4,3:8,4:4}
H=[]
for t,p in it.product(V,it.permutations(axes)):
    g=[t^sum(p[i] for i in range(4) if v>>i&1) for v in V]
    move=lambda e:tuple(sorted(g[i] for i in e))
    if {move(e) for e in F}==F:
        H.append(tuple(sorted(remote).index(move(e)) for e in sorted(remote)))
assert len(H)==len(set(H))==16
identity=tuple(range(20))
def compose(a,b):return tuple(a[i] for i in b)
def generate(A):
    K={identity}
    while True:
        K1=K|{compose(a,b) for a in A for b in K}
        if K1==K:return frozenset(K)
        K=K1
sub=[frozenset([identity])]
for K in sub:
    for a in H:
        if a not in K:
            L=generate(K|{a})
            assert L<=set(H)
            if L not in sub:sub.append(L)
def free(q):
    exact={}
    for K in sorted(sub,key=len,reverse=True):
        n=len({min(a[i] for a in K) for i in range(20)})
        exact[K]=q**n-sum(x for L,x in exact.items() if K<L)
    assert min(exact.values())>=0 and sum(exact.values())==q**20
    count=exact[sub[0]]
    assert count%16==0
    return count//16
assert free(1)==0
print('subgroups',len(sub),'binary free orbits',free(2))
# Disjoint strata by minimum remote label. The maximal label is 23.
rank=0
for a in range(11,24,2):
    colors=range(a,24,2)
    z=free(len(colors))-free(len(colors)-1)
    m3=min(multiplicity((*x,1)) for x in it.product(colors,repeat=3))
    m4=min(multiplicity(x) for x in it.product(colors,repeat=4))
    assert m3>0 and m4>0
    d=16*m3**8*m4**4
    print('min',a,'orbits',z,'fiber >=',d)
    rank+=z*d
print('free orbits',free(7),'rank lower',rank)
# Independent orbit count for two colours by enumeration of fixed binary words.
fixed=set()
for a in H:
    if a==identity:continue
    left=set(range(20));masks=[0]
    while left:
        i=min(left); bits=0
        while i in left:
            bits|=1<<i;left.remove(i);i=a[i]
        masks += [m|bits for m in masks]
    fixed.update(masks)
assert 2**20-len(fixed)==16*free(2)
all_faces={face(v,a,b) for v in V for a,b in it.combinations(axes,2)}
assert len(all_faces)==24 and all(not f<=legs for f in all_faces)
print('binary orbit cross-check PASS; clean pivot faces reachable 0/24')
