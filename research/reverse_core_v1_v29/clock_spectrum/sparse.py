from pathlib import Path
import itertools as it
from collections import Counter
V=set(range(16))
axes=(1,2,4,8)
def face(v,a,b):
    return frozenset(tuple(sorted((v^u,v^u^w))) for u,w in [(0,a),(0,b),(a,b),(b,a)])
def nodes(E):return set(it.chain.from_iterable(E))
def bit(S):return sum(1<<v for v in S)
def choices(v):
    fs=[face(v,a,b) for a,b in it.combinations(axes,2)]
    ops=[(f,f) for f in fs]+[(f^g,f|g) for f,g in it.combinations_with_replacement(fs,2)]
    for f in fs:
        c=nodes(f); checks=[]
        for p,u in ops:
            if p==f:continue
            forced=nodes(f^p) & c
            forced.update(nodes(e for e in p if set(e)&c)-c)
            outside=[e for e in u if not set(e)&c]
            checks.append((bit(forced),outside))
        yield bit(c),checks
ops=list(it.chain.from_iterable(map(choices,V)))
masks={m for m,_ in ops}
def clear(s,checks):
    for forced,outside in checks:
        lost=0
        for i,j in outside:
            e=(1<<i)|(1<<j)
            if s&e==e:lost|=e
        lower=(s&~lost)|forced
        if lower.bit_count()<s.bit_count():return False
        if lower.bit_count()==s.bit_count() and any(not lower&m for m in masks):return False
    return True
def viable(s):
    return all(any(s&(1<<(v^a)) for a in axes) for v in V if s&(1<<v))
witness={}
c=Counter();bad=Counter();zero=Counter()
for s in range(65536):
    if not viable(s):continue
    n=s.bit_count()
    c[n]+=1
    if all(m&s for m in masks):zero[n]+=1
    for i,(m,r) in enumerate(ops):
        if not m&s and clear(s,r):
            witness[s]=i
            break
    else:bad[n]+=1
print("by size: candidate, reducible, terminal")
for k in sorted(c):print(k,c[k],c[k]-zero[k],zero[k])
assert len(masks)==24 and len(ops)==96 and bad==zero
print('total, clean, terminal',sum(c.values()),sum(c.values())-sum(zero.values()),sum(zero.values()))
