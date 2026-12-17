"""Cross-check selected rows with independent edge-support enumeration."""
import sparse as s
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import os,runpy
assert __debug__
def corners(v,a,b):
    return {v,v^a,v^b,v^a^b}
def links(c):
    return {tuple(sorted((a,b))) for a,b in combinations(c,2) if (a^b) in [1,2,4,8]}
faces=[corners(v,a,b) for v in range(16) for a,b in combinations([1,2,4,8],2)]
all_faces=set(map(frozenset,faces))
def verts(es):
    return {i for e in es for i in e}
def check(S,i):
    c=faces[i]
    assert S.isdisjoint(c)
    f=links(c)
    fs=list(map(links,faces[(i//6)*6:(i//6+1)*6]))
    for a,b in [(g,set()) for g in fs]+list(combinations_with_replacement(fs,2)):
        if not b and a==f:continue
        both={e for e in a|b if set(e)<=S}
        # Enumerate every possible originally marked subset inside the word.
        # Endpoints not covered by it retain an outside-word marked edge.
        for j in range(1<<len(both)):
            marked={e for h,e in enumerate(both) if (j>>h)&1}
            must=(S-verts(marked))|verts((f-(a^b))|((a^b)-f-marked))
            assert len(must)>len(S) or (len(must)==len(S) and all(must & t for t in all_faces))
# Reduce the audit by translating the root to 0 and permuting face axes.
seen=set()
for mask,i in s.witness.items():
    S={v for v in range(16) if mask>>v&1}
    root=i//6
    directions=[1,2,4,8]
    order=sorted(directions,key=lambda a:(root^a) not in faces[i])
    def move(v):return sum(1<<j for j,d in enumerate(order) if (v^root)&d)
    assert {move(v) for v in faces[i]}==faces[0]
    k=frozenset(move(v) for v in S)
    if k not in seen:check(k,0);seen.add(k)
assert len(seen)>0
print('normalized witnesses checked',len(seen))
os.chdir(Path(__file__).resolve().parent/'GramBound')
b=runpy.run_path('bound.py')
assert b['low']**2>=b['e']
from fractions import Fraction as Q
from math import isqrt
a2=b['a2']
for n,m in [(0,1),(6,3)]:
    # Start at n active vertices and shell m.
    levels=[k for k in range(n,13) if k!=1]
    width=len(levels)
    M=max(2,m)+2*width
    factor=1
    for j in range(width):
        h=max(m,2)+2*j
        ratio2=Q(a2*h**17,b['e'])
        factor*=1+isqrt(int(ratio2))+1
    print('start',n,'depth',width,'last shell <=',M,'norm factor < 10^',len(str(factor)))
for x in b['T']:
    active=verts({edge for edge,k in zip(b['pairs'],x) if k!=1})
    assert len(active)==6 and s.bit(active) in s.witness
print('all 96 clock targets have six active vertices and a pivot')
