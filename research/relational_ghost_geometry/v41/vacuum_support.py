#!/usr/bin/env python3
"""Exact fixed-Q4 vacuum output support and S4 character for V40 square-spur ordering.
No amplitude computation. Axis-oriented edges from bit 0 to 1; source vertex 0.
"""
import itertools as it, json
from pathlib import Path
from collections import Counter
V=tuple(range(16)); A=tuple(range(4)); perms=list(it.permutations(A))
E=tuple(sorted((x,x^(1<<a)) for x in V for a in A if not (x>>a)&1)); idx={e:i for i,e in enumerate(E)}
def edge(x,y):return idx[tuple(sorted((x,y))) ]
def square(ab):
    a,b=(1<<i for i in ab);return tuple(edge(x,y) for x,y in ((0,a),(a,a|b),(a|b,b),(b,0)))
S={ab:square(ab) for ab in it.combinations(A,2)}
spurs=[edge(0,1<<a) for a in A]
def local(s,v):return tuple(s[edge(v,v^(1<<a))] for a in A)
def dim(s):
    a,b,c,d=s
    return len(set(range(abs(a-b),a+b+1,2))&set(range(abs(c-d),c+d+1,2)))
def gdim(s):
    d=1
    for v in V:d*=dim(local(s,v))
    return d
# All double spur factors change spin2 by -2,0,+2. With two square hits,
# at most 5 double-spur events (two E, two C(K), one C(V)); bound 12.
def possible(squares):
    hits=Counter(e for ab in squares for e in S[ab]); choices=[]
    for e in range(32):
        h=hits[e]
        choices.append(range(h%2,h+11,2) if e in spurs else range(h%2,h+1,2))
    # Gauss constraints eliminate extraneous source-edge values.
    return {s for s in it.product(*choices) if gdim(s)}
# Exact necessary overestimate: ignore competition for 5 spur events.
# This only enlarges support; on each spectator vertex Gauss imposes exact bounds.
zero=(0,)*32
one=set().union(*(possible([ab]) for ab in S))
bytype={'same':set(),'edge':set(),'vertex':set()}
for a,b in it.combinations_with_replacement(S,2):
    key='same' if a==b else 'edge' if set(a)&set(b) else 'vertex'
    bytype[key]|=possible([a,b])
two=set.union(*bytype.values())
def pv(v,p):return sum(((v>>a)&1)<<p[a] for a in A)
def ps(s,p):
    t=[0]*32
    for q,(x,y) in zip(s,E):t[edge(pv(x,p),pv(y,p))]=q
    return tuple(t)
def sign(p):return (-1)**sum(p[a]>p[b] for a in A for b in A if a<b)
def cyc(p):
    seen=set()
    for v in V:
        if v in seen:continue
        c=[];w=v
        while w not in seen:seen.add(w);c.append(w);w=pv(w,p)
        yield c

def power(p,n):
    q=list(A)
    for _ in range(n):q=[p[i] for i in q]
    return q
pairings=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
def canon(pair):return tuple(sorted(tuple(sorted(x)) for x in pair))
def localtrace(q,p):
    # p preserves spin labels at this vertex after the cycle.
    assert all(q[a]==q[p[a]] for a in A)
    active=[a for a in A if q[a]]
    if not active:return 1
    if len(active)==2:
        a,b=active;assert q[a]==q[b]
        return (-1)**q[a] if p[a]==b else 1
    if len(active)==3:
        assert sorted(q[a] for a in active)==[1,1,2]
        # Two half spins couple symmetrically to spin 1.
        return 1
    assert q==(1,1,1,1)
    return sum(canon([[p[a] for a in t] for t in z])==z for z in pairings)-1

def trace(states,p):
    total=0
    for s in states:
        if ps(s,p)!=s:continue
        vtrace=1
        for c in cyc(p):vtrace*=localtrace(local(s,c[0]),power(p,len(c)))
        total+=vtrace
    return total

def summarize(states):
    tr=[trace(states,p) for p in perms]
    n=sum(t*sign(p) for p,t in zip(perms,tr)); assert n%24==0
    m=sum(tr);assert m%24==0
    return {'spin_blocks':len(states),'gauss_dimension':sum(map(gdim,states)),'sign_multiplicity':n//24,'trivial_multiplicity':m//24,'character_sum':m,'sign_character_sum':n}

def main():
    r={'scope':'Exact support and axis-S4 selection for declared fixed-Q4 local square-spur E and KKV. Not measured KKV amplitude or production equivalence.','one_square':summarize(one),'two_square':summarize(two),'bytype':{k:summarize(s) for k,s in bytype.items()}}
    assert r['one_square']['spin_blocks']==6 and r['one_square']['sign_multiplicity']==0
    assert r['two_square']['spin_blocks']==34 and r['two_square']['gauss_dimension']==37 and r['two_square']['sign_multiplicity']==1
    assert r['bytype']['vertex']['sign_multiplicity']==1 and r['bytype']['edge']['sign_multiplicity']==0 and r['bytype']['same']['sign_multiplicity']==0
    # independent orbit check
    unseen=set(two);orb=[]
    while unseen:
        s=min(unseen);o={ps(s,p) for p in perms};assert o<=two
        unseen-=o;orb.append({'orbit_size':len(o),'representative':s,**summarize(o),'nonzero_edges':sum(q>0 for q in s),'four_half_nodes':[v for v in V if local(s,v)==(1,1,1,1)]})
    r['orbits']=orb
    print(json.dumps(r,indent=2));Path(__file__).with_name('vacuum_support_results.json').write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':main()
