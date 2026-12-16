"""Exact Q4 counts by characters and by chirality-string orbits with a marked root."""
from itertools import permutations
from collections import Counter
import math,json
from fractions import Fraction as F

def cycles(g):
    seen=set()
    for i in range(len(g)):
        if i in seen: continue
        k=0
        while i not in seen:
            seen.add(i); k+=1; i=g[i]
        yield k

def action(p,t):
    return [t^sum(((x>>i)&1)<<p[i] for i in range(4)) for x in range(16)]

def signed_characters():
    total=Counter()
    for p in permutations(range(4)):
        typ=list(cycles(p))
        for t in range(16):
            g=action(p,t)
            fixed=sum(i==x for i,x in enumerate(g))
            if not fixed:continue
            lengths=list(cycles(g))
            if len(typ)%2:
                # Odd permutations swap chiralities. A fixed vertex is fatal.
                assert 1 in lengths
                continue
            counts={0:1}
            for l in lengths:
                z=Counter()
                for j,n in counts.items():
                    z[j+l]+=n;z[j-l]+=n
                counts=z
            for m,n in counts.items():
                total[m]+=n*fixed*(-1 if 3 in typ and m%3 else 2)
    assert all(x%384==0 for x in total.values())
    return {m:total[m]//384 for m in sorted(total)}

def orbit_test():
    # Translation fixes the marked vertex at 0. Its even stabilizer is A4.
    perms=[]
    for p in permutations(range(4)):
        if sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2:continue
        g=action(p,0)
        phase=any(g[g[i]]!=i for i in range(16))
        perms.append((g,phase))
    assert len(perms)==12
    left=set(range(65536)); passed=Counter(); rejected=Counter()
    while left:
        x=next(iter(left));m=2*x.bit_count()-16
        ix=[i for i in range(16) if (x>>i)&1]
        ok=True
        for g,phase in perms:
            y=sum(1<<g[i] for i in ix)
            left.discard(y)
            if x==y and phase and m%3:ok=False
        (passed if ok else rejected)[m]+=1
    return passed,rejected

h=signed_characters()
good,bad=orbit_test()
assert h=={m:good[m] for m in h}
assert all(h[m]==h[-m] for m in h)
r=sum(h[m] for m in h if m>0)
assert h[0]%2==0 and r+h[0]//2==2864
assert r==2297 and r-171==2126
print(json.dumps(dict(even_by_m=h,stabilizer_rejections=sum(bad.values()),
    paired=r,zero_each=h[0]//2,uniform=171,additional=r-171,
    first_layer_rank=2*r,first_layer_inertia=[r,r,243+13648-2*r],
    finite_support_dimension=2*r,loss_budget_each_sign_for_171=r-171,
    N_clock_min_sq=str(1-F(200,331)),full_rank_certified=False),indent=2))
