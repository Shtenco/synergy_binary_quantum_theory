#!/usr/bin/env python3
"""Exact integer combinatorics for the frozen BQG V46 code.
No high-spin amplitudes or physical constraints are evaluated here.
The stable-mask classification is exhaustive, not a probability model.
"""
import itertools as it
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

V = range(16)
G = []
for p in it.permutations(range(4)):
    odd = sum(p[i] > p[j] for i in range(4) for j in range(i+1,4)) % 2
    for t in V:
        q = tuple(t ^ sum(((v >> i) & 1) << p[i] for i in range(4)) for v in V)
        G.append((q, 65535 * odd))

def orbit(s):
    return sorted({sum(1 << q[i] for i in V if (s >> i) & 1) ^ c for q,c in G})

O = [orbit(s) for s in (1782,6030,1020)]
assert list(map(len,O)) == [96]*3
assert len(set().union(*map(set,O))) == 288

def exterior(sites):
    m = sum(1 << v for v in sites)
    groups = defaultdict(list)
    for i,o in enumerate(O):
        for s in o:
            groups[s & ~m].append((i,s))
    pairs = [(a,b) for g in groups.values() for a,b in it.combinations(g,2)]
    counts = Counter((a[0],b[0]) for a,b in pairs)
    return {"groups":len(groups),"multiplicities":dict(Counter(map(len,groups.values()))),
            "pairs":len(pairs),"logical_pairs":{str(k):v for k,v in counts.items()},
            "flip_masks":dict(Counter(a[1]^b[1] for a,b in pairs))}

q1 = exterior([0,1,2,3]); q2 = exterior([0,4,8,12])
u = exterior([0,1,2,3,4,8,12])
assert q1['pairs'] == q2['pairs'] == 0
assert u['multiplicities'] == {1:256,2:16}
assert u['logical_pairs'] == {'(1, 1)':8,'(2, 2)':8}
assert u['flip_masks'] == {4382:16}
assert [i for i in V if (4382 >> i) & 1] == [1,2,3,4,8,12]

# Complementary-square transport must identify the root coupling bit.
# Use common labels and remove the forbidden lower-boundary index 8.
hist = Counter(); ranks = Counter(); failures = []
for mask in it.combinations(range(16),8):
    s = set(mask)-{8}
    counts = [sum((x>>3)==r for x in s) for r in (0,1)]
    d = sum(c*c for c in counts)
    ranks[d] += 1
    balanced = []
    for r,c in enumerate(counts):
        even = sum((x>>3)==r and (x&7).bit_count()%2==0 for x in s)
        balanced.append(2*min(even,c-even))
    k = sum(balanced); db = sum(x*x for x in balanced)
    hist[(k,db)] += 1
    if k == 0: failures.append(mask)
assert sum(ranks.values()) == 12870
assert min(ranks) == 25
assert len(failures) == 20
assert min(d for k,d in hist if k>0) == 4
result = {
    'scope': __doc__, 'orbit_sizes':list(map(len,O)), 'q1':q1,'q2':q2,'union':u,
    'stable_mask_count':sum(ranks.values()), 'min_union_rank':min(ranks),
    'union_rank_histogram':dict(sorted(ranks.items())),
    'min_gram_lower_bound':str(Fraction(5,6)*Fraction(min(ranks),128)),
    'max_anchor_squared_cost':str(1/(Fraction(5,6)*Fraction(min(ranks),128))),
    'balanced_mask_count':sum(ranks.values())-len(failures),
    'unbalanced_exception_count':len(failures),
    'balanced_histogram':{str(k):v for k,v in sorted(hist.items())},
    'unbalanced_exceptions':failures,
    'conditions':['same root coupling labels after complementary-square transport',
                  'arbitrary product of real local coupling bases',
                  'no certification of actual stable-channel set or its asymptotic decay']}
print(json.dumps(result,indent=2))
Path(__file__).with_name('stable_anchor_results.json').write_text(json.dumps(result,indent=2)+'\n')
