#!/usr/bin/env python3
"""V54: exact spin-parity incidence for frozen square-spur E and two-square KKV.
No amplitudes invented; conditional on fixed even component equal to all-half anchor.
"""
import itertools as it,json,math
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
V=range(16);E=tuple(sorted((v,v^(1<<a)) for v in V for a in range(4) if not(v>>a&1)));IX={e:i for i,e in enumerate(E)}
F=(1<<32)-1
def edge(a,b):return IX[tuple(sorted((a,b))) ]
def square(v,a,b):
 x=v^(1<<a);y=v^(1<<b);z=x^(1<<b)
 return sum(1<<edge(i,j) for i,j in [(v,x),(x,z),(z,y),(y,v)])
S={v:sorted(square(v,a,b) for a,b in it.combinations(range(4),2)) for v in V}
assert len(set().union(*map(set,S.values())))==24
rows=[(v,s) for v in V for s in S[v]]
inc=defaultdict(set);per={}
for i,(v,s) in enumerate(rows):
 B={a^b for a,b in it.combinations_with_replacement(S[v],2)}
 assert len(B)==16
 pre={F^s^b for b in B}; assert len(pre)==16
 per[i]=pre
 for p in pre:inc[p].add(i)
keys=sorted(inc);M=np.array([[int(i in inc[p]) for p in keys] for i in range(96)],int)
assert np.all(M.sum(axis=1)==16)
# Q4 automorphism action on edge parity masks.
def transform(p,q):return sum(1<<edge(q[a],q[b]) for k,(a,b) in enumerate(E) if p>>k&1)
G=[]
for g in it.permutations(range(4)):
 for t in V:G.append(tuple(t^sum(((v>>a)&1)<<g[a] for a in range(4)) for v in V))
rem=set(keys);orbits=[]
while rem:
 p=min(rem);o={transform(p,q) for q in G};assert o<=rem;rem-=o
 # all incident odd edges form even-degree subgraph, test Gauss feasibility at lowest spins.
 d=[sum((p>>edge(v,v^(1<<a)))&1 for a in range(4)) for v in V];assert set(d)<={0,2,4}
 # choose doubled spin 1 on odd edges and 2 on even edges. All four incident spins nonzero.
 dims=[]
 for v in V:
  a,b,c,d0=[1 if p>>edge(v,v^(1<<i))&1 else 2 for i in range(4)]
  dims.append(len(set(range(abs(a-b),a+b+1,2))&set(range(abs(c-d0),c+d0+1,2))))
 assert min(dims)>=2
 orbits.append(dict(representative=p,size=len(o),odd_edges=p.bit_count(),covered_channels=len(inc[p]),nodes=len({rows[i][0] for i in inc[p]}),minimal_nonzero_spin_carrier_dimension=math.prod(dims),local_invariant_dimension_histogram=dict(Counter(dims)),members=sorted(o)))
# Lower bound using largest incidence. Test if it is attainable via set cover;
# exact certificate when an exhibited cover attains counting bound.
lo=math.ceil(96/max(map(len,inc.values())))
sol=milp(np.ones(len(keys)),integrality=np.ones(len(keys)),bounds=Bounds(0,1),constraints=LinearConstraint(M,1,np.inf),options={'time_limit':5})
selected=[keys[i] for i,x in enumerate(sol.x) if x>.5];assert set().union(*(inc[p] for p in selected))==set(range(96))
# Also invariant carriers require inclusion of entire orbit (no cancellation claim).
U=np.column_stack([np.any(M[:,[keys.index(p) for p in o['members']]],axis=1) for o in orbits]).astype(int)
assert all(U[:,i].sum()==96 for i in range(U.shape[1])) # transitive rows, each orbit covers every row.
summary=dict(scope='Exact necessary parity routing, not actual B amplitudes; fixed even component solely all-half anchor, square-spur B parity two local squares',channels=96,local_B_parity_masks=16,candidate_sectors=len(keys),per_channel_preimages=16,incidence_edges=int(M.sum()),max_channels_per_sector=int(M.sum(axis=0).max()),sector_coverage_histogram=dict(Counter(map(int,M.sum(axis=0)))),orbit_count=len(orbits),orbits=orbits,cover_counting_lower=lo,cover_witness=selected,cover_witness_size=len(selected),cover_bound_attained=len(selected)==lo,smallest_invariant_orbit=min(o['size'] for o in orbits),invariant_orbit_coverage=[int(U[:,i].sum()) for i in range(U.shape[1])],archived_E_gram_scalar=2.595126867271097,conditional_per_node_per_square_A_gram_scalar=(4/9)*2.595126867271097/6,conditional_stacked_A_gram_scalar=16*(4/9)*2.595126867271097)
Path(__file__).with_name('mixed_parity_results.json').write_text(json.dumps(summary,indent=2)+'\n');print({k:v for k,v in summary.items() if k!='orbits'});print('orbits:',[{k:v for k,v in o.items() if k!='members'} for o in orbits])
