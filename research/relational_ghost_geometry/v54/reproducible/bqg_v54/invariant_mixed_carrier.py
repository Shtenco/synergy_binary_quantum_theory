#!/usr/bin/env python3
"""Exact Burnside dimensions on four minimal mixed-spin parity orbits.
Uses spin character traces on local Gauss spaces; no physical H computation.
"""
import itertools as it,json,math
from collections import Counter
from pathlib import Path
HERE=Path(__file__).resolve().parent
V=range(16);E=tuple(sorted((v,v^(1<<a)) for v in V for a in range(4) if not(v>>a&1)));IX={e:i for i,e in enumerate(E)};F=(1<<32)-1
def edge(a,b):return IX[tuple(sorted((a,b))) ]
def cycles(p):
 seen=set();out=[]
 for i in range(len(p)):
  if i in seen:continue
  c=[];j=i
  while j not in seen:seen.add(j);c.append(j);j=p[j]
  out.append(c)
 return out
def powp(p,n):
 q=tuple(range(len(p)))
 for _ in range(n):q=tuple(p[i] for i in q)
 return q
def local_trace(s,p):
 assert all(s[i]==s[p[i]] for i in range(4));z=Counter({0:1})
 for c in cycles(p):
  y=Counter()
  for m in range(-s[c[0]],s[c[0]]+1,2):
   for k,n in z.items():y[k+len(c)*m]+=n
  z=y
 return z[0]-z[2]
def loc(mask,v):return tuple(1 if mask>>edge(v,v^(1<<a))&1 else 2 for a in range(4))
G=[]
for p in it.permutations(range(4)):
 for t in V:G.append((p,tuple(t^sum(((v>>a)&1)<<p[a] for a in range(4)) for v in V)))
def transform(mask,q):return sum(1<<edge(q[a],q[b]) for i,(a,b) in enumerate(E) if mask>>i&1)
def audit(mask):
 H=[(p,q) for p,q in G if transform(mask,q)==mask];hist=Counter();histpos=Counter();sn=0;sp=0
 for p,q in H:
  sg=(-1)**sum(q[a]>q[b] and (mask>>i)&1 for i,(a,b) in enumerate(E));assert sg==1
  tr=sg;tp=sg
  for c in cycles(q):
   s=loc(mask,c[0]);r=powp(p,len(c));v=local_trace(s,r);tr*=v;tp*=v-int(s==(2,2,2,2))
  sn+=tr;sp+=tp;hist[tr]+=1;histpos[tp]+=1
 assert sn%len(H)==0 and sp%len(H)==0
 return dict(stabilizer_order=len(H),orbit_size=384//len(H),invariant_dimension=sn//len(H),positive_volume_invariant_dimension=sp//len(H),character_sum=sn,positive_volume_character_sum=sp,trace_histogram=dict(hist),positive_trace_histogram=dict(histpos))
a=audit(F);assert a['invariant_dimension']==a['positive_volume_invariant_dimension']==243
# Four spin-1 invariant tensors are exactly the three metric pairings;
# their S4 permutation representation has no sign irrep, and the Q zero line is trivial.
for p in it.permutations(range(4)):
 pairs=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
 def canon(q):return tuple(sorted(tuple(sorted(x)) for x in q))
 assert local_trace((2,2,2,2),p)==sum(canon([[p[x] for x in y] for y in r])==r for r in pairs)
rows=[];source=json.loads((HERE/'mixed_parity_results.json').read_text())
for o in source['orbits']:
 r=audit(o['representative']);assert r['orbit_size']==o['size'];rows.append(dict(representative=o['representative'],odd_edges=o['odd_edges'],**r))
out=dict(scope='Exact invariant dimensions on minimal nonzero spin parity orbits (fixed Q4); not physical kernel. Positive-volume rank uses spin-1 local zero line trivial under S4.',all_half_control=a,orbits=rows,total_invariant_dimension=sum(r['invariant_dimension'] for r in rows),total_positive_volume_invariant_dimension=sum(r['positive_volume_invariant_dimension'] for r in rows))
(HERE/'invariant_mixed_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
