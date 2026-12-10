#!/usr/bin/env python3
"""Enumerate extra candidate input sectors for the V57 unique B witness, no amplitude claims."""
import itertools as it,json,time
from collections import defaultdict,Counter
import orbit_gate as G
C,M,P,HERE=G.C,G.M,G.P,G.HERE
r=json.loads((HERE/'orbit_gate_results.json').read_text());t=tuple(r['output_spins']);E,B,sp=G.support(0);old=G.S|G.O|{G.anchor};wall=4;start=time.monotonic();routes=defaultdict(set)
# Exact parity and triangle/Gauss tests; tight transfer bound only for the factorized
# square-spur candidate. Conservative root-edge relaxation calculated separately.
for kind,counts in [('E',E),('B',B)]:
 for i,c in enumerate(counts):
  choices=[tuple(x for x in range(max(0,y-n),min(wall,y+n)+1) if (x-y-n)%2==0) for y,n in zip(t,c)]
  for s in it.product(*choices):
   if all(M.gd(s,v) for v in P.V):routes[kind].add(s)
oldhit={k:len(v&old) for k,v in routes.items()};assert oldhit=={'E':0,'B':1}
new=set.union(*routes.values())-old
# Quotient only the preimages, using global orbit canonical form, not a new Hilbert space count.
perms=[tuple(P.edge(g[v],g[w]) for v,w in P.E) for g in G.G]
inverse=[tuple(p.index(e) for e in range(32)) for p in perms]
cache={}
def canon(s):
 if s not in cache:
  o={tuple(s[i] for i in p) for p in inverse};q=min(o)
  for x in o:cache[x]=q
 return cache[s]
oldcanon={canon(s) for s in old};groups=defaultdict(set)
for x in new:groups[canon(x)].add(x)
assert not set(groups)&oldcanon
by={k:dict(Counter(max(s) for s in v-old)) for k,v in routes.items()};out=dict(scope='Potential preimages of one V57 B-only leakage witness; factorized square transfer bound, 2j<=4, exact Gauss multiplicity check; no new amplitudes or kernel claim.',wall2=wall,old_hits=oldhit,total_E=len(routes['E']),total_B=len(routes['B']),extra_unique_assignments=len(new),extra_global_orbits=len(groups),counts_by_max_spin2=by,extra_assignments_with_max_spin2_le2=sum(max(s)<=2 for s in new),extra_assignments_with_max_spin2_le3=sum(max(s)<=3 for s in new),extra_orbits_with_max_spin2_le2=sum(max(s)<=2 for s in groups),extra_orbits_with_max_spin2_le3=sum(max(s)<=3 for s in groups),elapsed=time.monotonic()-start)
(HERE/'inverse_gate_results.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
(HERE/'inverse_gate_candidates.json').write_text(json.dumps([dict(representative=list(s),rooted_inputs=[list(x) for x in sorted(xs)],has_E=bool(xs&routes['E']),has_B=bool(xs&routes['B'])) for s,xs in sorted(groups.items())],separators=(',',':'))+'\n')
