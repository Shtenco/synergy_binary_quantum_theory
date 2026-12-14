#!/usr/bin/env python3
"""Exact signed invariant character dimensions on original Q4 frontier.
Requires the original frontier.py and OMEGA IV orbit representative ledger,
and OMEGA VI selected-order summary in the local reproducibility package.
Counts are not amplitude rank certificates.
"""
import itertools as it,math,sys,json,functools as ft,collections as co,argparse
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('original_source');p.add_argument('frontier_json');p.add_argument('previous_summary');p.add_argument('--output',default='INVARIANT_DIMENSIONS.json');a=p.parse_args()
sys.path.insert(0,a.original_source);import frontier as G
AX=(1,2,4,8);V=tuple(range(16));S=(1,)*32
rows=json.load(open(a.frontier_json))['rows'];selected=set(json.load(open(a.previous_summary))['simultaneous']['order'])
def cycles(p):
 todo=set(range(len(p)));z=[]
 while todo:
  i=min(todo);c=[]
  while i in todo:todo.remove(i);c.append(i);i=p[i]
  z.append(tuple(c))
 return z
@ft.lru_cache(None)
def local_char(spins,perm):
 counts=co.Counter({0:1})
 for cyc in cycles(perm):
  j=spins[cyc[0]];assert all(spins[k]==j for k in cyc);new=co.Counter()
  for w,c in counts.items():
   for m in range(-j,j+1,2):new[w+len(cyc)*m]+=c
  counts=new
 return counts[0]-counts[2]
N={v:tuple(sorted(v^a for a in AX)) for v in V}
def trace(s,g):
 assert all(s[G.edge(g[v],g[w])]==s[i] for i,(v,w) in enumerate(G.ED));result=1
 for cyc in cycles(g):
  v=cyc[0];pp=[]
  for w in N[v]:
   y=w
   for _ in cyc:y=g[y]
   pp.append(N[v].index(y))
  sp=tuple(s[G.edge(v,w)] for w in N[v]);result*=local_char(sp,tuple(pp))
 return result*(-1)**sum(s[i] for i,(v,w) in enumerate(G.ED) if g[v]>g[w])
perms=[];groups=[]
for t,p in it.product(V,it.permutations(AX)):
 g=tuple(t^sum(p[i] for i,b in enumerate(AX) if v&b) for v in V);sg=(-1)**sum(p[i]>p[j] for i,j in it.combinations(range(4),2));groups.append((g,sg))
 if t==0:perms.append((g,sg))
anchor=sum(trace(S,g) for g,sg in groups)
signedroot=sum(trace(S,g)*sg*sum(v==g[v] for v in V) for g,sg in groups)
assert anchor==243*384 and signedroot==2864*384
out=[]
for r in rows:
 s=G.parse(r['target']);st=[(g,sg) for g,sg in perms if all(s[i]==s[G.edge(g[v],g[w])] for i,(v,w) in enumerate(G.ED))];assert len(st)*r['orbit_size']==384
 tr=[trace(s,g) for g,sg in st];signed=[trace(s,g)*sg for g,sg in st]
 assert sum(signed)%len(st)==0 and sum(signed)>=0
 out.append({'id':r['id'],'stabilizer_order':len(st),'signed_characters':signed,'invariant_dim':sum(signed)//len(st),'selected':r['id'] in selected})
res={'anchor_invariant_dim':anchor//384,'signed_root_anchor_invariant_dim':signedroot//384,'invariant_output_dim':sum(x['invariant_dim'] for x in out),'selected_invariant_output_dim':sum(x['invariant_dim'] for x in out if x['selected']),'remaining_invariant_output_dim':sum(x['invariant_dim'] for x in out if not x['selected']),'rows':out}
assert len(out)==118 and (res['invariant_output_dim'],res['selected_invariant_output_dim'],res['remaining_invariant_output_dim'])==(497800,395576,102224)
Path(a.output).write_text(json.dumps(res,indent=2)+'\n')
print({k:v for k,v in res.items() if k!='rows'})
