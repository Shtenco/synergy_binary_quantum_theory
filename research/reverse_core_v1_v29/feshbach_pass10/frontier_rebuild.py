#!/usr/bin/env python3
"""Independent exact Q4 necessary-support/character reconstruction.
Source conventions: OMEGA III/IV/VII reports, original V1-V29 Q4.
Not a nonzero-amplitude or Gram certificate.
"""
from itertools import permutations,product,combinations
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json,math
AX=(1,2,4,8); V=tuple(range(16)); ED=tuple((v,v^a) for v in V for a in AX if v<v^a); ED=tuple(sorted(ED)); IDX={e:i for i,e in enumerate(ED)}
def edge(v,w):return IDX[min(v,w),max(v,w)]
N={v:tuple(sorted(v^a for a in AX)) for v in V}; INC=[tuple(edge(v,w) for w in N[v]) for v in V]
QS={q:frozenset(edge(v,v^a) for v in (0,*q,q[0]^q[1]) for a in q) for q in combinations(AX,2)}
E=[tuple(int(i in q) for i in range(32)) for q in QS.values()]; K=[tuple(a+b for a,b in zip(E[i],E[j])) for i in range(6) for j in range(i,6)]
S=(1,)*32
@lru_cache(None)
def local_dim(s):
 a,b,c,d=s
 return len(set(range(abs(a-b),a+b+1,2)) & set(range(abs(c-d),c+d+1,2)))
def dim(s):return math.prod(local_dim(tuple(s[i] for i in inc)) for inc in INC)
def outputs(s,op):
 indices=[i for i,x in enumerate(op) if x]
 for vals in product(*(range(max(0,s[i]-op[i])+((s[i]-op[i])%2 if s[i]<op[i] else 0),s[i]+op[i]+1,2) for i in indices)):
  v=list(s)
  for i,x in zip(indices,vals):v[i]=x
  t=tuple(v)
  if dim(t):yield t

def cycles(p):
 todo=set(range(len(p)));z=[]
 while todo:
  i=min(todo);c=[]
  while i in todo:todo.remove(i);c.append(i);i=p[i]
  z.append(tuple(c))
 return z
@lru_cache(None)
def local_char(spins,perm):
 counts=Counter({0:1})
 for cyc in cycles(perm):
  j=spins[cyc[0]];assert all(spins[k]==j for k in cyc);new=Counter()
  for w,c in counts.items():
   for m in range(-j,j+1,2):new[w+len(cyc)*m]+=c
  counts=new
 return counts[0]-counts[2]
def trace(s,g):
 assert all(s[edge(g[v],g[w])]==s[i] for i,(v,w) in enumerate(ED));result=1
 for cyc in cycles(g):
  v=cyc[0];pp=[]
  for w in N[v]:
   y=w
   for _ in cyc:y=g[y]
   pp.append(N[v].index(y))
  sp=tuple(s[edge(v,w)] for w in N[v]);result*=local_char(sp,tuple(pp))
 return result*(-1)**sum(s[i] for i,(v,w) in enumerate(ED) if g[v]>g[w])
def group():
 for t,p in product(V,permutations(AX)):
  g=tuple(t^sum(p[i] for i,b in enumerate(AX) if v&b) for v in V)
  sg=(-1)**sum(p[i]>p[j] for i,j in combinations(range(4),2))
  idx=tuple(edge(g[v],g[w]) for v,w in ED);inv=tuple(idx.index(i) for i in range(32))
  yield t,g,sg,inv

def main():
 eg={s for op in E for s in outputs(S,op)}; kg={s for op in K for s in outputs(S,op)}; targets=eg|kg
 print('root targets E KKV overlap union',len(eg),len(kg),len(eg&kg),len(targets),flush=True)
 G=list(group());P=[(g,sg,inv) for t,g,sg,inv in G if t==0]; left=set(targets);rows=[]
 while left:
  s=min(left);orb={tuple(s[i] for i in inv) for g,sg,inv in P};assert orb<=targets;left-=orb
  st=[(g,sg) for g,sg,inv in P if tuple(s[i] for i in inv)==s]
  signed=[trace(s,g)*sg for g,sg in st];assert len(st)*len(orb)==24 and sum(signed)%len(st)==0
  rows.append(dict(id=len(rows),target=''.join(map(str,s)),orbit_size=len(orb)*16,local_dim=dim(s),output_dim=dim(s)*len(orb)*16,invariant_dim=sum(signed)//len(st),signed_characters=signed,kind='E' if s in eg else 'KKV'))
 anchor=sum(trace(S,g) for t,g,sg,inv in G)//384;signedroot=sum(trace(S,g)*sg*sum(v==g[v] for v in V) for t,g,sg,inv in G)//384
 result=dict(orbits=len(rows),root_targets=len(targets),root_target_rows=16*len(targets),output_dim=sum(r['output_dim'] for r in rows),invariant_dim=sum(r['invariant_dim'] for r in rows),anchor_invariant_dim=anchor,signed_root_anchor_invariant_dim=signedroot,rows=rows)
 print({k:v for k,v in result.items() if k!='rows'})
 print('first orbit dimensions',[(r['id'],r['target'],r['invariant_dim'],r['output_dim']) for r in rows[:8]])
 Path(__file__).with_name('FRONTIER_REBUILT.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
