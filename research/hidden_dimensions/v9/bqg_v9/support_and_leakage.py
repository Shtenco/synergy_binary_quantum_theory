"""Exact spin support audit of the V8/V9 one-ray adjacent-square repair.
Only potential E/B rows are counted, not nonzero amplitudes.
"""
import itertools as it,collections as co,json,functools as ft
from pathlib import Path
import scan_high_layers as s
H=Path(__file__).resolve().parent;P=s.P
q0=frozenset(s.q1);allhalf=(1,)*32
selected=[frozenset(P.edge(x,y) for x,y in [(v,v^a),(v^a,v^a^b),(v^a^b,v^b),(v^b,v)]) for v,a,b in [(0,1,2),(4,1,2),(8,1,4),(2,4,8)]]
assert all(not a&b for a,b in it.combinations(selected,2))
root_squares=[(q,tuple(s.edges(q))) for q in it.combinations((1,2,4,8),2)]
cochain=[(v&((v^w)-1)).bit_count()%2 for v,w in P.E]
def grade(t):return sum(x*y for x,y in zip(t,cochain))%2
@ft.lru_cache(None)
def admissible_local(t):
 # sort labels and check intersection of pair angular momenta
 a,b,c,d=sorted(t);return ((a+b+c+d)%2==0 and d<=a+b+c)
@ft.lru_cache(None)
def admissible(t):return all(admissible_local(P.local(t,v)) for v in range(16))
def sourcegroups(n):
 result=[]
 for i,(pat,q) in enumerate(s.groups):
  e=s.edges(q);t=s.target(n,pat);ix=s.q1.index(e[0]);partner=list(pat);partner[ix]=2-partner[ix];partner=tuple(partner)
  frozen=[pat[j] for j,k in enumerate(s.q1) if k not in e];assert set(frozen)=={0,2}
  src=[]
  for vals in it.product((0,2),repeat=3):
   z=list(t)
   for k,v in zip(e,(2*n-1,)+vals):z[k]=v
   z=tuple(z);assert grade(z)==grade(allhalf) and admissible(z);src.append(z)
  result.append((i,q,pat,partner,src))
 assert len(set(z for _,_,_,_,src in result for z in src))==64
 return result

def Eoutputs(t):
 for q,e in root_squares:
  for d in it.product((-1,1),repeat=4):
   z=list(t)
   for k,a in zip(e,d):z[k]+=a
   if min(z)<0:continue
   z=tuple(z)
   if admissible(z):yield q,z

def Boutputs(t):
 # A two-square support bound, including repeated square and both shifts.
 for (_,e),(_,f) in it.combinations_with_replacement(root_squares,2):
  ee=set(e);ff=set(f);u=sorted(ee|ff);ds=[(-2,0,2) if k in ee&ff else (-1,1) for k in u]
  for d in it.product(*ds):
   z=list(t)
   for k,a in zip(u,d):z[k]+=a
   if min(z)<0:continue
   z=tuple(z)
   if admissible(z):yield z

def check(n):
 groups=sourcegroups(n);src=[z for _,_,_,_,ss in groups for z in ss];uniform=s.r.spin(2*n-1)
 # All selected mixed rows of this root. The parity difference is exactly
 # the repair square, and the three unchanged q0 edges include both levels.
 selected_rows={s.target(n,pat):pat for pat in s.patterns}
 support_checks=0
 for i,q,pat,partner,ss in groups:
  for z in ss:
   hits={selected_rows[t] for q1,t in Eoutputs(z) if t in selected_rows};assert hits=={pat,partner};support_checks+=1
   # For any m, a q0 uniform target is excluded because the other three
   # q0 labels must stay unchanged under the unique parity-selected q'.
   assert len({z[k] for k in q0-set(s.edges(q))})==2
   # n>=2: at least one such label is >=4 and is outside every other
   # selected square. Its target value there is 1, so E cannot reach it.
   if n>=2:assert max(z[k] for k in q0-set(s.edges(q)))>=4
   else:
    # finite V8 boundary, all possibly reachable uniform labels.
    for e in selected:
     for m in range(0,4,2):
      t=tuple(m if k in e else 1 for k in range(32));df={k for k,(a,b) in enumerate(zip(z,t)) if (a-b)%2}
      if any(df==set(s.edges(q1)) for q1 in it.combinations((1,2,4,8),2)):assert not all(abs(a-b)==(k in df) for k,(a,b) in enumerate(zip(z,t)))
 # all correction sectors at n and the original ray produce these E/B rows.
 E=set(t for z in src+[uniform] for _,t in Eoutputs(z));B=set(t for z in src+[uniform] for t in Boutputs(z));assert all(grade(t)!=grade(allhalf) for t in E);assert all(grade(t)==grade(allhalf) for t in B)
 uniform_targets={tuple(m if k in q0 else 1 for k in range(32)) for m in (2*n-2,2*n)}
 # Count preimages from the full proposed ansatz at high n, including neighboring layers.
 # For n>=4 the q0 low and high unchanged labels imply that any repair input
 # reaching these outputs belongs to n-1,n,n+1. Other selected rays have
 # spin 1 on q0, whereas all four output q0 labels are >=2n-3.
 unique=co.defaultdict(list)
 if n>=4:
  pre=co.defaultdict(set)
  for m in (n-1,n,n+1):
   for z in [x for _,_,_,_,ss in sourcegroups(m) for x in ss]+[s.r.spin(2*m-1)]:
    for q,t in Eoutputs(z):pre[t].add((z,q))
  for z in src:
   for q,t in Eoutputs(z):
    if len(pre[t])==1 and t not in selected_rows and t not in uniform_targets:unique[z].append((q,t))
  # Verify all candidate witness targets have the required two extremes on q0.
  for z,rows in unique.items():
   for q,t in rows:
    assert min(t[k] for k in q0)>=2*n-3 and max(t[k] for k in q0)>=2*n-1
    assert min(t[k] for k in q0)<=2*n-1 and max(t[k] for k in q0)<=2*n+1
 # serialize witnesses (support only)
 return dict(n=n,sources=len(src),selected_mixed_support_checks=support_checks,E_potential_rows=len(E),E_outside_selected_16=len(E-set(selected_rows)-uniform_targets),B_potential_rows=len(B),grade_separation=True,repair_sources_with_unique_unselected_E_row=len(unique),unique_witness_rows=sum(map(len,unique.values())),witnesses=[{'source':list(z),'rows':[{'q':list(q),'target':list(t)} for q,t in rows]} for z,rows in unique.items()])
if __name__=='__main__':
 import sys
 ns=[int(x) for x in sys.argv[1:]] or [4,5];rows=[]
 for n in ns:
  x=check(n);rows.append(x);print({k:v for k,v in x.items() if k!='witnesses'},flush=True)
 (H/'support_leakage_results.json').write_text(json.dumps({'scope':__doc__,'rows':rows},indent=2)+'\n')
