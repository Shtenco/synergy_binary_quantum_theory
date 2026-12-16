"""Q4 singlet character adapted from orbit98_recovery/face_pair/audit.py."""
import sys,json,itertools as it,collections,functools as ft,math,collections as co
sys.path.insert(0,sys.argv[1])
import frontier as f
from all_root_support import translate
from pathlib import Path
G=f;AX=f.AX;V=f.V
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

def character(s,root):
    terms=[trace(s,g)*(sg if root else 1) for g,sg in groups if (not root or g[0]==0) and all(s[i]==s[G.edge(g[v],g[w])] for i,(v,w) in enumerate(G.ED))]
    assert sum(terms)%len(terms)==0
    return dict(stabilizer=len(terms),orbit=384//len(terms),dim=sum(terms)//len(terms))
count=co.Counter();dims=co.Counter()
for row in Path(__file__).with_name("pivots.txt").read_text().splitlines():
    k,label,*_=row.split()
    x=f.parse(label)
    d=character(x,False)
    count[max(x)]+=d['dim']
    dims[max(x)]+=d['orbit']*f.dim(x)
    if min(x)==max(x)==1:assert d['dim']==243
assert sum(dims.values())==2275557376
print(json.dumps(dict(invariant_dimensions=dict(sorted(count.items())),invariant_total=sum(count.values()),
               ordinary_total=sum(dims.values())),indent=2))
