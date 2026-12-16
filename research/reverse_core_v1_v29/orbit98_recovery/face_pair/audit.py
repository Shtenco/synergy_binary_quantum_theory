"""Compute exact selection rules on the 118-orbit frontier."""
import sys,json,itertools as it,collections,functools as ft,math,collections as co
sys.path.insert(0,sys.argv[1])
import frontier as f
from all_root_support import translate
from pathlib import Path
gram=json.loads(Path(sys.argv[2]).read_text())
plan=json.loads(Path(sys.argv[3]).read_text())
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
P=[]
for p in it.permutations(f.AX):
 g=[sum(p[i] for i in range(4) if v>>i&1) for v in f.V]
 P.append([f.edge(g[x],g[y]) for x,y in f.ED])
def images(s):return {tuple(s[i] for i in p) for p in P}
def rep(s):return min(images(s))
O=set(f.outputs((1,)*32,list(f.EOP.values())+f.BOP))
reps=sorted(set(map(rep,O)))
def canon(s):return min(rep(translate(s,v)) for v in f.V)
rev={y:i for i,t in enumerate(reps) for y in images(t)}
ALL=list(f.EOP.values())+f.BOP
def index(op):
 d=collections.defaultdict(list)
 outside=tuple(i for i in range(32) if i not in dict(op))
 for t in O:d[bytes(t[i] for i in outside)].append(t)
 return d,outside
ix=[index(op) for op in ALL]
def links(s):
 for v in f.V:
  x=translate(s,v)
  for op,(tab,out) in zip(ALL,ix):
   for y in tab.get(bytes(x[i] for i in out),[]):
    if all(y[i]-x[i] in ds for i,ds in op):yield rev[y],v,f.key(y)
assert len(O)==1955 and len(reps)==118 and rep(f.parse(gram['target']))==reps[98]
seeds={canon(s):s for s in sorted(set(f.outputs(reps[98],ALL)))}
hits={k:sorted(set(links(s))) for k,s in seeds.items()}
def rows(k):return {r for r,v,t in hits[k]}
old={x['row'] for x in plan['stages']}
affected={x['row']:sum(canon(f.parse(s)) in hits for s,q in x['sources']) for x in plan['stages']}
input98={b['token'][:16]:sorted(rows(canon(f.parse(b['source'])))) for b in gram['blocks']}
faces={}
for j in range(2,6):
    s=tuple(j if i in f.QS[(4,8)] else 1 for i in range(32))
    faces[j]=dict(input=character(s,False),label=f.key(s))
    if j<4:faces[j]['output']=character(s,True)
    if j>=4:
        h=sorted(set(links(s)))
        assert all(v in (0,4,8,12) for r,v,t in h)
        faces[j]['hits']=[r for r,v,t in h]
assert faces[4]['hits']==[98]*4+[104]*4 and faces[5]['hits']==[104]*4
assert len(hits)==476
print(json.dumps(dict(inputs=len(hits),min_rows=min(map(len,hits.values())),
    min_orbits=min(len(rows(k)) for k in hits),private=sum(rows(k)=={98} for k in hits),
    only_98_104=[f.key(k) for k in hits if rows(k)<={98,104}],
    no_old_hits=sum(not old.intersection(rows(k)) for k in hits),
    plan_stages=len(old),affected_stages=sum(x>0 for x in affected.values()),
    affected_source_occurrences=sum(affected.values()),faces=faces,gram98_support=input98),indent=2))
