import itertools as it,json, pathlib, collections, numpy as np
D=pathlib.Path(__file__).parent/'deps';m=json.loads((D/'bqg_work59/bqg_v59/anchor_E_results.json').read_text())['maps'];a=[tuple(x['source']) for x in m if x['square']==[4,8]]
E=sorted((v,v^d) for v in range(16) for d in (1,2,4,8) if v<(v^d)); ei={e:i for i,e in enumerate(E)}
def edge(v,w):return ei[tuple(sorted((v,w)))]
def sq(v,a,b):return frozenset(edge(x,y) for x,y in [(v,v^a),(v^a,v^a^b),(v^a^b,v^b),(v^b,v)])
Q=list(it.combinations((1,2,4,8),2));ss={(v,q):sq(v,*q) for v in range(16) for q in Q}; t={k:tuple(2 if i in q else 1 for i in range(32)) for k,q in ss.items()};
def move(s,p,v):
 def f(x):return v^sum(((x>>i)&1)<<p[i] for i in range(4))
 y=[0]*32
 for (x,w),z in zip(E,s):y[edge(f(x),f(w))]=z
 return tuple(y)
sources=collections.defaultdict(set)
for v,q in ss:
 p=tuple([int(np.log2(x)) for x in q]+[i for i in range(4) if (1<<i) not in q]); assert move(t[0,(1,2)],p,v)==t[v,q]
 for s in a:sources[move(s,p,v)].add((v,q))
# actual support across target rows
checks=0; mismatch=[]
for s,expected in sources.items():
 actual=set()
 for k,tt in t.items():
  diff=frozenset(i for i,(x,y) in enumerate(zip(s,tt)) if x!=y)
  if len(diff)==4 and all(abs(s[i]-tt[i])==1 for i in diff) and any(ss[k[0],q]==diff for q in Q):actual.add(k)
  checks+=1
 if actual!=expected:mismatch.append((s,expected,actual))
print('sources',len(sources),'expected groups',collections.Counter(map(len,sources.values())),'checks',checks,'mismatch',len(mismatch));print(mismatch[:2])
