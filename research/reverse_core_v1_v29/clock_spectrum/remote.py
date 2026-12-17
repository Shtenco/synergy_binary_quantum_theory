from pathlib import Path
exec(Path('shell_support.py').read_text().split('x=min(T)')[0])
ops=[]
for v in range(16):
 fs=[set(f) for f in squares[v]]
 for p in fs:ops.append((v,p,set()))
 for p,q in it.combinations_with_replacement(fs,2):ops.append((v,p^q,p&q))
def match(z):
 a={i for i,x in enumerate(z) if x==3}
 b={i for i,x in enumerate(z) if x==4}
 return [(v,p,q) for v,p,q in ops if b<=q and a<=p|q]
x=min(T)
direct=set().union(*(candidates(anchor,v) for v in range(16)))
direct={y for y in direct if dim(y)}
assert len(direct)==19497
def pivots(t):
 for v in range(16):
  for p in squares[v]:
   if any(t[i]!=1 for u in range(16) if set(legs[u])&set(p) for i in legs[u]):continue
   y=bytes(2 if i in p else t[i] for i in range(32))
   yield v,y,p
piv={(v,y):t for t in T for v,y,p in pivots(t)}
assert len(piv)==2688
assert len(direct)==19497
sources={}
for (v,y),t in piv.items():
 z=bytes(3 if a!=b else a for a,b in zip(t,y))
 assert sources.setdefault(z,(y,t))==(y,t)
assert len(sources)==672 and not direct.intersection(sources)
safe={z for z in sources if not match(z)}
assert len(safe)==288
stats=Counter();ext=set()
for v,y,p in pivots(x):
 a={u for u in candidates(y,v) if dim(u)}
 assert a&direct=={x}
 z=bytes(3 if k in p else j for k,j in enumerate(x))
 assert a&sources.keys()=={z} and dim(z)==dim(x)==dim(y)==65536
 ext.update(a-direct-sources.keys())
 stats[z in safe]+=1
ff={frozenset(i for e in p for i in pairs[e]) for v,y,p in pivots(x)}
degrees=[sum(len(f&g)==2 for g in ff) for f in ff]
assert len(ff)==7 and sum(degrees)==28 and max(degrees)==5
assert stats[True]==12
print('direct',len(direct),'targets',len(T),'root rows',len(piv))
print('source sectors',len(sources),'certified invisible to layers 1,2',len(safe))
print('face degrees',sorted(degrees),'adjacent pairs',sum(degrees)//2)
print('other candidate sources per target',len(ext),'layers',sorted(Counter(max(z) for z in ext).items()))
