"""Exact row-orbit incidence for safe sources with E paths, allowing closed row 8."""
from remote import *
import functools as ft
@ft.lru_cache(None)
def im(s,root):
 return {bytes(map(s.__getitem__,g)) for g in (group[:24] if root else group)}
rr={y for v,y in piv if v==0}
reps=sorted({min(im(y,True)) for y in rr})
def epath(z,y):
 p={k for k in range(32) if z[k]!=y[k]}
 return next((j for j,f in enumerate(squares[0]) if p==set(f) and all(abs(z[k]-y[k])==1 for k in p)),None)
# Include all safe E sources (including the 288 old ones), but exclude direct clock support.
E={}
for i,y in enumerate(reps):
 for z in sorted(set(steps(y,0))):
    if z in direct or not dim(z) or match(z):continue
    o=min(im(z,False));E.setdefault(o,[])
for i,y in enumerate(reps):
 for z in sorted(candidates(y,0)):
    if z in direct or not dim(z) or match(z):continue
    o=min(im(z,False))
    if o in E:E[o].append((i,z,epath(z,y)))
data=[]
for o,es in sorted(E.items()):
 links=Counter(i for i,z,q in es)
 hits={i:16*len(im(reps[i],True))*n//len(im(o,False)) for i,n in links.items()}
 assert all(hits[i]*len(im(o,False))==16*len(im(reps[i],True))*n for i,n in links.items())
 data.append(dict(source=''.join(map(str,o)),orbit=len(im(o,False)),hits=hits,
    entries=[(i,''.join(map(str,z)),q) for i,z,q in es]))
print('safe E source orbits',len(data))
for i,y in enumerate(reps):
 print('row',i,'hits',sum(i in a['hits'] for a in data),'single target modulo 8',sum(i in a['hits'] and set(a['hits'])<={i,8} and all(j!=i or q is not None for j,z,q in a['entries']) for a in data),'one per source',sum(a['hits'].get(i)==1 and set(a['hits'])<={i,8} and all(j!=i or q is not None for j,z,q in a['entries']) for a in data))
Path('peel_support.json').write_text(json.dumps(dict(reps=[''.join(map(str,y)) for y in reps],data=data),separators=(',',':'))+'\n')
