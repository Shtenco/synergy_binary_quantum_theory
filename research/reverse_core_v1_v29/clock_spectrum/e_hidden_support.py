from remote import *
import functools as ft
from fractions import Fraction
def normroot(y,v):
 return bytes(y[edge(i^v,j^v)] for i,j in pairs)
@ft.lru_cache(None)
def im(s,root):
 gs=group[:24] if root else group
 return {bytes(map(s.__getitem__,g)) for g in gs}
rr={y for v,y in piv if v==0}
reps=sorted({min(im(y,True)) for y in rr})
print('row orbits',len(reps),[(max(y),len(im(y,True))) for y in reps],flush=True)
# For each orbit of row and source, count outgoing incidence per source.
# Build all sources at relative root 0, then account for simultaneous row permutation.
inc=Counter();selected={}
for i,y in enumerate(reps):
 for z in sorted(candidates(y,0)):
    if z in direct or z in sources or not dim(z) or match(z):continue
    o=min(im(z,False))
    inc[o]+=16*len(im(y,True))
    selected.setdefault(o,[]).append((i,z))
print('candidate source orbits',len(inc),flush=True)
private=[];count=Counter()
for o,n in inc.items():
 assert n%len(im(o,False))==0
 h=n//len(im(o,False))
 if len({i for i,z in selected[o]})!=1:continue
 assert len(selected[o])>=1
 i,z=selected[o][0];y=reps[i]
 p={k for k in range(32) if z[k]!=y[k]}
 fs=[set(f) for f in squares[0]]
 # E transitions always have exactly 4 changed edges.
 if p not in fs or not all(abs(z[k]-y[k])==1 for k in p):continue
 assert all(p!=a^b for a,b in it.combinations_with_replacement(fs,2))
 vertices=set(v for k in p for v in pairs[k])
 def dact(s):return math.prod(localdim([s[k] for k in legs[v]]) for v in vertices)
 def localdim(z):
    a,b,c,d=sorted(z);return 0 if sum(z)%2 else max(0,1+(a+b-max(b-a,d-c))//2)
 a,b=dact(z),dact(y)
 private.append((h,i,''.join(map(str,z)),''.join(map(str,y)),tuple(sorted(p)),a,b))
 count[i]+=1
print('private E classes',len(private),count)
print('private E total',len(private))
Path('e_hidden_support.json').write_text(json.dumps(sorted(private),indent=1)+'\n')
