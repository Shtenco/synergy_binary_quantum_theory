from remote import *
import functools as ft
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
 if h!=1:continue
 assert len(selected[o])>=1
 i,z=selected[o][0];y=reps[i]
 p={k for k in range(32) if z[k]!=y[k]}
 fs=[set(f) for f in squares[0]]
 # E transitions always have exactly 4 changed edges.
 ms=[(j,k) for j,k in it.combinations_with_replacement(range(6),2) if all(abs(z[l]-y[l]) in ((2,) if l in fs[j]&fs[k] else (1,) if l in fs[j]^fs[k] else (0,)) for l in range(32))]
 if len(ms)!=1:continue
 j,k=ms[0]
 # Exclude if E also possible or other KKV paths with a shared edge unchanged.
 if any(p==f and all(abs(z[l]-y[l])==1 for l in p) for f in fs):continue
 if sum(all(abs(z[l]-y[l]) in ((0,2) if l in fs[a]&fs[b] else (1,) if l in fs[a]^fs[b] else (0,)) for l in range(32)) for a,b in it.combinations_with_replacement(range(6),2))!=1:continue
 vertices=set(v for l in fs[j]|fs[k] for v in pairs[l])
 def dact(s):return math.prod(localdim([s[k] for k in legs[v]]) for v in vertices)
 def localdim(z):
    a,b,c,d=sorted(z);return 0 if sum(z)%2 else max(0,1+(a+b-max(b-a,d-c))//2)
 a,b=dact(z),dact(y)
 private.append((i,''.join(map(str,z)),''.join(map(str,y)),(j,k),a,b))
 count[i]+=1
print('private KKV classes',len(private),count)
print('dimension sufficient candidates',sum(a>=b for i,z,y,q,a,b in private))
print('private source configs',sum(len(im(bytes(map(int,z)),False)) for i,z,y,q,a,b in private))
print('row coverage',sum(16*len(im(y,True)) for y in reps if reps.index(y) in count))
print('config counts by maximum label',sorted(Counter(max(map(int,z)) for i,z,y,q,a,b in private).items()))
Path('private_kkv.json').write_text(json.dumps(sorted(private),separators=(',',':'))+'\n')
