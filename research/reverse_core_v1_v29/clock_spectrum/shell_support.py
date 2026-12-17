"""Exact support, no pruning by amplitude values."""
from pathlib import Path
assert __debug__
src=Path(__file__).with_name('GramBound').joinpath('check.py').read_text()
exec(src[:src.index('records=[]')])
anchor=bytes([1]*32)
T={bytes(1+(j in p)+(j in q) for j in range(32)) for faces in squares for p,q in it.combinations(faces,2) if len(set(p)&set(q))==1}
assert len(T)==96 and T==images(min(T))
x=min(T)
seen=set();rows=[];low=[]
for v in range(16):
    for y in candidates(x,v):
        if max(y)>2 or not dim(y):continue
        if max(y)<=1:
            assert y==anchor
            low.append(v);continue
        # Root translation to 0. Remaining group is S4.
        z=bytes(y[edge(i^v,j^v)] for i,j in pairs)
        if z in seen:continue
        orbit={bytes(map(z.__getitem__,g)) for g in group[:24]}
        seen.update(orbit)
        rows.append((dim(y),len(orbit),''.join(map(str,min(orbit)))))
assert len(low)==2
def cost(row):
    size,length,word=row
    z=bytes(map(int,word))
    dims=[]
    for l in legs:
        a,b,c,d=sorted(z[i] for i in l)
        dims.append(1+(a+b-max(b-a,d-c))//2)
    assert math.prod(dims)==size
    bounds=[]
    for p,g in zip(it.permutations(axes),group[:24]):
        if bytes(map(z.__getitem__,g))!=z:continue
        vmap=[sum(p[i] for i in range(4) if v>>i&1) for v in range(16)]
        rest=set(range(16));cap=1
        while rest:
            v=min(rest);cap*=dims[v]
            while v in rest:
                rest.remove(v)
                assert dims[v]==dims[vmap[v]]
                v=vmap[v]
        bounds.append(cap)
    assert length*len(bounds)==24
    return sum(bounds)//len(bounds)
rows=sorted((cost(r),*r) for r in rows)
print('targets',len(T),'anchor roots per target',len(low))
print('possible shell-2 root-pattern orbits',len(rows),'root-pattern pairs',len(seen)*16)
print('costs', [r[0] for r in rows[:30]])
s=0;chosen=[]
for cost0,d,l,z in rows:
    if s+cost0<=13648-2297:
        s+=cost0;chosen.append(z)
print('additional orbits',len(chosen),'dimension at most',s,'remaining at least',13648-s)
print('fixed frame first losses at most',list(it.accumulate(r[0] for r in rows[:7])))
Path('shell2.json').write_text(json.dumps(dict(fields=['invariant_upper_bound','fiber_dimension','orbit_size_at_root_zero','representative'],possible=rows,selected=chosen),indent=1)+'\n')
