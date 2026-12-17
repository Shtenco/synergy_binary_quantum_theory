"""Independent verifier. Standard library only. Arguments: face_pair directory."""
import sys,json,itertools as it,math
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
assert __debug__
axes=(1,2,4,8)
pairs=sorted((v,v+a) for v in range(16) for a in axes if not v&a)
def edge(v,w):return pairs.index(tuple(sorted((v,w))))
def square(v,a,b):return (edge(v,v^a),edge(v,v^b),edge(v^a,v^a^b),edge(v^b,v^a^b))
squares=[[square(v,a,b) for a,b in it.combinations(axes,2)] for v in range(16)]
legs=[[edge(v,v^a) for a in axes] for v in range(16)]
def dim(x):
    n=1
    for row in legs:
        a,b,c,d=sorted(x[i] for i in row)
        if (a+b+c+d)%2:return 0
        n*=max(0,(a+b-max(b-a,d-c))//2+1)
    return n
def maps():
    for t,p in it.product(range(16),it.permutations(axes)):
        g=[t^sum(p[i] for i in range(4) if v>>i&1) for v in range(16)]
        yield tuple(edge(g[v],g[w]) for v,w in pairs)
group=list(maps())
def images(x):return {bytes(map(x.__getitem__,p)) for p in group}
# Reverse moves by two ordered fundamental shifts. The intermediate sector
# is not required to be a singlet. Filter final sectors by membership.
def steps(x,v):
    for face in squares[v]:
        for values in it.product(*[(x[i]-1,x[i]+1) if x[i] else (1,) for i in face]):
            y=bytearray(x)
            for i,d in zip(face,values):y[i]=d
            yield bytes(y)
def candidates(x,v):
    one=set(steps(x,v))
    return one|{z for y in one for z in steps(y,v)}
records=[];levels={};counts=Counter();sizes=Counter();dims=Counter()
for line in Path(__file__).with_name('pivots.txt').read_text().splitlines():
    k,w,v,a,b=line.split()
    k,v,a,b=map(int,(k,v,a,b));x=bytes(map(int,w))
    assert len(x)==32 and 1<=k<=3 and a in axes and b in axes and a!=b
    orbit=images(x)
    assert min(orbit)==x and dim(x)>0 and orbit.isdisjoint(levels)
    for y in orbit:levels[y]=k
    counts[k]+=len(orbit);sizes[max(x)]+=len(orbit);dims[max(x)]+=len(orbit)*dim(x)
    records.append((x,v,a,b))
# Exhaustive independent coverage of every candidate at representative root.
reached=set();direct=set()
for j in (1,2,3):
    f=square(0,4,8)
    t=bytes(j if i in f else 1 for i in range(32))
    for y in candidates(t,0):
        if dim(y):
            assert y in levels
            if y not in reached:reached.update(images(y))
            if j==1 and y not in direct:direct.update(images(y))
assert reached==levels.keys()
couplings=Counter();newrows=Counter()
for x,v,a,b in records:
    assert all(x[i]==1 for u in (v,v^a,v^b,v^a^b) for i in legs[u])
    t=bytes(2 if i in square(v,a,b) else x[i] for i in range(32))
    assert dim(t)==dim(x) and max(t)<=5
    links=candidates(t,v).intersection(levels)
    assert x in links
    for y in links-{x}:
        assert levels[y]<levels[x]
        couplings[levels[x],levels[y]]+=1
    newrows[max(t)]+=1
# Exact inverse defect for all-1 to all-2 on a spectator square.
d=json.loads((Path(sys.argv[1])/'anchorE.json').read_text())
D=d['denominator']
m=d['center'];r=d['radius']
assert len(m)==len(r)==16 and D>0 and all(len(row)==16 for row in m+r)
assert min(map(min,r))>=0
z=[[Q(v,D) for v in row]+[Q(i==j) for j in range(16)] for i,row in enumerate(m)]
for i in range(16):
    j=next(j for j in range(i,16) if z[j][i])
    z[i],z[j]=z[j],z[i]
    z[i]=[v/z[i][i] for v in z[i]]
    for j in range(16):
        if j!=i:z[j]=[v-z[j][i]*u for v,u in zip(z[j],z[i])]
Y=[row[16:] for row in z]
err=max(sum(abs(a)*sum(row) for a,row in zip(y,r)) for y in Y)/D
low=(1-err)/(4*max(sum(map(abs,y)) for y in Y))
assert low>Q(816,10**6)
# Weighted V28, output <=5 and input <=5. One distinct row per assignment.
d0=Q(816,10**6)**2/5**17
a2=400*10**18*19**15
b=math.isqrt(int(a2/d0))+1
R2=(1+b+b*b)**2/d0
assert b*b*d0>a2
print(json.dumps(dict(assignments=len(levels),classes=len(records),direct_return=len(direct),
 direct_shells=dict(sorted(Counter(map(max,direct)).items())),input_shells=dict(sorted(sizes.items())),
 dimensions=dict(sorted(dims.items())),total_dimension=sum(dims.values()),layers=counts,
 other_links={str(i):v for i,v in couplings.items()},row_shells_by_representative=newrows,
 local_lower=str(low),local_display=float(low),inverse_norm_squared_ceiling=math.ceil(R2),
 outside_ratio_sq_gt=str(1/(R2*a2)),full_kernel_evaluated=False),indent=2))
