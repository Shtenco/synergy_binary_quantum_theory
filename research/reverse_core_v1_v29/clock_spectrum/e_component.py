"""Exact E component assembly modulo already closed row orbits.
All endpoint tensor factors use the original ordered-legs basis.
"""
from remote import *
import sys,functools as ft
from fractions import Fraction as F
sys.path.insert(0,sys.argv[1])
import interval_b as I,parallel_B as N,numpy as np
data=json.loads(Path('peel_support.json').read_text());reps=[bytes(map(int,w)) for w in data['reps']]
i=int(sys.argv[2]);closed=set(map(int,sys.argv[3:]))
def rc(v,y):
 w=bytes(y[edge(a^v,b^v)] for a,b in pairs)
 return reps.index(min(bytes(map(w.__getitem__,g)) for g in group[:24]))
rr={(v,y) for v,y in piv if rc(v,y)==i}
ss=[a for a in data['data'] if str(i) in a['hits'] and set(map(int,a['hits']))<={i}|closed and all(j!=i or q is not None for j,z,q in a['entries'])]
srcs={z for a in ss for z in images(bytes(map(int,a['source'])))}
adj={};rev={}
for r in sorted(rr):
 v,y=r
 for s in sorted(set(steps(y,v))&srcs):
    adj.setdefault(s,[]).append(r);rev.setdefault(r,[]).append(s)
start=(0,reps[i]);rows={start};sources0=set();prev=-1
while prev!=len(rows):
 prev=len(rows);sources0.update(s for r in rows for s in rev.get(r,[]));rows.update(r for s in sources0 for r in adj[s])
rows=sorted(rows);sources0=sorted(sources0)
print('row orbit',i,'closed',sorted(closed),'component rows',len(rows),'sources',len(sources0),flush=True)
# Only changed vertices are needed for a complete component; all other local labels
# are identical along every incidence and hence across this connected component.
def face(s,r):
 v,t=r;p={k for k in range(32) if s[k]!=t[k]}
 q=next((a,b) for a,b in it.combinations(axes,2) if set(square(v,a,b))==p)
 assert all(abs(s[k]-t[k])==1 for k in p)
 return q,tuple(sorted((v,v^q[0],v^q[1],v^q[0]^q[1])))
union=tuple(sorted(set(v for s in sources0 for r in adj[s] for v in face(s,r)[1])))
print('active',union,flush=True)
def dim_at(s,v):return N.gd(tuple(s),v)
def size(s):return math.prod(dim_at(s,v) for v in union)
def loc(s,v):return N.P.local(tuple(s),v)
def reorder(s,vertices,to):
 return np.arange(math.prod(dim_at(s,v) for v in vertices)).reshape(tuple(dim_at(s,v) for v in vertices)).transpose([vertices.index(v) for v in to]).ravel()
def shift(s,r):return tuple(s[edge(a^r,b^r)] for a,b in pairs)
@ft.lru_cache(None)
def transform(s,vs,r):
 st=shift(s,r);raw=[]
 for v in vs:
    w=v^r;nv=N.P.N[v];nw=N.P.N[w];ip=[nv.index(x^r) for x in nw]
    sp=loc(s,v);tp=loc(st,w);assert tp==tuple(sp[j] for j in ip)
    p=np.arange(math.prod(x+1 for x in sp)).reshape(tuple(x+1 for x in sp)).transpose(ip).ravel()
    raw.append(I.basis(w,tp).T@I.basis(v,sp)[p,:])
 M=I.kron(raw);vs2=tuple(v^r for v in vs);p=reorder(st,vs2,tuple(sorted(vs2)))
 return M[p,:]
def block(s,r):
 v,t=r;q,vs=face(s,r)
 A=I.fromI(I.C.block(shift(s,v),shift(t,v),q))
 if v:
    A=transform(t,vs,v).T@A@transform(s,vs,v)
    flips=sum(s[k]+t[k] for k,(a,b) in enumerate(pairs) if (a^v)>(b^v))
    if flips%2:A=-A
 rest=tuple(w for w in union if w not in vs)
 assert all(loc(s,w)==loc(t,w) for w in rest)
 A=A.kron(I.eye(math.prod(dim_at(t,w) for w in rest)))
 return A[reorder(t,vs+rest,union),:][:,reorder(s,vs+rest,union)]
# All component rows/sources have max label 3: common squared weight 3^-17.
assert all(max(s)==3 for s in sources0) and all(max(r[1])==3 for r in rows)
assert all(len(adj[s])>=1 for s in sources0)
M=I.bmat([[block(s,r) if r in adj[s] else I.zeros(size(r[1]),size(s)) for s in sources0] for r in rows])
print('matrix',M.c.shape,flush=True)
import scipy.linalg as la
p=la.qr(M.c,pivoting=True,mode='economic')[2]
d=M.c.shape[0]
# Use only d columns identified by pivoted QR; preserves a valid right inverse of the full M.
A=M[:,p[:d]];Y=I.B(np.linalg.pinv(A.c));E=I.eye(d)-A@Y
n2=lambda z:F(z.normbound())*F(z.T.normbound())
err=n2(E);print('numeric min',np.linalg.svd(A.c,compute_uv=False)[-1],'defect squared',float(err),flush=True)
for lower in map(F,('1/10','1/100','1/1000','1/10000','1/1000000')):
 if err<F(1,10**8) and lower**2*n2(Y)<F(9999,10000)**2:
    print('CERTIFIED full row rank',d,'sigma',lower,flush=True)
    result=dict(row=i,closed=sorted(closed),component_rows=[(v,''.join(map(str,y))) for v,y in rows],
      component_sources=[''.join(map(str,s)) for s in sources0],active=union,shape=list(M.c.shape),
      columns=list(map(int,p[:d])),sigma_lower=str(lower),weighted_gram_lower=str(lower**2/F(3**17)),defect_squared_upper=str(err))
    Path(f'e_component_{i}.json').write_text(json.dumps(result,indent=1)+'\n')
    np.savez_compressed(f'e_component_{i}_certificate.npz',center=A.c,radius=A.r,right_inverse=Y.c)
    break
else:print('No full row certificate from this component',flush=True)
