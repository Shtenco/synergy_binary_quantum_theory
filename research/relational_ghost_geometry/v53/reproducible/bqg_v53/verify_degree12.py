#!/usr/bin/env python3
"""V53 exact degree-12 projection in V52 conventions; previous columns reused."""
import itertools as it, collections as co, functools as ft, math, json, time, sys
from pathlib import Path
import numpy as np
import sympy as sp
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'bqg_v52'))
import verify_wilson_overlap as w

def matchings(xs):
 if not xs: yield (); return
 for k in range(1,len(xs),2):
  for a in matchings(xs[1:k]):
   for b in matchings(xs[k+1:]):yield ((xs[0],xs[k]),)+a+b

def general_C(n):
 if n==1:return np.eye(2,dtype=np.int64)[None,:,:]
 if n==3:return w.C.copy()
 out=[]
 for pairing in matchings(tuple(range(n+1))):
  t=np.zeros((2,)*(n+1),dtype=np.int64)
  for s in it.product(range(2),repeat=n+1):
   a=1
   for i,j in pairing:a*=int((s[i]==s[j]) if j==n else w.eps[s[i],s[j]])
   t[s]=a
  out.append(t)
 return np.stack(out)
C={n:general_C(n) for n in (1,3,5)}; CD={}; den={}; mult={n:len(c) for n,c in C.items()}
for n,c in C.items():
 cf=c.reshape(len(c),-1,2); gram=np.einsum('iam,jan->ijmn',cf,cf);g=sp.Matrix(gram[:,:,0,0]);assert np.array_equal(gram,np.einsum('ij,mn->ijmn',np.array(g,dtype=np.int64),np.eye(2,dtype=int)))
 assert g.is_positive_definite
 gi=g.inv();d=math.lcm(*[int(x.q) for x in gi]);num=np.array(gi*d,dtype=np.int64);CD[n]=(num@c.reshape(len(c),-1)).reshape(c.shape);den[n]=d
 flat=sp.Matrix(cf.transpose(1,0,2).reshape(2**n,-1)); X=sp.Matrix([[0,1],[1,0]]);Y=sp.Matrix([[0,-sp.I],[sp.I,0]]);Z=sp.diag(1,-1)
 for P in (X,Y,Z):
  J=sum((sp.kronecker_product(*[P if i==j else sp.eye(2) for i in range(n)]) for j in range(n)),sp.zeros(2**n));assert J*flat==flat*sp.kronecker_product(sp.eye(len(c)),P)
 proj=flat*sp.kronecker_product(gi,sp.eye(2))*flat.T
 assert proj*proj==proj and proj.trace()==2*len(c)
 print('edge hits',n,'multiplicity',len(c),'denominator',d,'projector trace',proj.trace(),flush=True)

@ft.lru_cache(None)
def local_factor(counts,pairs,dual):
 n=sum(counts);offs=np.cumsum((0,)+counts);dims=[mult[c] for c in counts];out=np.zeros(tuple(dims)+(2,),dtype=np.int64)
 for ass in it.product(range(2),repeat=len(pairs)):
  ix=[-1]*n;sg=1
  for (x,y),r in zip(pairs,ass):ix[x]=r;ix[y]=1-r;sg*=1-2*r
  assert min(ix)>=0
  L=[(CD if dual[j] else C)[c][(slice(None),)+tuple(ix[offs[j]:offs[j+1]])] for j,c in enumerate(counts)]
  out[...,0]+=sg*np.einsum('ia,jb,kc,ld,abcd->ijkl',*L,w.A,optimize=True)
  out[...,1]+=sg*np.einsum('ia,jb,kc,ld,abcd->ijkl',*L,w.B,optimize=True)
 return out

def factors(product):
 occ=co.defaultdict(list)
 for k,i in enumerate(product):
  for e in w.S[i]:occ[e].append(k)
 counts=tuple(len(occ[e]) for e in range(32));assert set(counts)<={1,3,5}
 multi=[e for e,c in enumerate(counts) if c>1];midx={e:i for i,e in enumerate(multi)}
 M=np.array(list(it.product(*(range(mult[counts[e]]) for e in multi))),dtype=np.int64)
 fs=[];scale=1
 for v in w.V:
  es=[w.edge(v,v^(1<<a)) for a in range(4)];cs=tuple(counts[e] for e in es);dual=tuple(w.E[e][0]==v for e in es)
  copies=[(e,k) for e in es for k in occ[e]];ix={x:i for i,x in enumerate(copies)};pairs=[]
  for k,i in enumerate(product):
   if v not in w.paths[i]:continue
   l=w.paths[i].index(v);p=w.paths[i][l-1];q=w.paths[i][(l+1)%4];pairs.append((ix[(w.edge(v,p),k)],ix[(w.edge(v,q),k)]))
  f=local_factor(cs,tuple(sorted(pairs)),dual);f=f[tuple(M[:,midx[e]] if e in midx else np.zeros(len(M),dtype=np.int64) for e in es)]
  g=max(1,math.gcd(*[int(x) for x in f.ravel()]));scale*=g;fs.append(f//g)
 return fs,scale,math.prod(den[c] for c in counts),co.Counter(counts)

S=set(s for s in range(65536) if s.bit_count()==8);R=[]
while S:
 o=w.orbit(min(S));S.difference_update(o);R.append(o)
old=json.loads((HERE.parent/'bqg_v52'/'balanced_span_results.json').read_text());assert old['orbit_sizes']==list(map(len,R));anchors=old['anchor_indices']
strings=np.array([s for o in R for s in o],dtype=np.int64);offs=np.cumsum([0]+list(map(len,R)))
lookup={tuple(sorted(s)):i for i,s in enumerate(w.S)}
pg=[[lookup[tuple(sorted(w.edge(q[a],q[b]) for a,b in [w.E[e] for e in s]))] for s in w.S] for q,c in w.G]

def coeff(product):
 F,scale,d,hist=factors(product)
 def half(vs):
  bnd=math.prod(int(np.max(abs(F[v][:,0])+2*abs(F[v][:,1]))) for v in vs)
  dt=np.int64 if bnd<2**60 else object
  u=np.ones((256,len(F[0])),dtype=dt);z=np.zeros_like(u);s=np.arange(256)
  for k,v in enumerate(vs):
   a=F[v][:,0].astype(dt)[None,:];b=F[v][:,1].astype(dt)[None,:]*(1-2*((s>>k)&1))[:,None];u,z=u*a-3*z*b,u*b+z*a
  return u,z,bnd
 a,b,ba=half(range(8));c,e,bb=half(range(8,16));n=len(F[0]);bound=ba*bb*n
 if bound<2**59 and a.dtype!=object and c.dtype!=object:
  U=a@c.T-3*(b@e.T);Z=a@e.T+b@c.T;x=U[strings&255,strings>>8];y=Z[strings&255,strings>>8];method='int64'
 else:
  a=a.astype(object);b=b.astype(object);c=c.astype(object);e=e.astype(object);x=[];y=[]
  for ss in np.array_split(strings,32):
   l=ss&255;r=ss>>8;x.extend((a[l]*c[r]-3*b[l]*e[r]).sum(axis=1));y.extend((a[l]*e[r]+b[l]*c[r]).sum(axis=1))
  x=np.array(x,dtype=object);y=np.array(y,dtype=object);method='bigint'
 ref=6**16*2**16*d
 rr=[sp.Rational(sum(map(int,x[i:j]))*scale,ref)+sp.I*sp.sqrt(3)*sp.Rational(sum(map(int,y[i:j]))*scale,ref) for i,j in zip(offs[:-1],offs[1:])]
 return rr,dict(edge_hist=dict(hist),mult_dimension=n,method=method,scale=str(scale),denominator=d,bound=str(bound))

if __name__=='__main__':
 start=time.monotonic();rem=set(w.products(12));assert len(rem)==2096;rows=[]
 while rem:
  p=min(rem);orb={tuple(sorted(q[i] for i in p)) for q in pg};assert orb<=rem;rem-=orb
  rr,meta=coeff(p)
  rows.append(dict(degree=12,representative=p,orbit_size=len(orb),coefficients=list(map(str,rr)),anchor_coefficients=[str(rr[i]) for i in anchors],**meta))
  print('orbit',len(rows),'size',len(orb),'hits',meta['edge_hist'],'method',meta['method'],'anchors',rows[-1]['anchor_coefficients'],'seconds',round(time.monotonic()-start,2),flush=True)
  (HERE/'degree12_columns.json').write_text(json.dumps(dict(scope='Degree 12 complete automorphism-orbit enumeration, exact projected coefficients; no physical H.',product_count=2096,orbits=rows,orbit_sizes=list(map(len,R)),anchor_indices=anchors),indent=2)+'\n')
 assert len(rows)==26 and sum(x['orbit_size'] for x in rows)==2096
