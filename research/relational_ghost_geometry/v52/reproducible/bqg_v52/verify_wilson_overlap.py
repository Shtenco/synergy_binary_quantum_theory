#!/usr/bin/env python3
"""Exact all-half projection of elementary fundamental Wilson trace products on Q4.
Uses invariant epsilon tensors and nonorthogonal multiplicity intertwiners for 3 hits.
No H constraint or physical state claim. Scope: <=10 Wilson factors.
"""
import itertools as it, collections as co, functools as ft, json, math
from pathlib import Path
import numpy as np
V=range(16); E=tuple(sorted((v,v^(1<<a)) for v in V for a in range(4) if not(v>>a&1))); IX={e:i for i,e in enumerate(E)}
def edge(x,y):return IX[tuple(sorted((x,y))) ]
S=[];paths=[]
for a,b in it.combinations(range(4),2):
 for v in V:
  if v>>a&1 or v>>b&1:continue
  path=(v,v^(1<<a),v^(1<<a)^(1<<b),v^(1<<b));paths.append(path);S.append(tuple(edge(x,y) for x,y in zip(path,path[1:]+path[:1])))
masks=[sum(1<<e for e in s) for s in S]; target=(1<<32)-1
def parity_solutions():
 left=co.defaultdict(list)
 for a in range(1<<12):
  z=0
  for i in range(12):
   if a>>i&1:z^=masks[i]
  left[z].append(a)
 out=[]
 for b in range(1<<12):
  z=0
  for i in range(12):
   if b>>i&1:z^=masks[i+12]
  out.extend(a+(b<<12) for a in left[target^z])
 return sorted(out)
sol=parity_solutions(); assert len(sol)==128
G=[]
for p in it.permutations(range(4)):
 odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
 for t in V:G.append((tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in V),65535*odd))
def orbit(s):return sorted({sum(1<<q[i] for i in V if s>>i&1)^c for q,c in G})
O=[orbit(s) for s in (1782,6030,1020)]; assert list(map(len,O))==[96]*3
bits=np.array([[1-2*((s>>v)&1) for v in V] for o in O for s in o],dtype=object)
eps=np.array([[0,1],[-1,0]],dtype=np.int64); I=np.eye(2,dtype=np.int64)
a=np.einsum('ab,cd->abcd',eps,eps);b=np.einsum('ac,bd->abcd',eps,eps)
# local Y-bra, scaled by 6sqrt(2), in ring Z[z], z^2=-3: 3a - sign*z*(2b-a)
A=3*a;B=-(2*b-a)
C=np.stack([np.einsum('ab,cm->abcm',eps,I),np.einsum('ac,bm->abcm',eps,I)])
# C^T C=Gmult tensor I; expansion uses Gmult^-1. Apply numerator on one endpoint.
gm=np.array([[2,1],[1,2]]);gi=np.array([[2,-1],[-1,2]])
assert np.array_equal(np.einsum('iabcm,jabcn->ijmn',C,C),np.einsum('ij,mn->ijmn',gm,I))
assert np.array_equal(gm@gi,3*np.eye(2,dtype=int))
CD=np.einsum('ij,jabcm->iabcm',gi,C)
@ft.lru_cache(None)
def local_factor(counts,pairs,dual):
 n=sum(counts); offs=np.cumsum((0,)+counts); triple=[j for j,c in enumerate(counts) if c==3]
 out=np.zeros((2**len(triple),2),dtype=np.int64)
 for ass in it.product(range(2),repeat=len(pairs)):
  idx=[-1]*n;sg=1
  for (x,y),r in zip(pairs,ass):idx[x]=r;idx[y]=1-r;sg*=1-2*r
  assert min(idx)>=0
  for row,mu in enumerate(it.product(range(2),repeat=len(triple))):
   L=[];k=0
   for j,c in enumerate(counts):
    q=tuple(idx[offs[j]:offs[j+1]])
    if c==1:L.append(I[q[0]])
    else:
     L.append((CD if dual[j] else C)[(mu[k],)+q]);k+=1
   T=np.einsum('a,b,c,d->abcd',*L)
   out[row,0]+=sg*np.sum(T*A);out[row,1]+=sg*np.sum(T*B)
 return out

def coeff(product, orbits=O):
 bits=np.array([[1-2*((s>>v)&1) for v in V] for o in orbits for s in o],dtype=object)
 nstates=len(bits)
 occ=co.defaultdict(list)
 for k,i in enumerate(product):
  for e in S[i]:occ[e].append(k)
 counts=tuple(len(occ[e]) for e in range(32));assert set(counts)<={1,3}
 multi=[e for e,c in enumerate(counts) if c==3];midx={e:i for i,e in enumerate(multi)}
 M=list(it.product(range(2),repeat=len(multi)));n=len(M)
 local=[]
 for v in V:
  es=[edge(v,v^(1<<a)) for a in range(4)];cs=tuple(counts[e] for e in es);d=tuple(E[e][0]==v for e in es)
  copies=[(e,k) for e in es for k in occ[e]]; ix={x:i for i,x in enumerate(copies)};pairs=[]
  for k,i in enumerate(product):
   if v not in paths[i]:continue
   l=paths[i].index(v);p=paths[i][l-1];q=paths[i][(l+1)%4]
   pairs.append((ix[(edge(v,p),k)],ix[(edge(v,q),k)]))
  f=local_factor(cs,tuple(sorted(pairs)),d)
  inds=[midx[e] for e in es if counts[e]==3]
  rows=[sum(m[x]<<(len(inds)-1-j) for j,x in enumerate(inds)) for m in M]
  local.append(f[rows])
 u=np.ones((nstates,n),dtype=object);w=np.zeros((nstates,n),dtype=object)
 for v,f in enumerate(local):
  p=f[:,0].astype(object)[None,:];q=bits[:,v,None]*f[:,1].astype(object)[None,:]
  u,w=u*p-3*w*q,u*q+w*p
 res=[]
 off=0
 for o in orbits:
  stop=off+len(o);res.append((int(u[off:stop].sum()),int(w[off:stop].sum())));off=stop
 return res,len(multi)

def products(deg):
 for s in sol:
  k=s.bit_count()
  if k>deg or (deg-k)%2:continue
  base=[i for i in range(24) if s>>i&1]
  for extra in it.combinations_with_replacement(range(24),(deg-k)//2):
   yield tuple(sorted(base+[i for i in extra for _ in range(2)]))

def main():
 import sympy as sp,time
 start=time.monotonic(); rows=[]
 for d in (8,10):
  for p in products(d):
   r,n=coeff(p);rows.append(dict(degree=d,product=p,triple_edges=n,ring_coeffs=r))
  rr=[r for r in rows if r['degree']<=d]
  A0=sp.Matrix([[a+sp.sqrt(3)*sp.I*b for a,b in r['ring_coeffs']] for r in rr]);rk=A0.rank()
  print('degree',d,'products',sum(r['degree']==d for r in rows),'cumulative rank',rk,'secs',time.monotonic()-start,flush=True)
  print('distinct vectors',len(set(tuple(r['ring_coeffs']) for r in rr)),flush=True)
  print('first',rr[:3],flush=True)
 # All monomials of lower total degree vanish after all-half projection unless their odd-hit subset solves the parity equation.
 assert not list(products(9)) and not list(products(11))
 ref=rows[0]['ring_coeffs'][0][0]
 assert ref==96*6**16*2**16
 classes=co.Counter()
 for r in rows:
  assert all(b==0 for a,b in r['ring_coeffs'])
  v=tuple(sp.Rational(a,ref*3**r['triple_edges']) for a,b in r['ring_coeffs'])
  classes[(r['degree'],v)]+=1
 assert classes=={(8,(1,1,1)):3,(10,(sp.Rational(1,8),0,sp.Rational(1,3))):24,(10,(1,sp.Rational(25,27),sp.Rational(29,27))):48,(10,(2,2,2)):24,(10,(sp.Rational(1,6),0,sp.Rational(1,6))):24}
 witness=sp.Matrix([[1,1,1],[sp.Rational(1,8),0,sp.Rational(1,3)],[1,sp.Rational(25,27),sp.Rational(29,27)]])
 assert witness.det()==sp.Rational(1,162)
 assert sp.Matrix([[a for a,b in r['ring_coeffs']] for r in rows if r['degree']==10]).rank()==3
 print('exact classes',classes,'witness determinant',witness.det(),flush=True)
 print('parity counts',co.Counter(x.bit_count() for x in sol),flush=True)
 out=dict(scope='All-half projection of fundamental square Wilson trace products, kinematic; not full H.',parity_counts=dict(co.Counter(s.bit_count() for s in sol)),product_counts={d:sum(1 for _ in products(d)) for d in range(8,15)},rows=rows,overlap_reference='sqrt(96)/256',rank8=1,rank10=3,normalized_classes=[dict(degree=d,overlap_ratio=list(map(str,v)),count=c) for (d,v),c in classes.items()],witness_determinant='1/162')
 Path(__file__).with_name('wilson_overlap_results.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
