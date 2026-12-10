#!/usr/bin/env python3
"""V54: exact synthesis in edge-disjoint compound Wilson circuits. No H kernel claim.
Original V46 seeds reused, no code-distance or square-degree experiments repeated.
"""
import itertools as it, json, math
from collections import Counter
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
N=16; V=range(N); E=tuple(sorted((v,v^(1<<a)) for v in V for a in range(4) if not(v>>a&1)))
G=[]
for p in it.permutations(range(4)):
 odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
 for t in V:G.append((tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in V),65535*odd))
def orbit(s):return sorted({sum(1<<q[i] for i in V if s>>i&1)^c for q,c in G})
O=[orbit(s) for s in (1782,6030,1020)];assert list(map(len,O))==[96]*3
# z=i sqrt(3); |Y_sign> = ((3-sign*z) u+2 sign*z v)/(3 sqrt(2)),
# u=eps01 eps23/2 and v=eps02 eps13/2.
A=np.zeros((65536,3),np.int64);B=np.zeros_like(A)
for i,o in enumerate(O):A[o,i]=1
A0=A.copy(); M=np.array([[3,3],[0,0]]); J=np.array([[-1,1],[2,-2]])
def transform(a,b,m,j):
 for axis in range(N):
  # pair indexed by bit axis
  x=a.reshape(-1,2,1<<axis,3);y=b.reshape(x.shape)
  u=np.einsum('ij,bjkc->bikc',m,x)-3*np.einsum('ij,bjkc->bikc',j,y)
  w=np.einsum('ij,bjkc->bikc',m,y)+np.einsum('ij,bjkc->bikc',j,x)
  a,b=u.reshape(65536,3),w.reshape(65536,3)
 return a,b
A,B=transform(A,B,M,J)
assert not B.any() # complementary binary configurations cancel imaginary part
# Inverse numerator L, with L*(M+z J)=12z I. Use Python bigint to prevent overflow in this inverse check.
# adjugate, determinant -12z. Multiply adjugate by -1; determinant identity.
U=np.array([[0,3],[0,-3]],np.int64)
# -adj([[3-z,3+z],[2z,-2z]])=[[2z,3+z],[2z,-3+z]]
Z=np.array([[2,1],[2,1]],np.int64)
# Validate local products exactly.
assert np.array_equal(U@M-3*Z@J,np.zeros((2,2),int))
assert np.array_equal(U@J+Z@M,12*np.eye(2,dtype=int))
# Instead of overflowing full integer inverse, verify mod two primes; exact identity already follows from invertible local matrix.
for prime in (1000003,1000033):
 a=A%prime;b=B%prime
 for axis in range(N):
  x=a.reshape(-1,2,1<<axis,3);y=b.reshape(x.shape)
  a=((np.einsum('ij,bjkc->bikc',U,x)-3*np.einsum('ij,bjkc->bikc',Z,y))%prime).reshape(65536,3)
  b=((np.einsum('ij,bjkc->bikc',U,y)+np.einsum('ij,bjkc->bikc',Z,x))%prime).reshape(65536,3)
 assert not b.any() and np.array_equal(a,A0*pow(-432,8,prime)%prime)
# exact norm in nonorthogonal pairing basis: local Gram [[1,1/2],[1/2,1]].
# Use object integer for applying tensor [[2,1],[1,2]] and dot products.
X=A.astype(object)
for axis in range(N):
 q=X.reshape(-1,2,1<<axis,3); x=q[:,0].copy();y=q[:,1].copy();q[:,0]=2*x+y;q[:,1]=x+2*y
norm=A.astype(object).T@X
D=96*18**16*2**16
assert np.array_equal(norm,D*np.eye(3,dtype=object))
# Transition systems: bit 0 pairing axes (01)(23), bit 1 (02)(13).
# Every edge once; F=U eps, forward F eps=-U, reverse F^T eps=U^-1.
def circuits(mask):
 seen=set(); loops=[];sign=1
 for x,y in E:
  e=(x,y)
  if e in seen:continue
  start=(x,y);a,b=start;path=[]
  while True:
   edge=tuple(sorted((a,b)));assert edge not in seen;seen.add(edge);path.append(a)
   incoming=(a^b).bit_length()-1;outgoing=incoming^(2 if (mask>>b)&1 else 1)
   sign*=(-1)**((a<b)+(incoming>outgoing))
   a,b=b,b^(1<<outgoing)
   if (a,b)==start:break
  loops.append(path)
 assert len(seen)==32 and sum(map(len,loops))==32
 return loops,sign
# Check analytic sign convention against explicit epsilon tensor contraction
# via random SU(2) edges; direct matrix contraction along loops uses F and local epsilon.
rng=np.random.default_rng(54); eps=np.array([[0,1],[-1,0]],complex); link={}
for e in E:
 a,b,c,d=rng.normal(size=4);n=np.sqrt(a*a+b*b+c*c+d*d);link[e]=np.array([[a+1j*b,c+1j*d],[-c+1j*d,a-1j*b]])/n
err=0.
for mask in [0,65535,1782,6030,1020,*map(int,rng.integers(0,65536,100))]:
 loops,sign=circuits(mask);u=1+0j;v=1+0j
 for path in loops:
  M=np.eye(2,dtype=complex);C=M.copy()
  for j,a in enumerate(path):
   b=path[(j+1)%len(path)];c=path[(j+2)%len(path)];e=tuple(sorted((a,b)));L=link[e];F=L@eps
   M=M@(L if a<b else L.conj().T)
   C=C@((F if a<b else F.T)@eps*((-1)**(((a^b).bit_length()-1)>((b^c).bit_length()-1))))
  u*=np.trace(M);v*=np.trace(C)
 err=max(err,abs(sign*u-v))
assert err<1e-10
rows=[];counts=Counter();lengths=Counter();nz=np.any(A!=0,axis=1)
for mask in np.flatnonzero(nz):
 loops,sign=circuits(int(mask));lens=tuple(sorted(map(len,loops)));counts[len(loops)]+=1;lengths[lens]+=1
 rows.append([int(mask),*(int(sign*x) for x in A[mask])])
# All compound loop functions have one hit on every edge: no additional spin projection needed.
res=dict(scope='Exact kinematic compound Wilson circuit synthesis of original V46, not square-only span or physical H kernel',basis_dimension=65536,nonzero_by_state=np.count_nonzero(A,axis=0).tolist(),union_nonzero=len(rows),coefficient_denominator='sqrt(96)*(3*sqrt(2))**16',coefficient_convention='row=[pairing_mask, signed numerator for each of 3 states]; reconstruct circuits(mask) and multiply fundamental traces; do not multiply sign again',integer_gram_diagonal=str(D),exact_norm_verified=True,modular_inverse_checks=2,loop_count_histogram=dict(counts),loop_length_patterns={str(k):v for k,v in sorted(lengths.items())},max_loop_length=max(max(k) for k in lengths),min_loop_count=min(counts),max_loop_count=max(counts),random_SU2_sign_tests=105,max_sign_identity_error=float(err))
(HERE/'circuit_coefficients.json').write_text(json.dumps(rows,separators=(',',':'))+'\n');(HERE/'circuit_results.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
