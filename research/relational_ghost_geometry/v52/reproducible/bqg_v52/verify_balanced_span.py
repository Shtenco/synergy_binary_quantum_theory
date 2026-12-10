#!/usr/bin/env python3
"""Projection of all <=10 Wilson products onto the 72 invariant balanced directions.
Exact ring arithmetic; not the full all-half projector and not the physical kernel.
"""
import collections as co,itertools as it,json,time
from pathlib import Path
import sympy as sp
import numpy as np
import verify_wilson_overlap as w
start=time.monotonic()
all_balanced={s for s in range(65536) if s.bit_count()==8};R=[]
while all_balanced:
 s=min(all_balanced);o=w.orbit(s);assert set(o)<=all_balanced;all_balanced.difference_update(o);R.append(o)
assert len(R)==72 and sum(map(len,R))==12870
anchors=[R.index(o) for o in w.O];lookup={tuple(sorted(s)):i for i,s in enumerate(w.S)}
pg=[]
for q,c in w.G:
 pg.append([lookup[tuple(sorted(w.edge(q[a],q[b]) for a,b in [w.E[e] for e in s]))] for s in w.S])
rows=[];columns=[]
for d in [8,10]:
 rem=set(w.products(d))
 while rem:
  x=min(rem);orb={tuple(sorted(p[i] for i in x)) for p in pg};assert orb<=rem;rem-=orb
  r,m=w.coeff(x,R)
  # Symmetry: each invariant orbit sum has the same coefficient for all square-product transforms.
  # Common normalization (6 sqrt(2))^16 2^16, and per-orbit sqrt(|R|), factored out.
  ref=6**16*2**16
  c=sp.Matrix([sp.Rational(a,ref*3**m)+sp.I*sp.sqrt(3)*sp.Rational(b,ref*3**m) for a,b in r]);columns.append(c)
  rows.append(dict(degree=d,representative=x,orbit_size=len(orb),triple_edges=m,anchor_coefficients=[str(c[i]) for i in anchors],coefficients=list(map(str,c))))
  print('degree',d,'orbit',len(orb),'anchor coefficients',[str(c[i]) for i in anchors],'elapsed',time.monotonic()-start,flush=True)
C=sp.Matrix.hstack(*columns);idx=C.rref()[1];F=C[:,list(idx)];D=sp.diag(*[sp.Rational(1,len(o)) for o in R]);K=(F.H*D*F).applyfunc(sp.simplify);assert K.is_positive_definite
other=F[[i for i in range(len(R)) if i not in anchors],:];inter=F.cols-other.rank()
# C rows are unnormalized sums. In orthonormal invariant basis, F/sqrt(|orbit|) is the column matrix.
A=F[anchors,:];G=(A*K.inv()*A.H/96).applyfunc(sp.simplify)
assert G.is_positive_definite
values=np.linalg.eigvalsh(np.array(G,dtype=complex));assert max(values)<=1+1e-12
out=dict(scope='Projection of complete <=10 square trace span onto 72 balanced invariant directions. Not full all-half state or physical H kernel.',balanced_orbits=72,orbit_sizes=list(map(len,R)),anchor_indices=anchors,product_orbits=rows,projected_span_rank=F.cols,exact_intersection_dim_with_qutrit=inter,anchor_projection_rank=G.rank(),anchor_overlap_gram=[[str(x) for x in r] for r in G.tolist()],anchor_overlap_eigenvalues=values.tolist(),mean_anchor_weight=float(sp.trace(G)/3),min_fixed_anchor_norm_sq_eigenvalues=np.linalg.eigvalsh(np.array(G.inv(),dtype=complex)).tolist())
Path(__file__).with_name('balanced_span_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k not in ('product_orbits','orbit_sizes','anchor_overlap_gram')},flush=True)
# Necessary protection test inside this four-dimensional *projected* span.
# A dimension-3 scalar compression of a 4x4 Hermitian matrix implies
# lambda_2=lambda_3 by Cauchy interlacing (ascending eigenvalues).
z=sp.Symbol('z');local_tests=[]
for j in [1,3,7,15]:
 diag=sp.diag(*[sp.Rational(sum((-1)**((s&((1<<0)|(1<<j))).bit_count()%2) for s in o),len(o)) for o in R])
 Q=(F.H*D*diag*F).applyfunc(sp.simplify)
 char=sp.Poly((K.inv()*Q).charpoly(z).as_expr(),z).monic()
 from scipy.linalg import eigvalsh
 ev=eigvalsh(np.array(Q,dtype=complex),np.array(K,dtype=complex)).tolist()
 gcd=sp.gcd(char,char.diff());distinct=gcd.degree()==0
 local_tests.append(dict(pair=[0,j],characteristic_polynomial=str(char.as_expr()),gcd_degree=gcd.degree(),eigenvalues=ev,distinct_roots=distinct))
 print('ZZ pair',j,'spectrum',ev,'squarefree',distinct,flush=True)
assert any(x['distinct_roots'] for x in local_tests)
out['two_site_witnesses']=local_tests;out['three_dimensional_detecting_subcode_excluded']=True
Path(__file__).with_name('balanced_span_results.json').write_text(json.dumps(out,indent=2)+'\n')
