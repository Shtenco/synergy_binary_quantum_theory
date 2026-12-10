#!/usr/bin/env python3
"""Exact local oriented volume ranks via SU2 recoupling, all eight minimal nonzero quartets."""
import itertools as it,functools as ft,json
from pathlib import Path
import sympy as s
from sympy.physics.wigner import clebsch_gordan
HERE=Path(__file__).resolve().parent
@ft.lru_cache(None)
def cg(a,b,c,m,n,p):return clebsch_gordan(*map(lambda x:s.Rational(x,2),(a,b,c,m,n,p))) if m+n==p else s.S(0)
def labels(q):a,b,c,d=q;return sorted(set(range(abs(a-b),a+b+1,2))&set(range(abs(c-d),c+d+1,2)))
def mag(q):return it.product(*(range(-x,x+1,2) for x in q))
def state(q,order,k,ms):
 a,b,c,d=order;p=ms[a]+ms[b]
 if sum(ms)!=0 or abs(p)>k or (k-p)%2:return s.S(0)
 return cg(q[a],q[b],k,ms[a],ms[b],p)*cg(q[c],q[d],k,ms[c],ms[d],-p)*(-1)**((k-p)//2)/s.sqrt(k+1)
def dotval(j,k,l):return s.Rational(l*(l+2)-j*(j+2)-k*(k+2),8)
rows=[];x=s.Symbol('x')
for q in it.product((1,2),repeat=4):
 if sum(q)%2:continue
 a=labels(q);order=(1,2,0,3);b=labels(tuple(q[i] for i in order));M=list(mag(q));U=s.Matrix([[state(q,(0,1,2,3),k,m) for k in a] for m in M]);V=s.Matrix([[state(q,order,k,m) for k in b] for m in M]);assert U.T*U==V.T*V==s.eye(len(a))
 R=(U.T*V).applyfunc(s.simplify);assert (R.T*R).applyfunc(s.simplify)==s.eye(len(a));A=s.diag(*[dotval(q[0],q[1],k) for k in a]);B=R*s.diag(*[dotval(q[1],q[2],k) for k in b])*R.T;Q=(s.I*(A*B-B*A)).applyfunc(s.simplify);assert Q.rank()==2
 pol=s.factor(Q.charpoly(x).as_expr());rows.append(dict(spins2=q,gauss_dimension=len(a),Q_rank=2,characteristic_polynomial=str(pol)))
assert len(rows)==8
(HERE/'exact_local_volume_results.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(rows,indent=2))
