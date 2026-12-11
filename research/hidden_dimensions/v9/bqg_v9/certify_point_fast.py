"""Exact finite-point repair Gram certificate using the V9 low-J algebraic evaluator.
For integer n>=3; n=2 is separately checked by param_repair.py.
"""
import sys,json,itertools as it,math,time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import certify_leakage_rank as f
H=Path(__file__).resolve().parent;C=f.C;sc=f.scan;P=f.P
n=int(sys.argv[1]);assert n>=3;f.N=n
out=H/f'point_n{n}_certificate.json';rows=[];start=time.time()
for i,(p,q) in enumerate(sc.groups):
 ed=sc.edges(q);ix=sc.q1.index(ed[0]);u=list(p);u[ix]=2-u[ix];u=tuple(u);t,v=sc.target(n,p),sc.target(n,u);parts=[]
 for vals in it.product((0,2),repeat=3):
  s=list(t)
  for k,x in zip(ed,(2*n-1,)+vals):s[k]=x
  s=tuple(s);assert all(P.ks(P.local(s,w)) for w in range(16));A=f.block(s,t,q);B=f.block(s,v,q);parts.append(C.Ball(np.vstack([A.c,B.c]),max(A.r,B.r)))
 R=C.Ball(np.column_stack([a.c for a in parts]),max(a.r for a in parts));G=R@R.T;g=G.to_float();ev=np.linalg.eigvalsh(g);floor=F(math.floor(.8*ev[0]*1000000),1000000);assert floor>0
 L=np.linalg.cholesky(g-float(floor)*np.eye(len(g)));Lb=C.Ball(np.array([int(F(float(x))*C.SCALE) for x in L.flat],dtype=object).reshape(L.shape));err=F((G-C.eye(len(g)).mul(floor)-Lb@Lb.T).norminf_units(),C.SCALE);gap=floor-err;assert gap>0
 rows.append({'group':i,'shape':list(R.c.shape),'certified_normalized_gram_lower':str(gap),'certified_normalized_gram_lower_decimal':float(gap),'numeric_gap':float(ev[0])});print(n,i,float(gap),'elapsed',time.time()-start,flush=True)
res={'scope':__doc__,'n':n,'groups':rows,'min_gap':min(x['certified_normalized_gram_lower_decimal'] for x in rows)};out.write_text(json.dumps(res,indent=2)+'\n')
