"""Exact remote pair CG factors for uniform-triplet source, mixed square edge shifts."""
import sys,itertools as it,json
from pathlib import Path
import sympy as S
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent/'bqg_v7'));import ray_asymptotic as r
n=r.n;R=S.Rational;k=S.Integer(1);a=b=n-R(1,2)
def scalar(d1,d2,i,j):
 t1=a+d1;t2=b+d2;q1=R(1-2*i,2);q2=R(1-2*j,2)
 if q1+q2:return S.Integer(0)
 val=0
 for p in r.ms(k):
  for K in [R(1,2),R(3,2)]:
   if abs(p+q1)>K:continue
   val+=r.cg(k,R(1,2),K,p,q1,p+q1)*r.cg(K,R(1,2),k,p+q1,q2,p)*r.rec(a,b,k,t1,K,0)*r.rec(t1,b,K,t2,k,1)/3
 return S.simplify(val)
rows=[]
for d1,d2 in it.product([-R(1,2),R(1,2)],repeat=2):
 f=scalar(d1,d2,0,1);g=scalar(d1,d2,1,0);assert S.simplify(f+g)==0
 rows.append(dict(d1=str(d1),d2=str(d2),factor=str(f),lead=str(S.limit(f,n,S.oo)),n_scaled_limit=str(S.limit(n*f,n,S.oo))));print(rows[-1],flush=True)
(H/'mixed_remote_exact.json').write_text(json.dumps(rows,indent=2)+'\n')
