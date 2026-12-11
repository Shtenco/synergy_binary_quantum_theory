"""Exact nonzero stable propagation through n=1,2,3 and mixed residual at n=4."""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
import sympy as S
import numpy as np
H=Path(__file__).resolve().parent
import certify_leakage_rank as f
r=f.r;C=f.C;sc=f.scan
sys.path.insert(0,str(H.parent/'bqg_v7'));import certify_ray as v7
I=v7.I
@__import__('functools').lru_cache(None)
def ev(x):
 if x in subs:return subs[x]
 if x.is_Rational:return I(F(int(x.p),int(x.q)))
 if x.is_Add:
  z=I(0)
  for a in x.args:z=z+ev(a)
  return z
 if x.is_Mul:
  z=I(1)
  for a in x.args:z=z*ev(a)
  return z
 if x.is_Pow:
  b,e=x.args;z=ev(b)
  if e.is_Rational and e.q==2:
   y=I(1);w=z.sqrt()
   for _ in range(abs(int(e.p))):y=y*w
   return y if e>=0 else 1/y
  if e.is_Integer:
   y=I(1)
   for _ in range(abs(int(e))):y=y*z
   return y if e>=0 else 1/y
 raise ValueError(x)
rows=[]
A=C.eball(sc.r.spin(1),sc.r.spin(2),1,2);a=int(A.c[7,15]);lo=F(max(0,abs(a)-A.r),C.SCALE);assert lo>0;rows.append({'n':1,'lower_uniform_entry_abs_lower':str(lo),'decimal':float(lo)})
U,V=r.root_factors(S.Rational(1,2))
for n in (2,3):
 vals=[]
 for m,M in zip((U[0,1],V[0,1]),(2*n,2*n+1)):
  _,_,a,b,v=v7.volume(I(F(1,M*M)));subs={r.n:I(n),r.z:I(F(1,M)),r.aa:a,r.bb:b,r.v0:v};ev.cache_clear();vals.append(ev(m)*I(M).sqrt())
 z=vals[0]+vals[1];assert z.a>0 or z.b<0;rows.append({'n':n,'root_factor_interval':[str(z.a),str(z.b)],'decimal':[float(z.a),float(z.b)]})
 print('nonzero lower root',n,float(z.a),float(z.b),flush=True)
# normalized by sqrt(8); actual amplitude = sqrt(8) times this value.
n=4;t=sc.target(n,(0,2,2,0));s=sc.r.spin(2*n-1);A=f.block(s,t,(1,2));x=A.c[:,15];lo2=sum(F(max(0,abs(int(a))-A.r),C.SCALE)**2 for a in x);assert lo2>0
old=sc.r.block(s,t,1,2);err=abs(float(np.linalg.norm(A.to_float()[:,15]))*math.sqrt(8)-float(np.linalg.norm(old[:,15])));assert err<1e-10
res={'scope':__doc__,'lower_transition_checks':rows,'mixed_pattern':[0,2,2,0],'mixed_normalized_norm_squared_lower':str(lo2),'mixed_norm_lower_decimal':math.sqrt(8*float(lo2)),'regression_error':err};(H/'anchor_nonzero_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print('mixed lower',res['mixed_norm_lower_decimal'],flush=True)
