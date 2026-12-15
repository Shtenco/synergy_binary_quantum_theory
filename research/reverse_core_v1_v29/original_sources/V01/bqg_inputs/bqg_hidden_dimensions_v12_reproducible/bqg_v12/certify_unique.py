"""V10 exact dyadic left-inverse certificates for eight E-only leakage witnesses.
Exact Clebsch-Gordan sums, spectral interpolation of the reduced volume.
Conditional on the historical fixed Q4 square-spur and support rules.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import functools as ft,itertools as it,math,json,time
from fractions import Fraction as F
from pathlib import Path
import sympy as S
from sympy.physics.wigner import clebsch_gordan
import numpy as np
import e_pilot as ep
H=Path(__file__).parent;BITS=112;SCALE=1<<BITS;R=S.Rational
class I:
 __slots__=('l','h')
 def __init__(self,x=0,y=None,raw=False):
  if raw:self.l,self.h=int(x),int(y);return
  if isinstance(x,I):self.l,self.h=x.l,x.h;return
  x=F(x);y=x if y is None else F(y);self.l=(x.numerator*SCALE)//x.denominator;self.h=-((-y.numerator*SCALE)//y.denominator)
 @classmethod
 def raw(cls,l,h):return cls(l,h,True)
 def __add__(a,b):
  b=I(b);return I.raw(a.l+b.l,a.h+b.h)
 __radd__=__add__
 def __neg__(a):return I.raw(-a.h,-a.l)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b);v=(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h);return I.raw(min(v)//SCALE,-((-max(v))//SCALE))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b);assert b.l*b.h>0,(b.l,b.h)
  return a*I.raw((SCALE*SCALE)//b.h,-((-SCALE*SCALE)//b.l))
 def sqrt(a):
  assert a.l>=0,(a.l,a.h)
  l=math.isqrt(a.l*SCALE);v=a.h*SCALE;h=math.isqrt(v);return I.raw(l,h+(h*h<v))
 def ab(a):return max(abs(a.l),abs(a.h))
 def mid(a):return (a.l+a.h)/(2*SCALE)
 def nonzero(a):return a.l!=0 or a.h!=0
Z0=I(0)
def obj(x):return np.asarray(x,dtype=object)
def zeros(m,n):return np.full((m,n),Z0,dtype=object)
def eye(n):
 z=zeros(n,n)
 for i in range(n):z[i,i]=I(1)
 return z
@ft.lru_cache(None)
def alg(x):
 if x.is_Rational:return I(F(int(x.p),int(x.q)))
 if x.is_Add:return sum((alg(y) for y in x.args),Z0)
 if x.is_Mul:
  o=I(1)
  for y in x.args:o=o*alg(y)
  return o
 if x.is_Pow:
  a,b=x.args
  if b==R(1,2):return alg(a).sqrt()
  if b==R(-1,2):return I(1)/alg(a).sqrt()
  if b.is_Integer:
   o=I(1)
   for _ in range(abs(int(b))):o=o*alg(a)
   return o if b>=0 else I(1)/o
 raise ValueError(('unsupported algebraic expression',x))
def ball(M):return obj([[alg(S.simplify(x)) for x in row] for row in M.tolist()])
@ft.lru_cache(None)
def cg(a,b,c,m,n,p):
 if m+n!=p or abs(m)>a or abs(n)>b or abs(p)>c or (a-m)%2 or (b-n)%2 or (c-p)%2:return S.Integer(0)
 return clebsch_gordan(*[R(x,2) for x in (a,b,c,m,n,p)])
@ft.lru_cache(None)
def cgI(*a):return alg(cg(*a))
def ms(a):return range(-a,a+1,2)
def cgs(a,b):return range(abs(a-b),a+b+1,2)
@ft.lru_cache(None)
def labs(s,J):
 a,b,c,d=s;return [(k,l) for k in cgs(a,b) for l in cgs(c,d) if abs(k-l)<=J<=k+l and (k+l-J)%2==0]
@ft.lru_cache(None)
def dz(a,b,K,k,m):
 if abs(m)>min(K,k) or (k-m)%2 or (K-m)%2 or abs(K-k)>2:return S.Integer(0)
 return S.simplify(sum(cg(a,b,K,p,m-p,m)*cg(a,b,k,p,m-p,m)*R(2*p-m,2) for p in ms(a) if abs(m-p)<=b and (b-m+p)%2==0))
def jp(k,m):
 if abs(m)>k or m+2>k:return S.Integer(0)
 return S.sqrt(R((k-m)*(k+m+2),4))
@ft.lru_cache(None)
def dp(a,b,K,k,m):
 if abs(m)>k or abs(m+2)>K:return S.Integer(0)
 return S.simplify(jp(k,m)*dz(a,b,K,k,m+2)-jp(K,m)*dz(a,b,K,k,m))
def dm(a,b,K,k,m):return dp(a,b,k,K,m-2)
@ft.lru_cache(None)
def volume(s,J,M):
 a,b,c,d=s;ls=labs(s,J);D=S.zeros(len(ls));h=S.diag(*[R(k*(k+2)+l*(l+2),8) for k,l in ls])
 for i,(K,L) in enumerate(ls):
  for j,(k,l) in enumerate(ls[:i+1]):
   if abs(K-k)>2 or abs(L-l)>2:continue
   v=0
   for p in ms(k):
    q=M-p
    if abs(q)>l or (l-q)%2:continue
    f=cg(k,l,J,p,q,M)
    if not f:continue
    v+=f*(cg(K,L,J,p,q,M)*dz(a,b,K,k,p)*dz(c,d,L,l,q)+R(1,2)*cg(K,L,J,p+2,q-2,M)*dp(a,b,K,k,p)*dm(c,d,L,l,q)+R(1,2)*cg(K,L,J,p-2,q+2,M)*dm(a,b,K,k,p)*dp(c,d,L,l,q))
   D[i,j]=D[j,i]=S.simplify(v)
 A=(h*D-D*h)/8;Z=(-A*A).applyfunc(S.simplify);x=S.Symbol('x');p=S.Poly(Z.charpoly(x).as_expr(),x).sqf_part();assert all(z.is_Rational for z in p.all_coeffs()),(s,J,p)
 roots=p.intervals(eps=R(1,2**(BITS+25)));assert len(roots)==p.degree() and all(m==1 for _,m in roots)
 roots=[I(F(int(a.p),int(a.q)),F(int(b.p),int(b.q))) for (a,b),_ in roots];assert all(x.l>=0 for x in roots)
 n=Z.rows;ZI=ball(Z);v=zeros(n,n)
 for i,r in enumerate(roots):
  if r.h==0:continue
  A=eye(n);den=I(1)
  for j,t in enumerate(roots):
   if j==i:continue
   A=A@(ZI-eye(n)*t);den=den*(r-t)
  v=v+A*(r.sqrt().sqrt()/den)
 _,vn=ep.volume(s,J,M);err=np.linalg.norm(np.vectorize(lambda a:a.mid())(v)-vn)
 assert err<2e-9,(s,J,M,err)
 return v
@ft.lru_cache(None)
def basis(v,s,J=0,M=0):
 a,b,c,d=s;out=[]
 for k,l in labs(s,J):
  col={}
  for p in ms(k):
   q=M-p
   if abs(q)>l or (l-q)%2:continue
   c0=cgI(k,l,J,p,q,M)
   if not c0.nonzero():continue
   for x in ms(a):
    y=p-x
    if abs(y)>b or (b-y)%2:continue
    c1=cgI(a,b,k,x,y,p)
    if not c1.nonzero():continue
    for z in ms(c):
     w=q-z
     if abs(w)>d or (d-w)%2:continue
     c2=cgI(c,d,l,z,w,q)
     if not c2.nonzero():continue
     state=[x,y,z,w];co=c0*c1*c2
     for ix,u in enumerate(ep.N[v]):
      if u<v:
       if ((s[ix]+state[ix])//2)%2:co=-co
       state[ix]=-state[ix]
     col[tuple(state)]=co
  out.append(col)
 return tuple(out)
def project(A,B):
 out=zeros(len(A),len(B))
 for i,a in enumerate(A):
  for j,b in enumerate(B):out[i,j]=sum((a[k]*b[k] for k in a.keys()&b.keys()),Z0)
 return out
def apply_leg(A,l,s,t,i,trans=False):
 q=1-2*i;out=[]
 for a in A:
  b={}
  for k,x in a.items():
   m=k[l];n=m-q if trans else m+q
   if abs(n)>t or (t-n)%2:continue
   f=cgI(t,1,s,n,q,m) if trans else cgI(s,1,t,m,q,n)
   if not f.nonzero():continue
   kk=list(k);kk[l]=n;b[tuple(kk)]=x*f
  out.append(b)
 return tuple(out)
def combine(A,C):
 out=[]
 for j in range(C.shape[1]):
  b={}
  for i,a in enumerate(A):
   c=C[i,j]
   if not c.nonzero():continue
   for k,v in a.items():b[k]=b.get(k,Z0)+v*c
  out.append(b)
 return tuple(out)
def add(A,B,sg=1):return tuple({k:a.get(k,Z0)+b.get(k,Z0)*sg for k in a.keys()|b.keys()} for a,b in zip(A,B))
def scale(A,x):return tuple({k:v*x for k,v in a.items()} for a in A)
@ft.lru_cache(None)
def cv(s,l,i,j):
 G=basis(0,s);out=tuple({} for _ in G);x=s[l]
 for y in (x-1,x+1):
  if y<0:continue
  t=list(s);t[l]=y;t=tuple(t);U=basis(0,t,1,2*j-1)
  if not U:continue
  a=apply_leg(G,l,x,y,j,True);c=project(U,a);V=volume(t,1,2*j-1);b=combine(U,V@c);b=apply_leg(b,l,y,x,i,False)
  out=add(out,scale(b,I(F(-(y+1),x+1))))
 return out
@ft.lru_cache(None)
def signed_cv(s,q,i,j):
 out=tuple({} for _ in basis(0,s))
 for c in ep.N[0]:
  if c not in q:out=add(out,cv(s,ep.N[0].index(c),i,j),ep.signs(*q,c))
 return out
def move(v,A,s,ops):
 ls=list(s)
 for x,y,si,so,i,j in ops:
  l=ep.N[v].index(y if x==v else x);assert ls[l]==si
  if x<y:A=apply_leg(A,l,si,so,i if v==x else j)
  else:A=apply_leg(A,l,si,so,j if v==y else i,True)
  ls[l]=so
 return A
@ft.lru_cache(None)
def remote(v,s,t,ops):return project(basis(v,t),move(v,basis(v,s),s,ops))
def block(s,t,q):
 a,b=q;ns=tuple(sorted((0,a,b,a^b)));ls={v:ep.local(s,v) for v in ns};lt={v:ep.local(t,v) for v in ns};out=zeros(math.prod(len(basis(v,lt[v])) for v in ns),math.prod(len(basis(v,ls[v])) for v in ns))
 for orient,path in ((1,(0,a,a^b,b,0)),(-1,(0,b,a^b,a,0))):
  ed=list(zip(path,path[1:]));amp=I(1)
  for x,y in ed:
   si,so=s[ep.edge(x,y)],t[ep.edge(x,y)];amp=amp*I(F(si+1,so+1) if x<y else F(so+1,si+1)).sqrt()
  for ix in it.product(range(2),repeat=5):
   ops={v:[] for v in ns}
   for (x,y),i,j in zip(ed,ix[:-1],ix[1:]):
    k=ep.edge(x,y);o=(x,y,s[k],t[k],i,j);ops[x].append(o);ops[y].append(o)
   i,j=ix[0],ix[-1];p=tuple(ops[0]);z=project(basis(0,lt[0]),move(0,signed_cv(ls[0],q,j,i),ls[0],p))+project(signed_cv(lt[0],q,i,j),move(0,basis(0,ls[0]),ls[0],p))
   for v in ns[1:]:z=np.kron(z,remote(v,ls[v],lt[v],tuple(ops[v])))
   out=out+z*(amp*I(F(orient,3)))
 return out

def main():
 data=json.loads((H/'unique_e_pilot_results.json').read_text())['rows'];out=[];start=time.monotonic()
 for i,row in enumerate(data):
  s=ep.parse(row['sector']);w=row['tested'][0];t=ep.parse(w['target']);q=tuple(w['q']);A=block(s,t,q);a=np.vectorize(lambda x:x.mid())(A);num,_=ep.block(s,t,q);reg=float(np.linalg.norm(a-num.imag));assert reg<1e-9,(i,reg)
  Y=np.linalg.pinv(a);Yb=obj([[I(F(float(x))) for x in r] for r in Y]);D=eye(A.shape[1])-Yb@A;err=max(sum(x.ab() for x in r) for r in D);assert err<SCALE,(i,err/SCALE)
  ynorm=max(sum(x.ab() for x in r) for r in Yb);assert ynorm>0
  bound=F(SCALE-err,ynorm);width=max(x.h-x.l for x in A.flat)
  r=dict(i=i,sector=row['sector'],target=w['target'],q=q,shape=A.shape,bits=BITS,left_inverse_defect=str(F(err,SCALE)),left_inverse_defect_decimal=err/SCALE,inf_lower=str(bound),inf_lower_decimal=float(bound),max_entry_interval_width=width/SCALE,numeric_regression=reg)
  out.append(r);(H/'unique_e_exact_certificate.json').write_text(json.dumps(dict(scope=__doc__,rows=out,certified=len(out)),indent=2)+'\n');print(i,'defect',err/SCALE,'lower',float(bound),'reg',reg,'seconds',time.monotonic()-start,flush=True)
if __name__=='__main__':main()
