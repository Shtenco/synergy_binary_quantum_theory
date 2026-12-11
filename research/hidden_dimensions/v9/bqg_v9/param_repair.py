"""Finite-parameter extension of limit_repair: enclosing exact low-J recoupling.
This experimental verifier uses per-entry dyadic balls and Weyl spectral bounds.
"""
import sys, math, functools as ft, itertools as it, json, time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
import limit_repair as L
C=L.C;r=L.r;scan=L.scan;P=L.P;R=S.Rational;n=L.n;u=S.Symbol('u',positive=True)
SCALE=C.SCALE
param=C.Interval(0);fixed_n=None

def ceilarr(x):return -((-x)//SCALE)
class B:
 def __init__(self,c,e=0):
  self.c=np.asarray(c,dtype=object);self.e=np.broadcast_to(np.asarray(e,dtype=object),self.c.shape).copy();assert self.c.ndim==2
 @property
 def T(self):return B(self.c.T,self.e.T)
 def __add__(self,b):return B(self.c+b.c,self.e+b.e)
 def __neg__(self):return B(-self.c,self.e)
 def __sub__(self,b):return self+-b
 def __matmul__(self,b):
  raw=self.c@b.c;er=abs(self.c)@b.e+self.e@abs(b.c)+self.e@b.e
  return B(raw//SCALE,ceilarr(er)+(raw%SCALE!=0))
 def kron(self,b):
  raw=np.kron(self.c,b.c);er=np.kron(abs(self.c),b.e)+np.kron(self.e,abs(b.c))+np.kron(self.e,b.e)
  return B(raw//SCALE,ceilarr(er)+(raw%SCALE!=0))
 def mul(self,x):
  if not isinstance(x,C.Interval):x=C.Interval(x)
  a,e=x.ball();raw=self.c*a;er=abs(self.c)*e+self.e*abs(a)+self.e*e
  return B(raw//SCALE,ceilarr(er)+(raw%SCALE!=0))
 def to_float(self):return np.asarray(self.c,dtype=float)/SCALE
 def max_radius(self):return F(int(np.max(self.e)),SCALE)
 def normerr(self):return F(int(max(np.sum(self.e,axis=1),default=0)),SCALE)
 def norminf(self):return F(int(max(np.sum(abs(self.c)+self.e,axis=1),default=0)),SCALE)
def eye(d):return B(np.eye(d,dtype=object)*SCALE)
def zeros(a,b):return B(np.zeros((a,b),dtype=object))
def convert(b):return B(b.c,b.r)
def kron(xs):
 a=eye(1)
 for b in xs:a=a.kron(b)
 return a
@ft.lru_cache(None)
def iv(x):
 if x==u:return param
 if not x.has(u):return L.algebra(x)
 if x.is_Add:
  a=C.Interval(0)
  for y in x.args:a=a+iv(y)
  return a
 if x.is_Mul:
  a=C.Interval(1)
  for y in x.args:a=a*iv(y)
  return a
 if x.is_Pow:
  b,p=x.args;v=iv(b)
  if p.is_Integer:
   a=C.Interval(1)
   for _ in range(abs(int(p))):a=a*v
   return a if p>=0 else C.Interval(1)/a
  if p in [R(1,2),R(-1,2)]:
   a=v.sqrt();return a if p>0 else C.Interval(1)/a
 raise ValueError(x)
def mat(M):
 vals=[iv(x).ball() for x in M];return B(np.array([x[0] for x in vals],dtype=object).reshape(M.shape),np.array([x[1] for x in vals],dtype=object).reshape(M.shape))
@ft.lru_cache(None)
def states(a,b):
 kmax=6 if fixed_n is None else min(6,4*fixed_n+a+b)
 return [(k,m) for k in range(abs(a-b),kmax+1,2) for m in range(-k,k+1,2)]
@ft.lru_cache(None)
def Usym(s,J,M):
 a,b,c,d=s;st=states(a,b);pp=L.pas(c,d);labs=[];cols=[]
 for k in sorted({k for k,m in st}):
  for l in range(abs(c-d),c+d+1,2):
   if abs(k-l)>J or k+l<J or (k+l-J)%2:continue
   z=S.Matrix([L.cg(c,d,l,p,q,p+q)*L.cg(k,l,J,m,p+q,M) if kk==k else 0 for kk,m in st for p,q in pp]);assert z.dot(z)==1;cols.append(z);labs.append((k,l))
 return S.Matrix.hstack(*cols),labs
@ft.lru_cache(None)
def ub(s,J,M):return mat(Usym(s,J,M)[0])
@ft.lru_cache(None)
def rec_param(a,b,k,t,K,l):
 z=r.rec(n+R(a,2),n+R(b,2),R(k,2),n+R(t,2),R(K,2),l)
 assert not z.has((-1)**n),z
 # Finite products have no divergent prefactor: the normalized 6j recoupling is bounded.
 z=S.factor(S.powdenest(z.subs(n,1/(2*u)),force=True));return z
@ft.lru_cache(None)
def ins_sym(a,b,ao,bo,i):
 assert (a!=ao)+(b!=bo)==1
 l=0 if a!=ao else 1;t=ao if l==0 else bo;inp=states(a,b);out=states(ao,bo);q=1-2*i;vals=[]
 for K,z in out:
  for k,m in inp:
   vals.append(S.simplify(L.cg(k,1,K,m,q,z)*rec_param(a,b,k,t,K,l)) if z==m+q and abs(k-K)==1 else S.Integer(0))
 return S.Matrix(len(out),len(inp),vals)
@ft.lru_cache(None)
def pair_ins(a,b,ao,bo,i):return mat(ins_sym(a,b,ao,bo,i))
@ft.lru_cache(None)
def leg(s,t,l,i):
 if l<2:return pair_ins(*s[:2],*t[:2],i).kron(eye((s[2]+1)*(s[3]+1)))
 A=eye(len(states(*s[:2])));B0=convert(C.leg(s[l],t[l],i))
 return A.kron(B0).kron(eye(s[3]+1)) if l==2 else A.kron(eye(s[2]+1)).kron(B0)
@ft.lru_cache(None)
def Dsym(a,b):
 st=states(a,b);ix={x:i for i,x in enumerate(st)};z=S.zeros(len(st));p=S.zeros(len(st));d=R(a-b,2);h=1+(R(a+b,2)+1)*u
 for (k,m),i in ix.items():
  K=R(k,2);M=R(m,2)
  if k:z[i,i]=d*h*M/(K*(K+1))
  if (k+2,m) in ix:
   v=K+1;f=S.sqrt((h-v*u)*(h+v*u)*(v*v-d*d)*(v*v-M*M)/(v*v*(2*K+1)*(2*K+3)));z[ix[k+2,m],i]=z[i,ix[k+2,m]]=f
  if (k,m+2) in ix:p[ix[k,m+2],i]=S.sqrt((K-M)*(K+M+1))
 dp=z*p-p*z;return z,dp,dp.T
@ft.lru_cache(None)
def Qsym(s,J,M):
 U,labs=Usym(s,J,M);A=Dsym(*s[:2]);B0=r.passive_D(R(s[2],2),R(s[3],2));D=S.kronecker_product(A[0],B0[0])+(S.kronecker_product(A[1],B0[2])+S.kronecker_product(A[2],B0[1]))/2
 D=(U.T*D*U).applyfunc(S.simplify);h=S.diag(*[R(k*(k+2)+l*(l+2),8) for k,l in labs]);Q=((h*D-D*h)/8).applyfunc(S.factor);assert Q==-Q.T;return Q
@ft.lru_cache(None)
def volume(s,J,M):
 Q=mat(Qsym(s,J,M));d=Q.c.shape[0]
 if not np.any(Q.c) and not np.any(Q.e):return zeros(d,d)
 if d==2:
  # positive singular value is |Q_01|.
  c=F(int(Q.c[0,1]),SCALE);e=F(int(Q.e[0,1]),SCALE);v=C.Interval(max(F(0),abs(c)-e),abs(c)+e).sqrt();return eye(d).mul(v)
 # Exactly skew center. Weyl for iQ encloses the positive singular values.
 q=np.triu(Q.c,1);q=q-q.T;delta=F(int(max(np.sum(Q.e+abs(Q.c-q),axis=1))),SCALE)
 q0=S.Matrix([[R(int(x),SCALE) for x in row] for row in q]);z0=-q0*q0;x=S.Symbol('x');p=S.Poly(z0.charpoly(x).as_expr(),x)
 roots=p.intervals(eps=R(1,2**(C.BITS+20)));ri=[]
 for (a,b),mul in roots:
  v=C.Interval(a,b);assert v.a>=0
  if a==b==0:
   if d%2:ri.append(C.Interval(0));mul-=1
   if mul:assert mul==2;ri.append(C.Interval(0,delta*delta))
  else:
   assert mul==2,(s,J,M,p,mul)
   z=v.sqrt();lo=max(F(0),z.a-delta);hi=z.b+delta;ri.append(C.Interval(lo*lo,hi*hi))
 assert all(a.b<b.a for a,b in zip(ri,ri[1:])),('spectral overlap',s,J,M,[(float(x.a),float(x.b)) for x in ri])
 Z=-(Q@Q);out=zeros(d,d)
 for i,v in enumerate(ri):
  if v.a==v.b==0:continue
  A=eye(d);den=C.Interval(1)
  for j,w in enumerate(ri):
   if i==j:continue
   A=A@(Z-eye(d).mul(w));den=den*(v-w)
  out=out+A.mul(v.sqrt().sqrt()/den)
 return out
@ft.lru_cache(None)
def cv(s,l,i,j):
 G=ub(s,0,0);out=zeros(*G.c.shape)
 for y in (s[l]-1,s[l]+1):
  if l>=2 and y<0:continue
  t=list(s);t[l]=y;t=tuple(t);U=ub(t,1,2*j-1);V=volume(t,1,2*j-1)
  w=(C.Interval(1)+param*C.Interval(y+1))/(C.Interval(1)+param*C.Interval(s[l]+1)) if l<2 else C.Interval(F(y+1,s[l]+1))
  A=leg(t,s,l,i);D=leg(t,s,l,j);out=out-(A@U@V@U.T@D.T@G).mul(w)
 return out
@ft.lru_cache(None)
def high_transfer(s,t,ops):
 now=list(s);A=eye(ub(s,0,0).c.shape[0])
 for l,i in ops:
  new=now.copy();new[l]=t[l];A=leg(tuple(now),tuple(new),l,i)@A;now=new
 assert tuple(now)==t;return A
@ft.lru_cache(None)
def low_transfer(s,t,ops):
 ops=dict(ops);return kron([convert(C.leg(a,b,ops[l])) if l in ops else eye(a+1) for l,(a,b) in enumerate(zip(s,t))])
@ft.lru_cache(None)
def remote(s,t,ops,high):
 if high:return ub(t,0,0).T@high_transfer(s,t,ops)@ub(s,0,0)
 return convert(C.basis(0,t)).T@low_transfer(s,t,ops)@convert(C.basis(0,s))
@ft.lru_cache(None)
def root(s,t,ops,spurs,i,j):
 Gs=ub(s,0,0);Gt=ub(t,0,0);A=high_transfer(s,t,ops);ci=zeros(*Gs.c.shape);co=zeros(*Gt.c.shape)
 for l,sg in spurs:ci=ci+cv(s,l,j,i).mul(sg);co=co+cv(t,l,i,j).mul(sg)
 return Gt.T@A@ci+co.T@A@Gs
N=4
@ft.lru_cache(None)
def block(s,t,q):
 a,b=q;nodes=tuple(sorted([0,a,b,a^b]));high=set([0,a if a in (1,2) else b]);ls={};lt={};orders={}
 for v in nodes:
  order=tuple(sorted(range(4),key=lambda l:(P.edge(v,P.N[v][l]) not in scan.q1,l))) if v in high else tuple(range(4));orders[v]=order;ss=P.local(s,v);tt=P.local(t,v);ls[v]=tuple(ss[l]-(2*N if v in high and k<2 else 0) for k,l in enumerate(order));lt[v]=tuple(tt[l]-(2*N if v in high and k<2 else 0) for k,l in enumerate(order))
 spurs=tuple((orders[0].index(P.N[0].index(c)),C.F.signs(a,b,c)) for c in P.N[0] if c not in q)
 di=math.prod(len(P.ks(P.local(s,v))) for v in nodes);do=math.prod(len(P.ks(P.local(t,v))) for v in nodes);out=zeros(do,di)
 for orient,path in [(1,(0,a,a^b,b,0)),(-1,(0,b,a^b,a,0))]:
  ed=list(zip(path,path[1:]));amp=C.Interval(1)
  for x,y in ed:
   k=P.edge(x,y)
   w=(C.Interval(1)+param*C.Interval(s[k]-2*N+1))/(C.Interval(1)+param*C.Interval(t[k]-2*N+1)) if k in scan.q1 else C.Interval(F(s[k]+1,t[k]+1));amp=amp*w.sqrt()
  for aux in it.product(range(2),repeat=5):
   ops={v:[] for v in nodes};f=orient
   for (x,y),i,j in zip(ed,aux[:-1],aux[1:]):
    f*=(-1)**j*(1 if x<y else -1);ops[x].append((orders[x].index(P.N[x].index(y)),i));ops[y].append((orders[y].index(P.N[y].index(x)),1-j))
   ops={v:tuple(sorted(o)) for v,o in ops.items()};z=root(ls[0],lt[0],ops[0],spurs,aux[0],aux[-1])
   for v in nodes[1:]:z=z.kron(remote(ls[v],lt[v],ops[v],v in high))
   out=out+z.mul(amp*C.Interval(F(f,3)))
 return out

def group(i):
 p,q=scan.groups[i];ed=scan.edges(q);ix=scan.q1.index(ed[0]);v=list(p);v[ix]=2-v[ix];v=tuple(v);t,v=scan.target(N,p),scan.target(N,v);parts=[]
 for vals in it.product([0,2],repeat=3):
  s=list(t)
  for k,x in zip(ed,(2*N-1,)+vals):s[k]=x
  s=tuple(s)
  if not all(P.ks(P.local(s,w)) for w in range(16)):continue
  A=block(s,t,q);D=block(s,v,q);parts.append(B(np.vstack([A.c,D.c]),np.vstack([A.e,D.e])))
 Rb=B(np.column_stack([a.c for a in parts]),np.column_stack([a.e for a in parts]));G=Rb@Rb.T;g=G.to_float();ev=np.linalg.eigvalsh(g);floor=F(math.floor(.8*ev[0]*1000000),1000000);assert floor>0
 Lb=np.linalg.cholesky(g-float(floor)*np.eye(len(g)));D=B(np.array([int(F(float(x))*SCALE) for x in Lb.flat],dtype=object).reshape(Lb.shape));err=(G-eye(len(g)).mul(floor)-D@D.T).norminf();gap=floor-err
 return dict(group=i,shape=list(Rb.c.shape),center_gap=float(ev[0]),certified_gap_lower=float(gap),gap_rational=str(gap),max_entry_radius=float(Rb.max_radius()),gram_defect=float(err))
def setparam(a,b,Nfix=None):
 global param,fixed_n
 old=fixed_n;param=C.Interval(a,b);fixed_n=Nfix
 for f in [iv,ub,pair_ins,leg,volume,cv,high_transfer,remote,root,block]:f.cache_clear()
 if old!=fixed_n:
  for f in [states,Usym,ins_sym,Dsym,Qsym]:f.cache_clear()
if __name__=='__main__':
 a,b=map(F,sys.argv[1:3]);start=time.time();setparam(a,b,int(sys.argv[5]) if len(sys.argv)>5 else None)
 for i in range(int(sys.argv[3]) if len(sys.argv)>3 else 0,int(sys.argv[4]) if len(sys.argv)>4 else 8):
  print(json.dumps(group(i)),flush=True)
 print('elapsed',time.time()-start)
