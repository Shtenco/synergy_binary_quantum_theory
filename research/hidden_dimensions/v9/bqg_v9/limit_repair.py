"""Exact algebraic n->infinity limit of R_n/sqrt(2n), for V8 adjacent-square repair.
Low total-J SU(2) spaces, finite Racah formula, dyadic 112-bit enclosures.
"""
import sys,math,itertools as it,functools as ft,json,time
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent/'bqg_v7'));import ray_asymptotic as r
sys.path.insert(0,str(H.parent/'bqg_v8'/'deps'));import verify_v58 as C
import scan_high_layers as scan
P=C.P;R=S.Rational;n=r.n
# doubled offset of large legs relative to 2n; remaining entries are small doubled spins.
@ft.lru_cache(None)
def states(a,b):return [(k,m) for k in range(abs(a-b),7,2) for m in range(-k,k+1,2)]
@ft.lru_cache(None)
def pas(c,d):return list(it.product(range(c,-c-1,-2),range(d,-d-1,-2)))
@ft.lru_cache(None)
def rec_limit(a,b,k,t,K,leg):
 aa=n+R(a,2);bb=n+R(b,2);tt=n+R(t,2)
 z=r.rec(aa,bb,R(k,2),tt,R(K,2),leg)
 assert not z.has((-1)**n),z
 val=S.simplify(S.limit(z,n,S.oo));assert not val.has(S.oo,S.zoo,S.nan,n),val
 return val
@ft.lru_cache(None)
def algebra(x):
 x=S.simplify(x)
 if x.is_Rational:return C.Interval(F(int(x.p),int(x.q)))
 if x.is_Add:
  a=C.Interval(0)
  for y in x.args:a=a+algebra(y)
  return a
 if x.is_Mul:
  a=C.Interval(1)
  for y in x.args:a=a*algebra(y)
  return a
 if x.is_Pow:
  b,p=x.args
  if p.is_Integer:
   a=C.Interval(1);z=algebra(b)
   for _ in range(abs(int(p))):a=a*z
   return a if p>=0 else C.Interval(1)/a
  if p in [R(1,2),R(-1,2)]:
   a=algebra(b).sqrt();return a if p>0 else C.Interval(1)/a
 return C.real_alg(x)
def ball(M):return C.mat([algebra(x) for x in M],M.shape)
@ft.lru_cache(None)
def cg(a,b,c,p,q,z):return r.cg(*[R(x,2) for x in (a,b,c,p,q,z)])
@ft.lru_cache(None)
def U(s,J,M):
 a,b,c,d=s;st=states(a,b);pp=pas(c,d);labs=[];cols=[]
 for k in sorted({k for k,m in st}):
  for l in range(abs(c-d),c+d+1,2):
   if abs(k-l)>J or k+l<J or (k+l-J)%2:continue
   z=S.Matrix([cg(c,d,l,p,q,p+q)*cg(k,l,J,m,p+q,M) if kk==k else 0 for kk,m in st for p,q in pp]);assert z.dot(z)==1,(s,J,M,k,l);cols.append(z);labs.append((k,l))
 return S.Matrix.hstack(*cols),labs
@ft.lru_cache(None)
def ub(s,J,M):return ball(U(s,J,M)[0])
@ft.lru_cache(None)
def pair_ins(a,b,ao,bo,i):
 assert (a!=ao)+(b!=bo)==1
 leg=0 if a!=ao else 1; t=ao if leg==0 else bo;inp=states(a,b);out=states(ao,bo);q=1-2*i
 vals=[]
 for K,z in out:
  for k,m in inp:
   vals.append(cg(k,1,K,m,q,z)*rec_limit(a,b,k,t,K,leg) if z==m+q and abs(k-K)==1 else S.Integer(0))
 return C.mat([algebra(x) for x in vals],(len(out),len(inp)))
@ft.lru_cache(None)
def leg(s,t,l,i):
 if l<2:return pair_ins(*s[:2],*t[:2],i).kron(C.eye((s[2]+1)*(s[3]+1)))
 A=C.eye(len(states(*s[:2])));B=C.leg(s[l],t[l],i)
 return A.kron(B).kron(C.eye(s[3]+1)) if l==2 else A.kron(C.eye(s[2]+1)).kron(B)
@ft.lru_cache(None)
def Dlarge(a,b):
 # D_A/(2n) in the fixed low pair basis; difference d=(a-b)/2.
 st=states(a,b);ix={x:i for i,x in enumerate(st)};z=S.zeros(len(st));p=S.zeros(len(st));d=R(a-b,2)
 for (k,m),i in ix.items():
  K=R(k,2);M=R(m,2)
  if k:z[i,i]=d*M/(K*(K+1))
  if (k+2,m) in ix:
   u=K+1;v=S.sqrt((u*u-d*d)*(u*u-M*M)/(u*u*(2*K+1)*(2*K+3)));z[ix[k+2,m],i]=z[i,ix[k+2,m]]=v
  if (k,m+2) in ix:p[ix[k,m+2],i]=S.sqrt((K-M)*(K+M+1))
 dp=z*p-p*z
 return z,dp,dp.T
@ft.lru_cache(None)
def volume(s,J,M):
 u,labs=U(s,J,M);A=Dlarge(*s[:2]);B=r.passive_D(R(s[2],2),R(s[3],2));D=S.kronecker_product(A[0],B[0])+(S.kronecker_product(A[1],B[2])+S.kronecker_product(A[2],B[1]))/2
 D=(u.T*D*u).applyfunc(S.simplify);h=S.diag(*[R(k*(k+2)+l*(l+2),8) for k,l in labs]);Q=(h*D-D*h)/8;Z=(-Q*Q).applyfunc(S.simplify);x=S.Symbol('x');p=S.Poly(Z.charpoly(x).as_expr(),x).sqf_part();assert all(t.is_Rational for t in p.all_coeffs()),p
 roots=p.intervals(eps=R(1,2**(C.BITS+20)));assert len(roots)==p.degree() and all(m==1 for _,m in roots)
 ri=[C.Interval(a,b) for (a,b),_ in roots];assert all(a.a>=0 for a in ri);d=Z.rows;out=C.zeros(d,d)
 Zb=ball(Z)
 for i,v in enumerate(ri):
  if v.a==v.b==0:continue
  A=C.eye(d);den=C.Interval(1)
  for j,w in enumerate(ri):
   if i==j:continue
   A=A@(Zb-C.eye(d).mul(w));den=den*(v-w)
  out=out+A.mul(v.sqrt().sqrt()/den)
 return out
@ft.lru_cache(None)
def cv(s,l,i,j):
 # only -hVh^-1 part; I*V cancels in signed spur sum.
 out=C.zeros(ub(s,0,0).c.shape[0],ub(s,0,0).c.shape[1]);G=ub(s,0,0)
 for y in [s[l]-1,s[l]+1]:
  if l>=2 and y<0:continue
  t=list(s);t[l]=y;t=tuple(t);Uj=ub(t,1,2*j-1);V=volume(t,1,2*j-1)
  # high-spin dimension ratio tends to one; small ratio exact.
  w=F(1) if l<2 else F(y+1,s[l]+1)
  L=leg(t,s,l,i);Rj=leg(t,s,l,j);out=out-(L@Uj@V@Uj.T@Rj.T@G).mul(w)
 return out
@ft.lru_cache(None)
def high_transfer(s,t,ops):
 now=list(s);A=C.eye(ub(s,0,0).c.shape[0])
 for l,i in ops:
  new=now.copy();new[l]=t[l];A=leg(tuple(now),tuple(new),l,i)@A;now=new
 assert tuple(now)==t
 return A
@ft.lru_cache(None)
def low_transfer(s,t,ops):
 ops=dict(ops);return C.kron([C.leg(a,b,ops[l]) if l in ops else C.eye(a+1) for l,(a,b) in enumerate(zip(s,t))])
@ft.lru_cache(None)
def remote(s,t,ops,high):
 if high:return ub(t,0,0).T@high_transfer(s,t,ops)@ub(s,0,0)
 return C.basis(0,t).T@low_transfer(s,t,ops)@C.basis(0,s)
@ft.lru_cache(None)
def root(s,t,ops,spurs,i,j):
 Gs=ub(s,0,0);Gt=ub(t,0,0);L=high_transfer(s,t,ops)
 ci=C.zeros(*Gs.c.shape);co=C.zeros(*Gt.c.shape)
 for l,sg in spurs:
  ci=ci+cv(s,l,j,i).mul(sg);co=co+cv(t,l,i,j).mul(sg)
 return Gt.T@L@ci+co.T@L@Gs
# use n=4 representative, two large legs are on the original square q1
N=4
@ft.lru_cache(None)
def block(s,t,q):
 a,b=q;nodes=tuple(sorted([0,a,b,a^b]));high=set([0,a if a in (1,2) else b]);ls={};lt={};orders={}
 for v in nodes:
  order=tuple(sorted(range(4),key=lambda l:(P.edge(v,P.N[v][l]) not in scan.q1,l))) if v in high else tuple(range(4));orders[v]=order
  ss=P.local(s,v);tt=P.local(t,v);ls[v]=tuple(ss[l]-(2*N if v in high and k<2 else 0) for k,l in enumerate(order));lt[v]=tuple(tt[l]-(2*N if v in high and k<2 else 0) for k,l in enumerate(order))
 spurs=tuple((orders[0].index(P.N[0].index(c)),C.F.signs(a,b,c)) for c in P.N[0] if c not in q)
 di=math.prod(len(P.ks(P.local(s,v))) for v in nodes);do=math.prod(len(P.ks(P.local(t,v))) for v in nodes);out=C.zeros(do,di)
 for orient,path in [(1,(0,a,a^b,b,0)),(-1,(0,b,a^b,a,0))]:
  ed=list(zip(path,path[1:]));amp=C.Interval(1)
  for x,y in ed:
   k=P.edge(x,y)
   if k not in scan.q1:amp=amp*C.Interval(F(s[k]+1,t[k]+1)).sqrt()
  for aux in it.product(range(2),repeat=5):
   ops={v:[] for v in nodes};f=orient
   for (x,y),i,j in zip(ed,aux[:-1],aux[1:]):
    f*=(-1)**j*(1 if x<y else -1)
    ops[x].append((orders[x].index(P.N[x].index(y)),i));ops[y].append((orders[y].index(P.N[y].index(x)),1-j))
   # commuting distinct leg insertions; canonical sort for caching
   ops={v:tuple(sorted(o)) for v,o in ops.items()};z=root(ls[0],lt[0],ops[0],spurs,aux[0],aux[-1])
   for v in nodes[1:]:z=z.kron(remote(ls[v],lt[v],ops[v],v in high))
   out=out+z.mul(amp*C.Interval(F(f,3)))
 return out

def certify(i):
 p,q=scan.groups[i];ed=scan.edges(q);ix=scan.q1.index(ed[0]);u=list(p);u[ix]=2-u[ix];u=tuple(u);t,v=scan.target(N,p),scan.target(N,u);parts=[]
 for vals in it.product([0,2],repeat=3):
  s=list(t)
  for k,x in zip(ed,(2*N-1,)+vals):s[k]=x
  s=tuple(s)
  if not all(P.ks(P.local(s,w)) for w in range(16)):continue
  A=block(s,t,q);B=block(s,v,q);parts.append(C.Ball(np.vstack([A.c,B.c]),max(A.r,B.r)))
 Rb=C.Ball(np.column_stack([a.c for a in parts]),max(a.r for a in parts));G=Rb@Rb.T;g=G.to_float();ev=np.linalg.eigvalsh(g);floor=F(math.floor(.8*ev[0]*1000000),1000000)
 print('group',i,'shape',Rb.c.shape,'limit eigmin',ev[0],flush=True);assert floor>0
 L=np.linalg.cholesky(g-float(floor)*np.eye(len(g)));Lb=C.Ball(np.array([int(F(float(x))*C.SCALE) for x in L.flat],dtype=object).reshape(L.shape));err=F((G-C.eye(len(g)).mul(floor)-Lb@Lb.T).norminf_units(),C.SCALE);gap=floor-err;assert gap>0
 return {'group':i,'shape':list(Rb.c.shape),'numeric_gap_limit_R_over_sqrt_2n':float(ev[0]),'certified_gap_lower':str(gap),'certified_gap_lower_decimal':float(gap),'entry_radius':str(F(Rb.r,C.SCALE)),'cholesky_residual_upper':str(err)}
if __name__=='__main__':
 out=H/'limit_repair_certificate.json';data=json.loads(out.read_text()) if out.exists() else {'scope':__doc__,'groups':[]};start=time.time()
 for i in range(int(sys.argv[1]) if len(sys.argv)>1 else 0,int(sys.argv[2]) if len(sys.argv)>2 else 8):
  if any(x['group']==i for x in data['groups']):continue
  data['groups'].append(certify(i));out.write_text(json.dumps(data,indent=2)+'\n');print('elapsed',time.time()-start,flush=True)
