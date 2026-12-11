"""Reduced analytic SU(2) recoupling of the original V4 uniform-square ray.
All variable spin dependence is in finite Racah products, low-J volume blocks.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sympy as S, numpy as np, itertools as it, functools as ft, math, json
from pathlib import Path
from sympy.physics.wigner import clebsch_gordan, wigner_6j
n=S.Symbol('n',integer=True,positive=True); u=S.Symbol('u',positive=True)
R=S.Rational

def sign(e):
 e=S.expand(e); a=e.coeff(n); b=e.subs(n,0)
 assert a.is_Integer and b.is_Integer,(e,a,b)
 return S.Integer(-1)**int(b) * (S.Integer(-1)**n if int(a)%2 else 1)
def maxinf(xs):return max(xs,key=lambda x:(S.expand(x).coeff(n),S.expand(x).subs(n,0)))
def mininf(xs):return min(xs,key=lambda x:(S.expand(x).coeff(n),S.expand(x).subs(n,0)))
def fratio(num,den):
 groups={}
 for a,c in [(x,1) for x in num]+[(x,-1) for x in den]:
  a=S.expand(a); k=a.coeff(n); b=a.subs(n,0);assert k.is_Integer and b.is_Integer,(a,k,b)
  groups.setdefault(k,[]).append((int(b),c))
 out=S.Integer(1)
 for k,v in groups.items():
  if k==0:
   for b,c in v:out*=S.factorial(b)**c
   continue
  assert sum(c for b,c in v)==0,(k,v,num,den)
  base=min(b for b,c in v)
  for b,c in v:
   for z in range(base+1,b+1):out*=(k*n+z)**c
 return S.factor(out)
def tri(a,b,c):return [a+b-c,a-b+c,-a+b+c],[a+b+c+1]
@ft.lru_cache(None)
def six(a,b,c,d,e,f):
 # Racah {a b c; d e f}. Triangles (a,b,c), (a,e,f), (d,b,f), (d,e,c)
 # Combine factorials inside square root with the square of each summand,
 # or use ratio between neighboring summands. All variable terms are balanced.
 tris=[tri(*t) for t in [(a,b,c),(a,e,f),(d,b,f),(d,e,c)]]
 xs=[a+b+c,a+e+f,d+b+f,d+e+c]; ys=[a+b+d+e,a+c+d+f,b+c+e+f]
 lo=maxinf(xs);hi=mininf(ys); count=S.expand(hi-lo)
 assert count.is_Integer,(lo,hi)
 if count<0:return S.Integer(0)
 if any(mininf(q[0]).subs(n,100)<0 for q in tris):return S.Integer(0)
 tn=sum([q[0] for q in tris],[]);td=sum([q[1] for q in tris],[])
 # factor base summand; all triangle factorials multiplied by its square
 z=lo; sn=[z+1];sd=[z-x for x in xs]+[y-z for y in ys]
 b2=fratio(tn+sn*2,td+sd*2)
 fac=sign(z)*S.sqrt(b2);s=S.Integer(1);p=S.Integer(1)
 for i in range(1,int(count)+1):
  z=lo+i;p*=-(z+1)*S.prod(y-z+1 for y in ys)/S.prod(z-x for x in xs);p=S.factor(p);s+=p
 return S.factor(fac*S.factor(s))
@ft.lru_cache(None)
def rec(a,b,k,t,K,leg):
 # one spin-half insertion into first or second member of the pair
 if leg==0:
  return S.factor(sign(a+b-k+b+a+R(1,2)+K+b+t-K)*S.sqrt((2*k+1)*(2*t+1))*six(b,a,k,R(1,2),K,t))
 return S.factor(sign(a+b+R(1,2)+K)*S.sqrt((2*k+1)*(2*t+1))*six(a,b,k,R(1,2),K,t))
@ft.lru_cache(None)
def cg(a,b,c,p,q,r):
 if p+q!=r or abs(p)>a or abs(q)>b or abs(r)>c:return S.Integer(0)
 return clebsch_gordan(a,b,c,p,q,r)
def ms(k):return [k-i for i in range(int(2*k)+1)]
# active low-k basis
states=[(S.Integer(k),S.Integer(p)) for k in range(3) for p in range(-k,k+1)];idx={x:i for i,x in enumerate(states)}
@ft.lru_cache(None)
def pair_symbolic(delta,k,kp,q1,q2,p):
 # input j=n +/-1/2, output j'=n, delta=t-s = +/- 1/2
 a=b=n-delta;t=n; p2=p+q1+q2
 if abs(p2)>kp:return S.Integer(0)
 val=0
 for K in set([k-R(1,2),k+R(1,2)])&set([kp-R(1,2),kp+R(1,2)]):
  if K<0 or abs(p+q1)>K:continue
  c1=cg(k,R(1,2),K,p,q1,p+q1);c2=cg(K,R(1,2),kp,p+q1,q2,p2)
  if c1 and c2:val+=c1*c2*rec(a,b,k,t,K,0)*rec(t,b,K,t,kp,1)
 return S.factor(val)

def validate_rec():
 for delta in [-R(1,2),R(1,2)]:
  for k0 in range(3):
   for K0 in [k0-R(1,2),k0+R(1,2)]:
    if K0<0:continue
    for which in (0,1):
     a,b,k,K=(n-delta,n-delta,S.Integer(k0),K0) if which==0 else (n,n-delta,K0,S.Integer(k0))
     r=rec(a,b,k,n,K,which)
     for N in (3,4):
      aa,bb=a.subs(n,N),b.subs(n,N);tt=S.Integer(N)
      total=0
      for p in ms(aa):
       for q in ms(bb):
        for z in [R(1,2),-R(1,2)]:
         if p+q+z!=K:continue
         old=cg(aa,bb,k,p,q,p+q)*cg(k,R(1,2),K,p+q,z,K)
         if which==0:new=cg(aa,R(1,2),tt,p,z,p+z)*cg(tt,bb,K,p+z,q,K)
         else:new=cg(bb,R(1,2),tt,q,z,q+z)*cg(aa,tt,K,p,q+z,K)
         total+=old*new
      assert S.simplify(r.subs(n,N)-total)==0,(delta,k,K,which,N,r,total)
 print('recoupling identities validated',flush=True)
if __name__=='__main__':validate_rec()

# Small active-pair and passive-pair magnetic basis, independent of n.
I=S.I
Jz=S.diag(*[p for k,p in states]); Jp=S.zeros(9)
for (k,p),i in idx.items():
 if p<k:Jp[idx[k,p+1],i]=S.sqrt((k-p)*(k+p+1))
Jm=Jp.T
@ft.lru_cache(None)
def active_D(z):
 # z=1/(2j+1); divide D_A by 2j+1
 Dz=S.zeros(9)
 for k,p in states:
  if k<2:
   a=S.sqrt((1-(k+1)**2*z**2)*((k+1)**2-p**2)/((2*k+1)*(2*k+3)))
   Dz[idx[k+1,p],idx[k,p]]=Dz[idx[k,p],idx[k+1,p]]=a
 Dp=Dz*Jp-Jp*Dz;Dm=Dp.T
 return Dz,Dp,Dm
@ft.lru_cache(None)
def spin_mats(j):
 p=S.zeros(int(2*j+1));mm=ms(j)
 for i,m in enumerate(mm):
  if m<j:p[i-1,i]=S.sqrt((j-m)*(j+m+1))
 return S.diag(*mm),p,p.T
@ft.lru_cache(None)
def passive_D(a,b):
 A=spin_mats(a);B=spin_mats(b);Ia=S.eye(int(2*a+1));Ib=S.eye(int(2*b+1));return [S.kronecker_product(x,Ib)-S.kronecker_product(Ia,y) for x,y in zip(A,B)]
@ft.lru_cache(None)
def coupled_small(a,b,J,M):
 pas=list(it.product(ms(a),ms(b)));cols=[];labs=[]
 for k in map(S.Integer,range(3)):
  for l2 in range(int(2*abs(a-b)),int(2*(a+b))+1,2):
   l=R(l2,2)
   if abs(k-l)>J or k+l<J:continue
   v=S.Matrix([cg(a,b,l,p,q,p+q)*cg(k,l,J,m,p+q,M) for kk,m in states for p,q in pas]);v=S.Matrix([x if states[i//len(pas)][0]==k else 0 for i,x in enumerate(v)])
   assert v.dot(v)==1,(k,l,a,b,J,M)
   cols.append(v);labs.append((k,l))
 U=S.Matrix.hstack(*cols);assert U.T*U==S.eye(len(cols));return U,labs
@ft.lru_cache(None)
def Qsmall(a,b,J,M,z):
 A=active_D(z);B=passive_D(a,b);D=S.kronecker_product(A[0],B[0])+(S.kronecker_product(A[1],B[2])+S.kronecker_product(A[2],B[1]))/2
 U,labs=coupled_small(a,b,J,M);D=(U.T*D*U).applyfunc(S.simplify);h=S.diag(*[(k*(k+1)+l*(l+1))/2 for k,l in labs]);return ((h*D-D*h)/(8*I)).applyfunc(S.simplify)
@ft.lru_cache(None)
def Vlead(a,b,J,M):
 Q=Qsmall(a,b,J,M,S.Integer(0));Q2=(Q*Q).applyfunc(S.simplify);ev=Q2.eigenvals();print('Vlead',a,b,J,M,'Q=',Q,'Q2 spectrum=',ev,flush=True)
 assert 0 not in ev, (a,b,Q)
 Z=S.zeros(Q.rows)
 for x in ev:
  P=S.eye(Q.rows)
  for y in ev:
   if x!=y:P=P*(Q2-y*S.eye(Q.rows))/(x-y)
  Z+=x**R(1,4)*P
 return Z.applyfunc(S.simplify)
if __name__=='__main__':
 for a,b in [(R(1,2),R(1,2)),(S.Integer(0),R(1,2)),(S.Integer(1),R(1,2)),(R(1,2),S.Integer(0)),(R(1,2),S.Integer(1))]:
  J=0 if a==b else R(1,2);Vlead(a,b,J,J)

# Compute only O(1) and O(1/n) terms from exact finite Racah expressions.
@ft.lru_cache(None)
def rec_series(a,b,k,t,K,leg):
 z=rec(a,b,k,t,K,leg);assert not z.has((-1)**n),z
 w=S.series(z.subs(n,1/u),u,0,2).removeO().expand();return w.coeff(u,0),w.coeff(u,1)
@ft.lru_cache(None)
def pair_series(delta,i,j):
 a=b=n-delta;t=n;q1=R(1-2*i,2);q2=R(1-2*j,2);A=S.zeros(9);B=S.zeros(9)
 for (k,p),c in idx.items():
  p2=p+q1+q2
  for kp in map(S.Integer,range(3)):
   if (kp,p2) not in idx:continue
   v0=v1=0
   for K in set([k-R(1,2),k+R(1,2)])&set([kp-R(1,2),kp+R(1,2)]):
    if K<0 or abs(p+q1)>K:continue
    c1=cg(k,R(1,2),K,p,q1,p+q1);c2=cg(K,R(1,2),kp,p+q1,q2,p2)
    if not c1*c2:continue
    l0,l1=rec_series(a,b,k,t,K,0);r0,r1=rec_series(t,b,K,t,kp,1)
    v0+=c1*c2*l0*r0;v1+=c1*c2*(l0*r1+l1*r0)
   A[idx[kp,p2],c]=S.simplify(v0);B[idx[kp,p2],c]=S.simplify(v1)
 return A,B
@ft.lru_cache(None)
def pair_numeric(delta,i,j,N):
 q1=R(1-2*i,2);q2=R(1-2*j,2);A=np.zeros((9,9))
 for (k,p),c in idx.items():
  p2=p+q1+q2
  for kp in map(S.Integer,range(3)):
   if (kp,p2) in idx:A[idx[kp,p2],c]=float(pair_symbolic(delta,k,kp,q1,q2,p).subs(n,N))
 return A
@ft.lru_cache(None)
def small_leg(s,t,i):return S.Matrix([[cg(s,R(1,2),t,m,R(1-2*i,2),z) for m in ms(s)] for z in ms(t)])
@ft.lru_cache(None)
def V_exact(a,b,J,M,z):
 Q=Qsmall(a,b,J,M,z);return Q
# Symbolic use formal roots X,Y for the charged 4x4 volume. Their exact values
# are substituted only when enclosing the final scalar constants.
X,Y=S.symbols('X Y',positive=True)
@ft.lru_cache(None)
def volume_symbolic(a,b,M):
 Q=Qsmall(a,b,R(1,2),M,S.Integer(0));Q2=(Q*Q).applyfunc(S.simplify);ev=list(Q2.eigenvals())
 if len(ev)==1:return ev[0]**R(1,4)*S.eye(Q.rows)
 assert len(ev)==2
 lo=(69-3*S.sqrt(129))/512;hi=(69+3*S.sqrt(129))/512
 assert set(ev)=={lo,hi}
 return (X*(hi*S.eye(Q.rows)-Q2)/(hi-lo)+Y*(Q2-lo*S.eye(Q.rows))/(hi-lo)).applyfunc(S.expand)
G=coupled_small(R(1,2),R(1,2),0,0)[0]
@ft.lru_cache(None)
def CV_symbolic(i,j):
 C=S.zeros(36,2)
 for l,sg in [(0,-1),(1,1)]:
  for y in [S.Integer(0),S.Integer(1)]:
   a,b=(y,R(1,2)) if l==0 else (R(1,2),y)
   M=R(2*j-1,2);U,_=coupled_small(a,b,R(1,2),M)
   w=(2*y+1)/2;V=volume_symbolic(a,b,M)
   Li=small_leg(y,R(1,2),i);Lj=small_leg(y,R(1,2),j)
   Li=S.kronecker_product(S.eye(9),Li,S.eye(2)) if l==0 else S.kronecker_product(S.eye(9),S.eye(2),Li)
   Lj=S.kronecker_product(S.eye(9),Lj,S.eye(2)) if l==0 else S.kronecker_product(S.eye(9),S.eye(2),Lj)
   C-=sg*w*Li*U*V*U.T*Lj.T*G
 return C.applyfunc(S.expand)
@ft.lru_cache(None)
def CV_numeric(i,j,N):
 C=np.zeros((36,2),complex);GG=np.array(G,dtype=float)
 for l,sg in [(0,-1),(1,1)]:
  for y in [S.Integer(0),S.Integer(1)]:
   a,b=(y,R(1,2)) if l==0 else (R(1,2),y)
   M=R(2*j-1,2);U=np.array(coupled_small(a,b,R(1,2),M)[0],dtype=float)
   Q=np.array(Qsmall(a,b,R(1,2),M,1/(2*N+1)),dtype=complex)*(2*float(N)+1);ev,vec=np.linalg.eigh(Q);V=(vec*np.sqrt(abs(ev)))@vec.conj().T
   Li=np.array(small_leg(y,R(1,2),i),dtype=float);Lj=np.array(small_leg(y,R(1,2),j),dtype=float)
   Li=np.kron(np.eye(9),np.kron(Li,np.eye(2)) if l==0 else np.kron(np.eye(2),Li));Lj=np.kron(np.eye(9),np.kron(Lj,np.eye(2)) if l==0 else np.kron(np.eye(2),Lj));C-=sg*float((2*y+1)/2)*Li@U@V@U.T@Lj.T@GG
 return C
NBR={v:sorted(v^a for a in [1,2,4,8]) for v in [0,1,2,3]}
# Original local conventions: incoming epsilon and transpose on reversed edge.
# Each descending edge contributes an overall normalization factor, combined below.
def operations(path,aux,delta):
 ops={v:[None,None] for v in [0,1,2,3]};factor=1
 for x,y,i,j in zip(path,path[1:],aux,aux[1:]):
  if x<y:
   ops[x][NBR[x].index(y)]=i;ops[y][NBR[y].index(x)]=1-j;factor*=(-1)**j
  else:
   ops[x][NBR[x].index(y)]=i;ops[y][NBR[y].index(x)]=1-j;factor*=-(-1)**j
 return ops,factor

def block_numeric(N,delta):
 out=np.zeros((16,16),complex);GG=np.array(G,dtype=float)
 for orient,path in [(1,[0,1,3,2,0]),(-1,[0,2,3,1,0])]:
  for aux in it.product(range(2),repeat=5):
   ops,f=operations(path,aux,delta);i,j=aux[0],aux[-1]
   P=np.kron(pair_numeric(delta,*ops[0],N),np.eye(4));src=GG.T@P@CV_numeric(j,i,N-delta)+CV_numeric(i,j,N).conj().T@P@GG
   for v in [1,2,3]:src=np.kron(src,GG.T@np.kron(pair_numeric(delta,*ops[v],N),np.eye(4))@GG)
   out+=1j/3*orient*f*float(((2*(N-delta)+1)/(2*N+1))**2)*src
 return out

def verify_numeric():
 import sys
 sys.path.insert(0,str(Path(__file__).resolve().parent/'v4'));import reduced_ray as v4
 for N in (2,3,5):
  for d in [R(1,2),-R(1,2)]:
   A=block_numeric(S.Integer(N),d);B=v4.block(v4.spin(int(2*(N-d))),v4.spin(2*N),*v4.Q)
   e=np.linalg.norm(A-B); print('numeric reference',N,d,e,flush=True);assert e<1e-10
  v4.clear()

def block_series(delta):
 # normalized by sqrt(2n+1); input charged-volume scale is
 # sqrt((2(n-delta)+1)/(2n+1))=1-delta/(2n)+O(n^-2).
 # Retain the exact monomial entries (row c xor 8) only.
 A=[0]*16;B=[0]*16
 for orient,path in [(1,[0,1,3,2,0]),(-1,[0,2,3,1,0])]:
  for aux in it.product(range(2),repeat=5):
   ops,f=operations(path,aux,delta);i,j=aux[0],aux[-1]
   P0,P1=[S.kronecker_product(m,S.eye(4)) for m in pair_series(delta,*ops[0])];Ci=CV_symbolic(j,i);Co=CV_symbolic(i,j).conjugate().T
   r0=(G.T*P0*Ci+Co*P0*G).applyfunc(S.expand);r1=(G.T*(P1-delta*P0/2)*Ci+Co*P1*G).applyfunc(S.expand)
   vs=[]
   for v in [1,2,3]:vs.append([(G.T*S.kronecker_product(m,S.eye(4))*G).applyfunc(S.simplify) for m in pair_series(delta,*ops[v])])
   for c in range(16):
    cs=[(c>>(3-v))&1 for v in range(4)];r=1-cs[0];a=r0[r,cs[0]];b=r1[r,cs[0]]
    for v in [1,2,3]:
     a0=vs[v-1][0][cs[v],cs[v]];a1=vs[v-1][1][cs[v],cs[v]];a,b=a*a0,b*a0+a*a1
    A[c]+=R(1,3)*orient*f*a;B[c]+=R(1,3)*orient*f*(b-2*delta*a)
 return [S.simplify(x) for x in A],[S.simplify(x) for x in B]

# Exact finite root factorization (no asymptotic approximation).  The 3 remote
# contractions are signed scalar factors g_{k} and never vanish for n>=1.
z=S.Symbol('z',real=True);v0,aa,bb=S.symbols('v0 aa bb',real=True)
@ft.lru_cache(None)
def CV_param(i,j):
 C=S.zeros(36,2)
 for l,sg in [(0,-1),(1,1)]:
  for y in [S.Integer(0),S.Integer(1)]:
   a,b=(y,R(1,2)) if l==0 else (R(1,2),y);M=R(2*j-1,2);U,_=coupled_small(a,b,R(1,2),M)
   Q=Qsmall(a,b,R(1,2),M,z);V=v0*S.eye(Q.rows) if y==0 else aa*S.eye(Q.rows)+bb*(Q*Q).applyfunc(S.simplify)
   Li=small_leg(y,R(1,2),i);Lj=small_leg(y,R(1,2),j)
   Li=S.kronecker_product(S.eye(9),Li,S.eye(2)) if l==0 else S.kronecker_product(S.eye(9),S.eye(2),Li)
   Lj=S.kronecker_product(S.eye(9),Lj,S.eye(2)) if l==0 else S.kronecker_product(S.eye(9),S.eye(2),Lj)
   C-=sg*(2*y+1)/2*Li*U*V*U.T*Lj.T*G
 return C.applyfunc(S.expand)
@ft.lru_cache(None)
def pair_full(delta,i,j):
 q1=R(1-2*i,2);q2=R(1-2*j,2);A=S.zeros(9)
 for (k,p),c in idx.items():
  p2=p+q1+q2
  for kp in map(S.Integer,range(3)):
   if (kp,p2) in idx:A[idx[kp,p2],c]=pair_symbolic(delta,k,kp,q1,q2,p)
 return A

def root_factors(delta):
 # separately collect the two contributions to the anticommutator
 U=S.zeros(2);V=S.zeros(2)
 for orient,path in [(1,[0,1,3,2,0]),(-1,[0,2,3,1,0])]:
  for aux in it.product(range(2),repeat=5):
   ops,f=operations(path,aux,delta);i,j=aux[0],aux[-1]
   if any(ops[v][0]==ops[v][1] for v in [1,2,3]):continue
   f*=(-1)**sum(ops[v][0] for v in [1,2,3]);P=S.kronecker_product(pair_full(delta,*ops[0]),S.eye(4))
   U+=orient*f*G.T*P*CV_param(j,i);V+=orient*f*CV_param(i,j).T*P*G
 U=U.applyfunc(S.simplify);V=V.applyfunc(S.simplify)
 return U,V
