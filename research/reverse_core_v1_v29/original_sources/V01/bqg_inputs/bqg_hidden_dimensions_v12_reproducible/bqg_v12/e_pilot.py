"""V10 numerical E pilot on V9 witness rows. Fixed root 0; no full H or KKV.
Reimplements reduced J=0,1/2 square-spur evaluator from pinned V9 sources.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import itertools as it, functools as ft, math, json
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh_tridiagonal
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan
V=range(16);E=tuple(sorted((v,v^(1<<a)) for v in V for a in range(4) if not(v>>a&1)));I={e:i for i,e in enumerate(E)};N={v:tuple(sorted(v^(1<<a) for a in range(4))) for v in V}
def edge(x,y):return I[tuple(sorted((x,y)))]
def local(s,v):return tuple(s[edge(v,w)] for w in N[v])
@ft.lru_cache(None)
def cg(a,b,c,m,n,p):return float(clebsch_gordan(*[Rational(x,2) for x in (a,b,c,m,n,p)])) if m+n==p else 0.
@ft.lru_cache(None)
def ks(s):
 a,b,c,d=s;return tuple(sorted(set(range(abs(a-b),a+b+1,2))&set(range(abs(c-d),c+d+1,2))))
def dims(s):return [len(ks(local(s,v))) for v in V]
@ft.lru_cache(None)
def ep(s):return np.fliplr(np.diag([(-1)**i for i in range(s+1)]))
@ft.lru_cache(None)
def pairvec(a,b,k,p):
 x=np.arange(a,-a-1,-2);y=p-x;mask=(abs(y)<=b)&((b-y)%2==0);x=x[mask];y=y[mask]
 if len(x)==0 or abs(p)>k or k<abs(a-b) or k>a+b or (a+b-k)%2:return np.zeros((a+1,b+1))
 A,B=a/2,b/2;X,Y=x/2,y/2;diag=A*(A+1)+B*(B+1)+2*X*Y
 off=np.sqrt((A+X[:-1])*(A-X[:-1]+1)*(B-Y[:-1])*(B+Y[:-1]+1));idx=(k-max(abs(a-b),abs(p)))//2
 if len(x)==1:v=np.ones(1)
 else:_,vv=eigh_tridiagonal(diag,off,select='i',select_range=(idx,idx));v=vv[:,0]
 if v[0]<0:v=-v
 z=np.zeros((a+1,b+1));z[(a-x)//2,(b-y)//2]=v;return z
@ft.lru_cache(None)
def coupled(s,J,M):
 a,b,c,d=s;out=[]
 for l in range(abs(c-d),c+d+1,2):
  for k in range(max(abs(a-b),abs(l-J)),min(a+b,l+J)+1):
   if (a+b-k)%2 or (k+l-J)%2 or abs(k-l)>J or k+l<J:continue
   z=np.zeros(tuple(x+1 for x in s))
   for p in range(-k,k+1,2):
    q=M-p
    if abs(q)>l or (l-q)%2:continue
    z+=cg(k,l,J,p,q,M)*np.einsum('ij,kl->ijkl',pairvec(a,b,k,p),pairvec(c,d,l,q))
   out.append((k,l,z))
 out.sort(key=lambda x:(x[0],x[1]));return np.stack([x[2] for x in out],axis=-1)
def axis(z,l,a):
 x=np.moveaxis(z,l,0);v=a@x.reshape(x.shape[0],-1);return np.moveaxis(v.reshape((a.shape[0],)+x.shape[1:]),0,l)
@ft.lru_cache(None)
def sing(v,s):
 z=coupled(s,0,0).astype(complex)
 for l,w in enumerate(N[v]):
  if w<v:z=axis(z,l,sp.csr_matrix(ep(s[l])))
 return z
@ft.lru_cache(None)
def sm(s):
 j=s/2;m=np.arange(s,-s-1,-2)/2;p=np.zeros((s+1,s+1),complex)
 for c in range(1,s+1):p[c-1,c]=math.sqrt(j*(j+1)-m[c]*(m[c]+1))
 return tuple(sp.csr_matrix(a) for a in ((p+p.T)/2,(p-p.T)/(2j),np.diag(m)))
def qapply(s,z):
 out=np.zeros(z.shape,complex)
 for r in range(4):
  tri=[i for i in range(4) if i!=r]
  for p in it.permutations(range(3)):
   x=z
   for i,l in enumerate(tri):x=axis(x,l,sm(s[l])[p[i]])
   out+=(-1)**(r+1+sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)))*x/4
 return out
@ft.lru_cache(None)
def volume(s,J,M):
 C=coupled(s,J,M);c=C.reshape(-1,C.shape[-1]);Q=c.T@qapply(s,C).reshape(c.shape);Q=(Q+Q.conj().T)/2
 ev,u=np.linalg.eigh(Q);tol=1000*np.finfo(float).eps*max(1,np.max(abs(ev)))*math.prod(x+1 for x in s)
 return c,(u*np.where(abs(ev)>tol,np.sqrt(abs(ev)),0))@u.conj().T
@ft.lru_cache(None)
def leg(s,t,i):
 m=np.arange(s,-s-1,-2);n=m+1-2*i;valid=abs(n)<=t;z=np.zeros((t+1,s+1))
 if t==s+1:val=np.sqrt((s+(1-2*i)*m+2)/(2*(s+1)))
 elif t==s-1:val=(-1 if i==0 else 1)*np.sqrt((s-(1-2*i)*m)/(2*(s+1)))
 else:raise ValueError((s,t))
 z[(t-n[valid])//2,np.arange(s+1)[valid]]=val[valid];return sp.csr_matrix(z)
@ft.lru_cache(None)
def cvsing(s,l):
 z=sing(0,s);d=z.shape[-1];out=np.zeros((2,2)+z.shape,complex);c,W=volume(s,0,0);vv=(c@W).reshape(z.shape)
 for i in range(2):out[i,i]=vv
 x=s[l]
 for y in (x-1,x+1):
  if y<0:continue
  t=list(s);t[l]=y;t=tuple(t)
  for j in range(2):
   z1=axis(z,l,leg(y,x,j).T);c,W=volume(t,1,2*j-1);z2=z1.reshape(-1,d);coeff=c.T@z2
   assert np.linalg.norm(z2-c@coeff)<1e-9
   vz=(c@(W@coeff)).reshape(z1.shape)
   for i in range(2):out[i,j]-=(y+1)/(x+1)*axis(vz,l,leg(y,x,i))
 return out
def signs(a,b,c):
 r=next(i for i,w in enumerate(N[0]) if w not in (a,b,c));return (-1)**(r+sum(x>y for i,x in enumerate((a,b,c)) for y in (a,b,c)[i+1:]))
def move(v,z,s,ops):
 ss=list(s)
 for x,y,si,so,i,j in ops:
  l=N[v].index(y if x==v else x);assert ss[l]==si
  a=leg(si,so,i if v==x else j) if x<y else leg(so,si,j if v==y else i).T
  z=axis(z,l,a);ss[l]=so
 return z
def proj(b,z):return b.reshape(-1,b.shape[-1]).conj().T@z.reshape(-1,z.shape[-1])
def block(s,t,q):
 a,b=q;nodes=tuple(sorted((0,a,b,a^b)));ls={v:local(s,v) for v in nodes};lt={v:local(t,v) for v in nodes};bi={v:sing(v,ls[v]) for v in nodes};bo={v:sing(v,lt[v]) for v in nodes}
 ci=sum(signs(a,b,c)*cvsing(ls[0],N[0].index(c)) for c in N[0] if c not in q);co=sum(signs(a,b,c)*cvsing(lt[0],N[0].index(c)) for c in N[0] if c not in q);out=np.zeros((math.prod(x.shape[-1] for x in bo.values()),math.prod(x.shape[-1] for x in bi.values())),complex)
 for orient,path in [(1,(0,a,a^b,b,0)),(-1,(0,b,a^b,a,0))]:
  ed=list(zip(path,path[1:]));amp=math.prod(math.sqrt((s[edge(x,y)]+1)/(t[edge(x,y)]+1) if x<y else (t[edge(x,y)]+1)/(s[edge(x,y)]+1)) for x,y in ed)
  for ix in it.product(range(2),repeat=5):
   ops={v:[] for v in nodes}
   for (x,y),i,j in zip(ed,ix[:-1],ix[1:]):
    k=edge(x,y);o=(x,y,s[k],t[k],i,j);ops[x].append(o);ops[y].append(o)
   i,j=ix[0],ix[-1];z=proj(bo[0],move(0,ci[j,i],ls[0],ops[0]))+proj(co[i,j],move(0,bi[0],ls[0],ops[0]))
   for v in nodes[1:]:z=np.kron(z,proj(bo[v],move(v,bi[v],ls[v],ops[v])))
   out+=-.5j*orient*amp*z
 return -2*out/3,nodes
def parse(s):return tuple(int(x,16) for x in s)
def q_for(s,t):
 ed={i for i,(a,b) in enumerate(zip(s,t)) if a!=b};q=[(a,b) for a,b in it.combinations((1,2,4,8),2) if ed=={edge(0,a),edge(a,a^b),edge(a^b,b),edge(b,0)}];assert len(q)==1 and all(abs(a-b)==1 for a,b in zip(s,t) if a!=b);return q[0]
def lift(A,ns,s,t,union):
 # Insert identity on omitted spectator factors and order active vertices globally.
 ds,dt=dims(s),dims(t);other=tuple(v for v in union if v not in ns);assert all(ds[v]==dt[v] for v in other)
 order=ns+other;B=np.kron(A,np.eye(math.prod(ds[v] for v in other))).reshape([dt[v] for v in order]+[ds[v] for v in order]);p=[order.index(v) for v in union];return B.transpose(p+[len(order)+x for x in p]).reshape(math.prod(dt[v] for v in union),math.prod(ds[v] for v in union))
DATA='''41 66228028111101111111211111111111 76218018111101111111111111111111 0.0030919999999999984
43 66228028111121111111211111111111 76218018111121111111111111111111 0.0030919999999999984
44 86028228111101111111211111111111 76018218111101111111111111111111 0.038827999999999974
45 66228228111101111111211111111111 76218218111101111111111111111111 0.0013249999999999952
46 86028228111121111111211111111111 76018218111121111111111111111111 0.038827999999999974
47 66228228111121111111211111111111 76218218111121111111111111111111 0.0013249999999999952
56 77028128011110111111211111111111 67018118011110111111111111111111 0.00015199999999999995
57 77228128011110111111211111111111 67218118011110111111111111111111 0.002071999999999996
58 77028128011112111111211111111111 67018118011112111111111111111111 0.00015199999999999995
59 77228128011112111111211111111111 67218118011112111111111111111111 0.002071999999999996'''
def main():
 s=parse('76128128111111111111211111111111');data=[];nsall=set()
 for line in DATA.splitlines():
  i,t,o,g=line.split();t,o=parse(t),parse(o);qn,qo=q_for(s,t),q_for(o,t);a,an=block(s,t,qn);b,bn=block(o,t,qo);sv=np.linalg.svd(b,compute_uv=False);assert sv[-1]**2/8>float(g)-1e-12;nsall.update(an+bn);data.append((int(i),t,o,a,an,b,bn,qn,qo,float(g)))
 union=tuple(sorted(nsall));D=math.prod(dims(s)[v] for v in union);spect=math.prod(dims(s)[v] for v in V if v not in union);print('active union',union,'D',D,'spectator',spect,flush=True)
 rows=[];stack=[];newstack=[];maps={}
 for i,t,o,a,an,b,bn,qn,qo,g in data:
  A=lift(a,an,s,t,union);B=lift(b,bn,o,t,union);u,sv,_=np.linalg.svd(B,full_matrices=False);assert sv[-1]>1e-10;R=A-u@(u.conj().T@A);stack.append(R);newstack.append(A);sa=np.linalg.svd(A,compute_uv=False);sr=np.linalg.svd(R,compute_uv=False);rank=lambda x:int(sum(x>1e-10));r=dict(i=i,new_square=qn,old_square=qo,new_active_shape=a.shape,old_active_shape=b.shape,old_sigma_min=float(sv[-1]),old_normalized_gram_lower=g,new_rank=rank(sa),old_rank=rank(sv),outside_old_image_rank=rank(sr),outside_old_image_norm=float(np.linalg.norm(R)),spectator=spect);rows.append(r);maps[f'A{i}']=a;maps[f'B{i}']=b;print(r,flush=True)
 S=np.vstack(stack);A=np.vstack(newstack);sv=np.linalg.svd(S,compute_uv=False);sa=np.linalg.svd(A,compute_uv=False);rank=lambda x:int(sum(x>1e-10));res=dict(scope=__doc__,candidate=list(s),union=union,active_dim=D,spectator=spect,rows=rows,stack_shape=S.shape,stack_rank=rank(sv),stack_nullity=D-rank(sv),stack_smallest_nonzero=float(sv[rank(sv)-1]) if rank(sv) else 0,stack_max_zero=float(sv[rank(sv)]) if rank(sv)<len(sv) else 0,new_stack_rank=rank(sa),joint_cancelling_dimension=(D-rank(sv))*spect)
 H=Path(__file__).parent;(H/'e_pilot_results.json').write_text(json.dumps(res,indent=2)+'\n');np.savez_compressed(H/'e_pilot_blocks.npz',**maps);print(json.dumps({k:v for k,v in res.items() if k!='rows'}),flush=True)
if __name__=='__main__':main()
