"""V56 KKV formula continued to two intersecting squares with fixed unique midpoint.
Numerical only: all 24 signed triples, both orders, Hermitian completion.
"""
import itertools as it,functools as ft,math,json,time
from pathlib import Path
import numpy as np
import e_pilot as P
import frontier as F
from parallel_E import sector,planes,transverse
H=Path(__file__).parent
ed=lambda q:F.QS[q]
nodes=lambda q:tuple(sorted((0,*q,q[0]^q[1])))
gd=lambda s,v:len(P.ks(P.local(s,v)))
dim=lambda s,v:math.prod(x+1 for x in P.local(s,v)) if v==0 else gd(s,v)
def replace(s,k,j):t=list(s);t[k]=j;return tuple(t)
def valid(s,t,q):return all(abs(a-b)==(i in ed(q)) for i,(a,b) in enumerate(zip(s,t)))
@ft.lru_cache(None)
def vol(s):
 d=math.prod(x+1 for x in s);Q=P.qapply(s,np.eye(d).reshape(tuple(x+1 for x in s)+(d,))).reshape(d,d);v,u=np.linalg.eigh((Q+Q.conj().T)/2);tol=1000*np.finfo(float).eps*d*max(1,np.max(abs(v)));return (u*np.where(abs(v)>tol,np.sqrt(abs(v)),0))@u.conj().T
@ft.lru_cache(None)
def basis(v,s):return P.sing(v,s).reshape(math.prod(x+1 for x in s),-1) if P.ks(s) else np.zeros((math.prod(x+1 for x in s),0),complex)
def axis(s,l,A):
 z=np.eye(1,dtype=complex)
 for i,x in enumerate(s):z=np.kron(z,A if i==l else np.eye(x+1))
 return z
@ft.lru_cache(None)
def cv(s,l):
 d=math.prod(x+1 for x in s);V=vol(s);out=np.zeros((2,2,d,d),complex);out[0,0]=V;out[1,1]=V;x=s[l]
 for y in (x-1,x+1):
  if y<0:continue
  t=list(s);t[l]=y;t=tuple(t);L=[axis(t,l,P.leg(y,x,i).toarray()) for i in range(2)]
  for i,j in it.product(range(2),repeat=2):out[i,j]-=(y+1)/(x+1)*(L[i]@vol(t)@L[j].conj().T)
 return out
@ft.lru_cache(None)
def localmat(v,s,ops):
 z=np.eye(math.prod(k+1 for k in s),dtype=complex);ss=list(s)
 for x,y,si,so,i,j in ops:
  l=P.N[v].index(y if x==v else x);assert ss[l]==si;a=P.leg(si,so,i if v==x else j).toarray() if x<y else P.leg(so,si,j if v==y else i).toarray().T;z=axis(tuple(ss),l,a)@z;ss[l]=so
 return z
@ft.lru_cache(None)
def term_K(s,t,q,free=None):
 ns=nodes(q);ls={v:P.local(s,v) for v in ns};lt={v:P.local(t,v) for v in ns};vs,vt=vol(ls[0]),vol(lt[0]);ci=np.zeros((2,2,len(vs),len(vs)),complex);co=np.zeros((2,2,len(vt),len(vt)),complex)
 for c in P.N[0]:
  if c not in q:
   sg=P.signs(*q,c);l=P.N[0].index(c);ci+=sg*cv(ls[0],l);co+=sg*cv(lt[0],l)
 result=[]
 for sg,path in [(1,(0,q[0],q[0]^q[1],q[1],0)),(-1,(0,q[1],q[0]^q[1],q[0],0))]:
  edges=list(zip(path,path[1:]));amp=math.prod(math.sqrt((s[P.edge(x,y)]+1)/(t[P.edge(x,y)]+1) if x<y else (t[P.edge(x,y)]+1)/(s[P.edge(x,y)]+1)) for x,y in edges)
  for idx in it.product(range(2),repeat=5):
   ops={v:[] for v in ns}
   for (x,y),i,j in zip(edges,idx[:-1],idx[1:]):
    k=P.edge(x,y);op=(x,y,s[k],t[k],i,j);ops[x].append(op);ops[y].append(op)
   l0=localmat(0,ls[0],tuple(ops[0]));i,j=idx[0],idx[-1];src=l0@ci[j,i]+co[j,i]@l0;src=(-.5j*sg*amp)*(vt@src-src@vs)
   if np.linalg.norm(src)<1e-14:continue
   rem=[]
   for v in ns[1:]:
    R=localmat(v,ls[v],tuple(ops[v]));R=basis(v,lt[v]).conj().T@R@basis(v,ls[v]) if v!=free else R;rem.append(R)
   if all(np.any(R) for R in rem):result.append((src,rem))
 return result
def kronrem(xs):
 z=np.ones((1,1),complex)
 for x in xs:z=np.kron(z,x)
 return z
@ft.lru_cache(None)
def K(s,t,q):
 ns=nodes(q);M=np.zeros((math.prod(dim(t,v) for v in ns),math.prod(dim(s,v) for v in ns)),complex)
 for src,rem in term_K(s,t,q):M+=np.kron(src,kronrem(rem))
 return M
@ft.lru_cache(None)
def CK(s,t,q,c):
 assert valid(s,t,q);ns=nodes(q);k=P.edge(0,c);x=s[k];w=t[k];l=P.N[0].index(c);ls=P.local(s,0);D=K(s,t,q);A=np.zeros((2,2,*D.shape),complex);A[0,0]=D;A[1,1]=D
 for y in (x-1,x+1):
  if y<0:continue
  u=replace(s,k,y)
  for z in (w-1,w+1):
   if z<0:continue
   v=replace(t,k,z)
   if not valid(u,v,q):continue
   weight=math.sqrt((y+1)*(z+1)/((x+1)*(w+1)));L=[axis(P.local(v,0),l,P.leg(z,w,i).toarray()) for i in range(2)];R=[axis(ls,l,P.leg(y,x,j).toarray().T) for j in range(2)];on=c in ns
   if on:
    lc=P.N[c].index(0);lc_s=P.local(s,c);lc_v=P.local(v,c);bc_in=basis(c,lc_s);bc_out=basis(c,P.local(t,c));RL=[bc_out.conj().T@axis(lc_v,lc,P.leg(z,w,i).toarray()) for i in range(2)];RR=[axis(lc_s,lc,P.leg(y,x,i).toarray().T)@bc_in for i in range(2)]
   else:assert x==w and y==z
   for src,rem0 in term_K(u,v,q,free=c if on else None):
    rem=rem0.copy()
    if on:
     ix=ns.index(c)-1;rem[ix]=sum(RL[j]@rem[ix]@RR[j] for j in range(2))
    Rprod=kronrem(rem)
    if np.linalg.norm(Rprod)<1e-14:continue
    for i,j in it.product(range(2),repeat=2):A[i,j]-=weight*np.kron(L[i]@src@R[j],Rprod)
 return np.block([[A[i,j] for j in range(2)] for i in range(2)])
def apply(M,active,union,s,t,X):
 ds=(2,)+tuple(dim(s,v) for v in union);dt=(2,)+tuple(dim(t,v) for v in union);ix=[0]+[1+union.index(v) for v in active];rest=[i for i in range(len(ds)) if i not in ix];order=ix+rest;assert all(ds[i]==dt[i] for i in rest);n=X.shape[1];XX=X.reshape(ds+(n,)).transpose(order+[len(ds)]).reshape(math.prod(ds[i] for i in ix),-1);YY=M@XX;return YY.reshape(tuple(dt[i] for i in order)+(n,)).transpose(list(np.argsort(order))+[len(ds)]).reshape(math.prod(dt),n)
def midpoint(s,t,first,last):
 a,b=set(ed(first)),set(ed(last));u=tuple((s[i]+t[i])//2 if i in a&b else t[i] if i in a else s[i] for i in range(32));assert all(abs(s[i]-t[i])==2 for i in a&b);assert valid(s,u,first) and valid(u,t,last);return u
def raw(s,t,q1,q2,union):
 ds=math.prod(gd(s,v) for v in union);dt=math.prod(gd(t,v) for v in union);emb=np.kron(basis(0,P.local(s,0)),np.eye(math.prod(gd(s,v) for v in union[1:])));pr=np.kron(basis(0,P.local(t,0)).conj().T,np.eye(math.prod(gd(t,v) for v in union[1:])));X=np.kron(np.eye(2),emb);C={};out=np.zeros((dt,ds),complex);terms=[]
 for c in P.N[0]:
  M=cv(P.local(s,0),P.N[0].index(c));C[c]=apply(np.block([[M[i,j] for j in range(2)] for i in range(2)]),(0,),union,s,s,X)
 for a,b,c in it.permutations(P.N[0],3):
  D=np.zeros((dt,ds),complex)
  for first,last in ((q1,q2),(q2,q1)):
   u=midpoint(s,t,first,last)
   if not all(gd(u,v) for v in union[1:]):continue
   v1=apply(CK(s,u,first,b),nodes(first),union,s,u,C[c]);v2=apply(CK(u,t,last,a),nodes(last),union,u,t,v1);n=v2.shape[0]//2;D+=pr@(v2[:n,:ds]+v2[n:,ds:])
  out+=P.signs(a,b,c)*D;terms.append(float(np.linalg.norm(D)))
 return out,terms

def verify(s,t,q1,q2):
 moved={k for k in transverse if t[k]!=1};assert len(moved)==3 and max(t[k] for k in moved)==3
 possible=[]
 for a,b in it.combinations_with_replacement(F.QS,2):
  aa,bb=set(ed(a)),set(ed(b));o={k:(-2,0,2) if k in aa&bb else (-1,1) for k in aa|bb}
  if all(t[k]-1 in o.get(k,(0,)) for k in transverse):possible.append((a,b))
 assert possible==[(q1,q2)],possible;act=set(ed(q1))|set(ed(q2));recovered=[]
 for p in planes:
  a={t[k] for k in p if k not in act};assert len(a)==1;recovered.append(a.pop())
 assert sector(recovered)==s

def main():
 start=time.monotonic();q1,q2=(1,4),(2,4);union=tuple(sorted(set(nodes(q1))|set(nodes(q2))));s=sector((1,1,1,1));a,b=set(ed(q1)),set(ed(q2));t=tuple(x+int(k in a)+int(k in b) for k,x in enumerate(s));assert F.dim(t);verify(s,t,q1,q2)
 u=midpoint(s,t,q1,q2);ns=nodes(q1);Pin=np.kron(basis(0,P.local(s,0)),np.eye(math.prod(gd(s,v) for v in ns[1:])));Pout=np.kron(basis(0,P.local(u,0)).conj().T,np.eye(math.prod(gd(u,v) for v in ns[1:])));A,_=P.block(s,u,q1);vs=P.volume(P.local(s,0),0,0)[1];vt=P.volume(P.local(u,0),0,0)[1];ref=np.kron(vt,np.eye(math.prod(gd(u,v) for v in ns[1:])))@(-1.5*A)-(-1.5*A)@np.kron(vs,np.eye(math.prod(gd(s,v) for v in ns[1:])));err=float(np.linalg.norm(Pout@K(s,u,q1)@Pin-ref));assert err<1e-10,err;print('K regression',err,flush=True)
 anti=[]
 for c in P.N[0]:
  e=float(np.linalg.norm(CK(s,u,q1,c)+CK(u,s,q1,c).conj().T));assert e<1e-9,e;anti.append(e)
 print('CK anti',anti,'seconds',time.monotonic()-start,flush=True)
 L,terms=raw(s,t,q1,q2,union);print('L',L.shape,np.linalg.norm(L),'elapsed',time.monotonic()-start,flush=True);R,rev=raw(t,s,q1,q2,union);B=16j/9*(L-R.conj().T);sv=np.linalg.svd(B,compute_uv=False);rank=int(sum(sv>1e-10));res=dict(scope=__doc__,s=list(s),t=list(t),q1=q1,q2=q2,active=union,shape=B.shape,K_regression=err,CK_anti=anti,L_norm=float(np.linalg.norm(L)),L_reverse_norm=float(np.linalg.norm(R)),B_norm=float(np.linalg.norm(B)),rank=rank,singular_values=sv.tolist(),forward_terms=terms,reverse_terms=rev,seconds=time.monotonic()-start);(H/'parallel_B_results.json').write_text(json.dumps(res,indent=2)+'\n');np.savez_compressed(H/'parallel_B_block.npz',B=B,L=L,Lr=R);print(json.dumps(res),flush=True)
if __name__=='__main__':main()
