#!/usr/bin/env python3
"""Complete the largest remaining block by checkpointed CK factors and adjoint identity.
K anti-Hermitian; CK=K-hKh^-1 anti-Hermitian. Thus L^dagger=-sum eps tr CV_c CK_a CK_b.
Use same forward CK factors for both terms, preserving all intermediate states.
"""
import os,sys,time,json,math,itertools as it
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
import complete_stack as C
M,F,P=C.M,C.F,C.P;HERE=C.HERE;s=C.s;t=tuple(C.rows[-1]['spins_out']);q1,q2=C.q1,C.q2;union=C.union
root=HERE/'last_factors';root.mkdir(exist_ok=True)
orders=[]
for first,last in ((q1,q2),(q2,q1)):
 u=tuple(t[i] if i in M.ed(first) else s[i] for i in range(32));orders.append(((s,u,first),(u,t,last)))
def task(i):
 o,step,c=i//8,(i%8)//4,P.N[0][i%4];p=root/f'ck_{i:02}.npy'
 if p.exists():return i,'cached'
 st=time.monotonic();x,y,q=orders[o][step];a=M.CK(x,y,q,c);np.save(p,a);return i,a.shape,time.monotonic()-st

def combine():
 ds=math.prod(M.gd(s,v) for v in union);dt=math.prod(M.gd(t,v) for v in union);emb=np.kron(P.basis(0,P.local(s,0)),np.eye(math.prod(M.gd(s,v) for v in union[1:])));pr=np.kron(P.basis(0,P.local(t,0)).conj().T,np.eye(math.prod(M.gd(t,v) for v in union[1:])));X=np.kron(np.eye(2),emb)
 def cv(x):
  return {c:np.block([[b[i,j] for j in range(2)] for i in range(2)]) for c in P.N[0] for b in [F.cv(P.local(x,0),P.N[0].index(c))[0]]}
 cv_in=cv(s);cv_out=cv(t);CX={c:M.apply(b,(0,),union,s,s,X) for c,b in cv_in.items()}
 def trace(Y):
  n=Y.shape[0]//2;return pr@(Y[:n,:ds]+Y[n:,ds:])
 L=np.zeros((dt,ds),complex);Adj=np.zeros_like(L);terms=[]
 for oi,((x,u,first),(u2,y,last)) in enumerate(orders):
  assert x==s and y==t and u==u2
  ck1={c:np.load(root/f'ck_{oi*8+i:02}.npy',mmap_mode='r') for i,c in enumerate(P.N[0])};ck2={c:np.load(root/f'ck_{oi*8+4+i:02}.npy',mmap_mode='r') for i,c in enumerate(P.N[0])}
  for b in P.N[0]:
   V0=M.apply(ck1[b],M.nodes(first),union,s,u,X)
   for a in P.N[0]:
    if a==b:continue
    Z0=M.apply(ck2[a],M.nodes(last),union,u,t,V0)
    for c in P.N[0]:
     if c in (a,b):continue
     V1=M.apply(ck1[b],M.nodes(first),union,s,u,CX[c]);Z1=M.apply(ck2[a],M.nodes(last),union,u,t,V1);Z2=M.apply(cv_out[c],(0,),union,t,t,Z0);l=trace(Z1);r=-trace(Z2);sg=F.signs(a,b,c);L+=sg*l;Adj+=sg*r;terms.append(dict(order=oi,legs=[a,b,c],sign=sg,L_norm=float(np.linalg.norm(l)),adj_norm=float(np.linalg.norm(r))))
 B=16j/9*(L-Adj);row=C.rows[-1];k=row['block'];
 with np.load(M.BASE/'rooted_open_EK.npz') as z:E=z[f'E{k}']
 D=math.prod(M.gd(t,v) for v in C.spect);A=np.kron(2*E/3,np.eye(D));do=tuple(M.gd(t,v) for v in C.order);di=tuple(M.gd(C.odd,v) for v in C.order);A=A.reshape(do+di).transpose(C.ax+[C.n+j for j in C.ax]).reshape(math.prod(do),math.prod(di));assert A.shape==B.shape
 info=dict(index=15,block=k,output_spins=list(t),shape=list(B.shape),B_rank=int(np.linalg.matrix_rank(B,tol=1e-10)),B_fro=float(np.linalg.norm(B)),A_rank=int(np.linalg.matrix_rank(A,tol=1e-10)),A_fro=float(np.linalg.norm(A)),terms=terms,method='L adjoint from exact CK anti-Hermitian algebra; reverse L not separately recomputed')
 np.savez_compressed(HERE/'block_15.npz',B=B,A=A,L=L,Lr=Adj.conj().T,info=json.dumps(info));print('last block', {k:v for k,v in info.items() if k!='terms'},flush=True);C.assemble()
if __name__=='__main__':
 if sys.argv[1]=='combine':combine()
 else:
  lo,hi=map(int,sys.argv[1:3]);start=time.monotonic()
  with ProcessPoolExecutor(max_workers=4) as pool:
   for f in as_completed([pool.submit(task,i) for i in range(lo,hi)]):print(f.result(),'elapsed',time.monotonic()-start,flush=True)
