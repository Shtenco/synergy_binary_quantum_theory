#!/usr/bin/env python3
"""Independent direct action on three columns of completed block 703, plus CK adjoint check."""
import math,itertools as it,json,time
import numpy as np
import last_block as D
C,M,F,P,HERE=D.C,D.M,D.F,D.P,D.HERE
s,t=D.s,D.t;union=D.union;ds=math.prod(M.gd(s,v) for v in union);dt=math.prod(M.gd(t,v) for v in union);cols=[0,37,127];n=len(cols)
emb=np.kron(P.basis(0,P.local(s,0)),np.eye(math.prod(M.gd(s,v) for v in union[1:])));pr=np.kron(P.basis(0,P.local(t,0)).conj().T,np.eye(math.prod(M.gd(t,v) for v in union[1:])));X=np.kron(np.eye(2),emb[:,cols]);start=time.monotonic()
def cv(x,c):
 b=F.cv(P.local(x,0),P.N[0].index(c))[0];return np.block([[b[i,j] for j in range(2)] for i in range(2)])
CVin={c:cv(s,c) for c in P.N[0]};CVout={c:cv(t,c) for c in P.N[0]};CX={c:M.apply(b,(0,),union,s,s,X) for c,b in CVin.items()}
def trace(Y):
 d=Y.shape[0]//2;return pr@(Y[:d,:n]+Y[d:,n:])
L=np.zeros((dt,n),complex);Adj=np.zeros_like(L);rev_err=[]
for oi,((x,u,first),(u2,y,last)) in enumerate(D.orders):
 ck1={c:np.load(D.root/f'ck_{oi*8+i:02}.npy',mmap_mode='r') for i,c in enumerate(P.N[0])};ck2={c:np.load(D.root/f'ck_{oi*8+4+i:02}.npy',mmap_mode='r') for i,c in enumerate(P.N[0])}
 for a,b,c in it.permutations(P.N[0],3):
  sg=F.signs(a,b,c);v=M.apply(ck1[b],M.nodes(first),union,s,u,CX[c]);z=M.apply(ck2[a],M.nodes(last),union,u,t,v);L+=sg*trace(z)
  v=M.apply(ck1[b],M.nodes(first),union,s,u,X);z=M.apply(ck2[a],M.nodes(last),union,u,t,v);Adj-=sg*trace(M.apply(CVout[c],(0,),union,t,t,z))
 # Independent reverse CK check on one genuinely new high-spin transition per ordering.
 c=P.N[0][0];rr=M.CK(u,s,first,c);rev_err.append(float(np.linalg.norm(rr+ck1[c].conj().T)));M.CK.cache_clear();M.K.cache_clear()
with np.load(HERE/'block_15.npz') as z:
 le=float(np.linalg.norm(L-z['L'][:,cols]));ae=float(np.linalg.norm(Adj-z['Lr'].conj().T[:,cols]));be=float(np.linalg.norm(16j/9*(L-Adj)-z['B'][:,cols]))
cv_err=max(float(np.linalg.norm(b-b.conj().T)) for b in list(CVin.values())+list(CVout.values()));r=dict(scope='Independent direct three-column action and two reverse CK factor checks on block 703, no old blocks rerun.',columns=cols,forward_error=le,adjoint_error=ae,B_error=be,CK_reverse_errors=rev_err,CV_hermiticity=cv_err,seconds=time.monotonic()-start);assert max(le,ae,be,cv_err,*rev_err)<1e-10,r
(HERE/'last_verification.json').write_text(json.dumps(r,indent=2)+'\n');print(r)
