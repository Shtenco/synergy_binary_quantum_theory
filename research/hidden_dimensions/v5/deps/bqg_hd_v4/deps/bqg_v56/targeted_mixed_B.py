#!/usr/bin/env python3
"""New open mixed-spin KKV block, fixed Q4 square-spur/V15 volume candidate.
All 24 oriented terms, both square orders, Hermitian completion. Only one selected
pair of distinct edge-disjoint squares and its allowed endpoint spin block.
"""
import itertools as it, math, functools as ft, sys,json,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;BASE=HERE.parent/'bqg_v55';sys.path.insert(0,str(BASE));import factor_open as F
P=F.P

def ed(q):return tuple(P.edge(x,y) for x,y in [(0,q[0]),(q[0],q[0]^q[1]),(q[0]^q[1],q[1]),(q[1],0)])
def nodes(q):return tuple(sorted((0,*q,q[0]^q[1])))
def gd(s,v):return len(P.ks(P.local(s,v)))
def dim(s,v):return math.prod(x+1 for x in P.local(s,v)) if v==0 else gd(s,v)
def replace(s,e,j):t=list(s);t[e]=j;return tuple(t)
def valid(s,t,q):return all(abs(a-b)==(1 if i in ed(q) else 0) for i,(a,b) in enumerate(zip(s,t)))
def term_K(s,t,q,free_v=None):
 # factorized full source-magnetic K: each term has one source and three remote factors.
 ns=nodes(q);ls={v:P.local(s,v) for v in ns};lt={v:P.local(t,v) for v in ns};vs=P.vol(ls[0]);vt=P.vol(lt[0]);ci=np.zeros((2,2,len(vs),len(vs)),complex);co=np.zeros((2,2,len(vt),len(vt)),complex)
 for c in P.N[0]:
  if c not in q:
   sign=F.signs(*q,c);l=P.N[0].index(c);ci+=sign*F.cv(ls[0],l)[0];co+=sign*F.cv(lt[0],l)[0]
 for sign,path in [(1,(0,q[0],q[0]^q[1],q[1],0)),(-1,(0,q[1],q[0]^q[1],q[0],0))]:
  edges=list(zip(path,path[1:]));amp=math.prod(math.sqrt((s[P.edge(x,y)]+1)/(t[P.edge(x,y)]+1) if x<y else (t[P.edge(x,y)]+1)/(s[P.edge(x,y)]+1)) for x,y in edges)
  for idx in it.product(range(2),repeat=5):
   ops={v:[] for v in ns}
   for (x,y),i,j in zip(edges,idx[:-1],idx[1:]):
    k=P.edge(x,y);op=(x,y,s[k],t[k],i,j);ops[x].append(op);ops[y].append(op)
   l0=F.localmat(0,ls[0],tuple(ops[0]));i,j=idx[0],idx[-1];src=l0@ci[j,i]+co[j,i]@l0;src=(-.5j*sign*amp)*(vt@src-src@vs)
   if np.linalg.norm(src)<1e-14:continue
   rem=[]
   for v in ns[1:]:
    R=F.localmat(v,ls[v],tuple(ops[v]));
    if v!=free_v:R=P.basis(v,lt[v]).conj().T@R@P.basis(v,ls[v])
    rem.append(R)
   if all(np.any(R) for R in rem):yield src,rem

def kronrem(x):
 R=np.ones((1,1),complex)
 for M in x:R=np.kron(R,M)
 return R
@ft.lru_cache(None)
def K(s,t,q):
 ns=nodes(q);M=np.zeros((math.prod(dim(t,v) for v in ns),math.prod(dim(s,v) for v in ns)),complex)
 for src,rem in term_K(s,t,q):M+=np.kron(src,kronrem(rem))
 return M
@ft.lru_cache(None)
def CK(s,t,q,c):
 assert valid(s,t,q);ns=nodes(q);k=P.edge(0,c);x=s[k];w=t[k];l=P.N[0].index(c);ls=P.local(s,0);d0=math.prod(dim(s,v) for v in ns);d1=math.prod(dim(t,v) for v in ns);A=np.zeros((2,2,d1,d0),complex);D=K(s,t,q);A[0,0]=D;A[1,1]=D
 for y in (x-1,x+1):
  if y<0:continue
  u=replace(s,k,y)
  for z in (w-1,w+1):
   if z<0:continue
   v=replace(t,k,z)
   if not valid(u,v,q):continue
   weight=math.sqrt((y+1)*(z+1)/((x+1)*(w+1)));L=[F.onaxis(P.local(v,0),l,P.leg(z,w,i)) for i in range(2)];R=[F.onaxis(ls,l,P.leg(y,x,j).T) for j in range(2)]
   on=c in ns
   if on:
    lc=P.N[c].index(0);lc_s=P.local(s,c);lc_v=P.local(v,c);bc_in=P.basis(c,lc_s);bc_out=P.basis(c,P.local(t,c));RL=[F.onaxis(lc_v,lc,P.leg(z,w,i)) for i in range(2)];RR=[F.onaxis(lc_s,lc,P.leg(y,x,i).T)@bc_in for i in range(2)]
    RL=[bc_out.conj().T@a for a in RL]
   else:assert x==w and y==z
   for src,rem0 in term_K(u,v,q,free_v=c if on else None):
    rem=rem0.copy()
    if on:
     i=ns.index(c)-1;rem[i]=sum(RL[j]@rem[i]@RR[j] for j in range(2))
    Rprod=kronrem(rem)
    if np.linalg.norm(Rprod)<1e-14:continue
    for i,j in it.product(range(2),repeat=2):A[i,j]-=weight*np.kron(L[i]@src@R[j],Rprod)
 return np.block([[A[i,j] for j in range(2)] for i in range(2)])

def apply(M,active,union,s,t,X):
 # Auxiliary index (dimension 2) and active vertex axes first, then untouched axes.
 ds=(2,)+tuple(dim(s,v) for v in union);dt=(2,)+tuple(dim(t,v) for v in union);ix=[0]+[1+union.index(v) for v in active];rest=[i for i in range(len(ds)) if i not in ix];order=ix+rest;assert all(ds[i]==dt[i] for i in rest);n=X.shape[1];XX=X.reshape(ds+(n,)).transpose(order+[len(ds)]).reshape(math.prod(ds[i] for i in ix),-1);YY=M@XX;return YY.reshape(tuple(dt[i] for i in order)+(n,)).transpose(list(np.argsort(order))+[len(ds)]).reshape(math.prod(dt),n)
def raw(s,t,q1,q2,union):
 # For edge-disjoint q1/q2, the unique intermediate for each ordering has exactly
 # final spins on the first square; all other spins are unchanged.
 ds=math.prod(gd(s,v) for v in union);dt=math.prod(gd(t,v) for v in union);emb=np.kron(P.basis(0,P.local(s,0)),np.eye(math.prod(gd(s,v) for v in union[1:])));pr=np.kron(P.basis(0,P.local(t,0)).conj().T,np.eye(math.prod(gd(t,v) for v in union[1:])));X=np.kron(np.eye(2),emb);C={};out=np.zeros((dt,ds),complex);terms=[]
 for c in P.N[0]:
  M=F.cv(P.local(s,0),P.N[0].index(c))[0];C[c]=apply(np.block([[M[i,j] for j in range(2)] for i in range(2)]),(0,),union,s,s,X)
 for a,b,c in it.permutations(P.N[0],3):
  H=np.zeros((dt,ds),complex)
  for first,last in ((q1,q2),(q2,q1)):
   u=tuple(t[i] if i in ed(first) else s[i] for i in range(32))
   if not all(gd(u,v) for v in union[1:]):continue
   v1=apply(CK(s,u,first,b),nodes(first),union,s,u,C[c]);v2=apply(CK(u,t,last,a),nodes(last),union,u,t,v1);n=v2.shape[0]//2;H+=pr@(v2[:n,:ds]+v2[n:,ds:])
  sg=F.signs(a,b,c);out+=sg*H;terms.append(dict(legs=[a,b,c],sign=sg,norm=float(np.linalg.norm(H))))
 return out,terms

def main():
 start=time.monotonic();w=json.loads((BASE/'repair_witness_results.json').read_text())['witnesses'][1];m=json.loads((BASE/'rooted_open_metadata.json').read_text());rows=[x for x in m if x['representative']==w['representative'] and x['square']==w['square']];odd=tuple(rows[0]['spins_in']);q1=tuple(w['square']);q2=tuple(v for v in P.N[0] if v not in q1);assert not set(ed(q1))&set(ed(q2));union=tuple(sorted(set(nodes(q1))|set(nodes(q2))));
 # Pick first target having a nontrivial open E block and minimal source/target cost.
 candidates=[]
 for row in rows:
  t=tuple(row['spins_out']);s=list(t)
  for k in ed(q1):s[k]=odd[k]
  for k in ed(q2):s[k]=2 if t[k]==1 else 1
  s=tuple(s)
  if not all(gd(s,v) for v in P.V):continue
  d1=math.prod(dim(s,v) for v in union);d2=math.prod(dim(t,v) for v in union)
  candidates.append((d1*d2,row['block'],s,t))
 _,ib,s,t=min(candidates);assert all((a==b or abs(a-b)==1) for a,b in zip(s,t));
 # Prove pair uniqueness within six local squares (no other ordered pair has same parity).
 ds=[q for q in it.combinations(P.N[0],2)];pm=lambda q:sum(1<<e for e in ed(q));delta=sum(1<<i for i,(a,b) in enumerate(zip(s,t)) if (a-b)%2);pairs=[(a,b) for a,b in it.combinations(ds,2) if pm(a)^pm(b)==delta];assert pairs==[(q1,q2)] or pairs==[(q2,q1)]
 print('selected block',ib,'s dims',[gd(s,v) for v in union],'t dims',[gd(t,v) for v in union],'square pair',q1,q2,'elapsed',time.monotonic()-start,flush=True)
 # K primitive regression to V55 on genuinely new q1 preimage, source Gauss projection.
 u=tuple(t[i] if i in ed(q1) else s[i] for i in range(32));ns=nodes(q1);M=K(s,u,q1);Pin=np.kron(P.basis(0,P.local(s,0)),np.eye(math.prod(gd(s,v) for v in ns[1:])));Pout=np.kron(P.basis(0,P.local(u,0)).conj().T,np.eye(math.prod(gd(u,v) for v in ns[1:])));ref=F.square_block(s,u,*q1)[4];err=float(np.linalg.norm(Pout@M@Pin-ref));assert err<1e-10
 anti=[]
 for c in P.N[0]:
  f=CK(s,u,q1,c);b=CK(u,s,q1,c);e=float(np.linalg.norm(f+b.conj().T));anti.append(e);assert e<1e-9, (c,e)
 print('K/CK checks',err,anti,'elapsed',time.monotonic()-start,flush=True)
 L,terms=raw(s,t,q1,q2,union);print('forward L',L.shape,np.linalg.norm(L),'elapsed',time.monotonic()-start,flush=True);Lr,reverse=raw(t,s,q1,q2,union);B=16j/9*(L-Lr.conj().T);print('reverse L',np.linalg.norm(Lr),'B',np.linalg.norm(B),'elapsed',time.monotonic()-start,flush=True)
 # Compare actual B output row space with archived A=2/3 E witness block, on same active union.
 z=np.load(BASE/'rooted_open_EK.npz');E=z[f'E{ib}'];na=nodes(q1);spect=tuple(v for v in union if v not in na);order=na+spect;D=math.prod(gd(t,v) for v in spect);EE=np.kron(2*E/3,np.eye(D));do=tuple(gd(t,v) for v in order);di=tuple(gd(odd,v) for v in order);ax=[order.index(v) for v in union];n=len(order);EE=EE.reshape(do+di).transpose(ax+[n+i for i in ax]).reshape(math.prod(do),math.prod(di));U,S,_=np.linalg.svd(B,full_matrices=False);rk=int(sum(S>1e-10));Q=U[:,:rk];R=EE-Q@(Q.conj().T@EE);report=dict(scope='Full open H_B block between selected new mixed even input and V55 leakage output at root 0. All 24 terms and both square orders; not entire B.',candidate='V41/42 square-spur symmetric-volume, fixed Q4',spins_in=list(s),spins_out=list(t),old_odd_input=list(odd),output_block=ib,active_nodes=list(union),square_pair=[list(q1),list(q2)],K_regression_error=err,CK_antihermiticity_errors=anti,forward_terms=terms,reverse_terms=reverse,L_norm=float(np.linalg.norm(L)),L_reverse_norm=float(np.linalg.norm(Lr)),B_shape=list(B.shape),B_fro=float(np.linalg.norm(B)),B_rank=rk,B_singular_values=S.tolist(),A_shape=list(EE.shape),A_fro=float(np.linalg.norm(EE)),A_rank=int(np.linalg.matrix_rank(EE,tol=1e-10)),schur_residual_rank=int(np.linalg.matrix_rank(R,tol=1e-10)),schur_residual_op=float(np.linalg.norm(R,2)),relative_fro_residual=float(np.linalg.norm(R)/np.linalg.norm(EE)),seconds=time.monotonic()-start)
 np.savez_compressed(HERE/'mixed_B_block.npz',B=B,L=L,L_reverse=Lr,A=EE,schur=R.conj().T@R);(HERE/'mixed_B_block_results.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items() if k not in ('forward_terms','reverse_terms','B_singular_values')},flush=True)
if __name__=='__main__':main()
