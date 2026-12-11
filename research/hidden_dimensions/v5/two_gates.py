"""Two complementary zero-square outputs of H_0, with both grades.
Reuse V4 disjoint-square maps; evaluate new repeated-square KKV blocks.
Selected outputs only; no full H or physical-kernel claim.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import sys,itertools as it,math,json,time
from pathlib import Path
import numpy as np
import scipy.linalg as la
H=Path(__file__).resolve().parent; V4=H.parent/'bqg_hd_v4'; V3=H.parent/'bqg_hd_v3'
if not V4.exists():V4=H/'deps/bqg_hd_v4'
if not V3.exists():V3=H/'deps/bqg_hd_v3'
sys.path.insert(0,str(V4/'deps/bqg_v56'));import targeted_mixed_B as M
P,F=M.P,M.F;q1,q2=(1,2),(4,8);qs=list(it.combinations(P.N[0],2));act=(0,1,2,3,4,8,12);rest=[v for v in P.V if v not in act];e1,e2=set(M.ed(q1)),set(M.ed(q2));s0=(1,)*32;t1=tuple(0 if i in e1 else 1 for i in range(32));t2=tuple(0 if i in e2 else 1 for i in range(32));z=np.load(V4/'patch_kkv_matrices.npz');W=np.load(V3/'deps/bqg_v61/joint_six_candidate.npz')['axis_W'].reshape((2,)*16+(3,)).transpose(list(act)+rest+[16]).reshape(128,-1)

def sfrom(vals):
 s=list(s0)
 for e,a in zip(M.ed(q2),vals):s[e]=a
 return tuple(s)
def dims(s,ns):return tuple(M.gd(s,v) for v in ns)
def embed(A,s,t,ns):
 extra=tuple(v for v in act if v not in ns);order=ns+extra;d=math.prod(dims(s,extra));assert dims(s,extra)==dims(t,extra);p=[order.index(v) for v in act];n=len(act)
 return np.kron(A,np.eye(d)).reshape(dims(t,order)+dims(s,order)).transpose(p+[n+i for i in p]).reshape(math.prod(dims(t,act)),math.prod(dims(s,act)))
def possible_pairs(s,t):
 return [(a,b) for a,b in it.combinations_with_replacement(qs,2) if all(abs(x-y)<=k and (x-y-k)%2==0 for e,(x,y) in enumerate(zip(s,t)) for k in [int(e in M.ed(a))+int(e in M.ed(b))])]

def raw_repeat(s,t,q):
 ns=M.nodes(q);ds,dt=math.prod(dims(s,ns)),math.prod(dims(t,ns));bi=np.kron(P.basis(0,P.local(s,0)),np.eye(ds//M.gd(s,0)));bo=np.kron(P.basis(0,P.local(t,0)).conj().T,np.eye(dt//M.gd(t,0)));X=np.kron(np.eye(2),bi)
 C={}
 for c in P.N[0]:
  b=F.cv(P.local(s,0),P.N[0].index(c))[0];C[c]=M.apply(np.block([[b[i,j] for j in range(2)] for i in range(2)]),(0,),ns,s,s,X)
 total=np.zeros((dt,ds),complex);ed=M.ed(q);routes=0
 for vals in it.product(*[tuple(x for x in (s[e]-1,s[e]+1) if x>=0 and abs(x-t[e])==1) for e in ed]):
  u=list(s)
  for e,x in zip(ed,vals):u[e]=x
  u=tuple(u)
  if not all(M.gd(u,v) for v in ns if v):continue
  routes+=1
  first={c:M.CK(s,u,q,c) for c in P.N[0]};last={c:M.CK(u,t,q,c) for c in P.N[0]}
  for a,b,c in it.permutations(P.N[0],3):
   v=last[a]@first[b]@C[c];n=v.shape[0]//2;total+=F.signs(a,b,c)*bo@(v[:n,:ds]+v[n:,ds:])
 return total,routes

def clear():
 for f in [M.CK,M.K,F.cv,F.localmat,P.vol,P.basis,P.sing,P.cg]:f.cache_clear()
# Pair exchange p: axes 0,1 <-> 2,3, even permutation.
p=(2,3,0,1)
def mv(v):return sum(((v>>i)&1)<<p[i] for i in range(4))
def ps(s):
 t=[0]*32
 for (a,b),x in zip(P.E,s):t[P.edge(mv(a),mv(b))]=x
 return tuple(t)
assert ps(t1)==t2 and ps(t2)==t1

def transport(s):
 t=ps(s);blocks=[];dd=[]
 for v in act:
  w=mv(v);ls=P.local(s,v);lt=P.local(t,w);bi=P.basis(v,ls);bo=P.basis(w,lt);u=bo.conj().T@bi.reshape(tuple(a+1 for a in ls)+(-1,)).transpose([[mv(x) for x in P.N[v]].index(y) for y in P.N[w]]+[4]).reshape(bo.shape[0],-1);assert np.linalg.norm(u.conj().T@u-np.eye(u.shape[1]))<1e-10;blocks.append(u);dd.append(u.shape[0])
 mat=M.kronrem(blocks);order=[mv(v) for v in act];perm=[order.index(w) for w in act]
 return mat.reshape(tuple(dd)+(-1,)).transpose(perm+[len(act)]).reshape(math.prod(dd),-1)

# Avoid ambiguous same-parity channels: require a raised non-root edge,
# which is in exactly one square at root 0. 12 of 16 preimages remain.
vals=list(it.product((0,2),repeat=4));ids=[i for i,x in enumerate(vals) if x[1] or x[2]];assert len(ids)==12
if __name__=='__main__':
 for i in ([int(a) for a in sys.argv[1:]] or [15]):
  assert i in ids;s=sfrom(vals[i]);assert possible_pairs(s,t1)==[(q1,q2)];assert possible_pairs(s,t2)==[(q2,q2)]
  start=time.time();f,fr=raw_repeat(s,t2,q2);b,br=raw_repeat(t2,s,q2);C=16j/9*(f-b.conj().T);R=embed(C,s,t2,M.nodes(q2));sv=np.linalg.svd(R,compute_uv=False)
  np.savez_compressed(H/f'repeat_{i:02}.npz',R=R,C=C,source=s,target=t2,forward=f,reverse=b,info=json.dumps({'index':i,'shape':list(R.shape),'rank':int(sum(sv>1e-10)),'norm':float(np.linalg.norm(R)),'sv':sv.tolist(),'routes':[fr,br],'elapsed':time.time()-start}))
  print('repeated',i,json.loads(str(np.load(H/f'repeat_{i:02}.npz')['info'])),flush=True);clear()
  if i==15:
   # Check transport of actual V4 cross map and repeated map independently.
   s2=ps(s);U=transport(s);U1=transport(t1);U2=transport(t2);r,rr=M.raw(s2,t2,q1,q2,act);a,ar=M.raw(t2,s2,q1,q2,act);direct=16j/9*(r-a.conj().T);err=float(np.linalg.norm(direct-U1@z['B15']@U.conj().T));print('direct disjoint covariance',err,flush=True);assert err<1e-9;clear()
   f2,_=raw_repeat(s2,t1,q1);b2,_=raw_repeat(t1,s2,q1);direct=embed(16j/9*(f2-b2.conj().T),s2,t1,M.nodes(q1));err2=float(np.linalg.norm(direct-U2@R@U.conj().T));print('direct repeated covariance',err2,flush=True);assert err2<1e-9;clear()
   (H/'transport_checks.json').write_text(json.dumps({'disjoint':err,'repeated':err2},indent=2)+'\n')
 # Assemble all currently checkpointed rows, no assumption omitted blocks vanish.
 used=[i for i in ids if (H/f'repeat_{i:02}.npz').exists()];B1=[];B2=[];infos=[]
 A1=z['A'];A2=transport(t1)@A1@transport(s0).conj().T
 D=np.vstack([A1,A2]);Y=D@W
 for i in used:
  s=sfrom(vals[i]);b=z['B'+str(i)];rr=np.load(H/f'repeat_{i:02}.npz');r=rr['R'];u=transport(s);B1.append(np.vstack([b,r]));B2.append(np.vstack([transport(t2)@r@u.conj().T,transport(t1)@b@u.conj().T]));infos.append(json.loads(str(rr['info'])))
 for b in B1+B2:assert b.shape[0]==16
 R=np.hstack(B1+B2);u,sv,vh=la.svd(R,full_matrices=False);rk=int(sum(sv>1e-10));Q=u[:,:rk];res=Y-Q@(Q.conj().T@Y);X=-np.linalg.pinv(R,rcond=1e-12)@Y;G=X.reshape(-1,3).conj().T@X.reshape(-1,3)
 data={'scope':__doc__,'calculated_ids':used,'blocks':infos,'total_correction_sectors':2*len(used),'shape':list(R.shape),'rank':rk,'singular_values':sv.tolist(),'anchor_map_residual':float(np.linalg.norm(D-Q@(Q.conj().T@D))),'logical_residual':float(np.linalg.norm(res)),'correction_cost_eig':np.linalg.eigvalsh(G).tolist(),'single_group_ranks':[int(np.linalg.matrix_rank(b,tol=1e-10)) for b in B1],'row_coordinates':16*2**len(rest)}
 (H/'two_gates_results.json').write_text(json.dumps(data,indent=2)+'\n');np.savez_compressed(H/'two_gates_matrices.npz',A=D,B=R,**{f'B{i}':b for i,b in enumerate(B1+B2)});print('joint',data,flush=True)
