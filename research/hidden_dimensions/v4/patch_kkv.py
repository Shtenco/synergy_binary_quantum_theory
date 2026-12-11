"""Real two-square KKV repair of the zero-spin patch gate; selected output only.
Both square orders and all 24 triples; no full constraint claim.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys,math,itertools as it,json,time
from pathlib import Path
import numpy as np
H=Path(__file__).resolve().parent;sys.path.insert(0,str(H/'deps/bqg_v56'));import targeted_mixed_B as B
P=B.P;q1,q2=(1,2),(4,8);act=tuple(sorted(set(B.nodes(q1))|set(B.nodes(q2))));e1=set(B.ed(q1));e2=set(B.ed(q2));s0=(1,)*32;t=tuple(0 if i in e1 else 1 for i in range(32))
D=H.parent/'bqg_hd_v3'
if not D.exists():D=H/'deps'/'bqg_hd_v3'
W=np.load(D/'deps/bqg_v61/joint_six_candidate.npz')['axis_W'];rest=[v for v in P.V if v not in act];W=W.reshape((2,)*16+(3,)).transpose(list(act)+rest+[16]).reshape(128,-1)
A=-2*B.F.square_block(s0,t,*q1)[3]/3;A=np.kron(A,np.eye(8));Y=A@W
rows=[];blocks=[];start=time.time()
# All Gauss-admissible two-square preimages at j<=1, with q1 raised from 0 to 1.
for vals in it.product((0,2),repeat=4):
 s=list(s0)
 for e,v in zip(B.ed(q2),vals):s[e]=v
 s=tuple(s)
 if not all(B.gd(s,v) for v in P.V):continue
 L,tr=B.raw(s,t,q1,q2,act);Lr,rr=B.raw(t,s,q1,q2,act);M=16j/9*(L-Lr.conj().T);sv=np.linalg.svd(M,compute_uv=False);row={'q2_values':vals,'shape':list(M.shape),'rank':int(sum(sv>1e-10)),'norm':float(np.linalg.norm(M)),'singular_values':sv.tolist(),'elapsed':time.time()-start};rows.append(row);blocks.append(M);print(json.dumps(row),flush=True)
 R=np.hstack(blocks);u,d,vh=np.linalg.svd(R,full_matrices=False);rank=int(sum(d>1e-10));Q=u[:,:rank];res=Y-Q@(Q.conj().T@Y);C=A-Q@(Q.conj().T@A);out={'scope':__doc__,'blocks':rows,'stack_shape':list(R.shape),'stack_rank':rank,'stack_singular_values':d.tolist(),'anchor_map_residual':float(np.linalg.norm(C)),'anchor_logical_residual':float(np.linalg.norm(res)),'anchor_logical_norm':float(np.linalg.norm(Y))};(H/'patch_kkv_results.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(H/'patch_kkv_matrices.npz',A=A,B=R,**{'B'+str(i):a for i,a in enumerate(blocks)})
 B.CK.cache_clear();B.K.cache_clear();B.F.cv.cache_clear();B.F.localmat.cache_clear();P.vol.cache_clear()
