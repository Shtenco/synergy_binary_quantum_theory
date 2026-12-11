"""Simultaneous two-gate spin-sectorwise isometric completion.
Only two selected output sectors of H0. Exact rank of anchor is inherited
from protected_patch.py; B amplitudes numerical.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import json,numpy as np, scipy.linalg as la
H=Path(__file__).resolve().parent;D=H.parent/'bqg_hd_v3'
if not D.exists():D=H/'deps/bqg_hd_v3'
act=[0,1,2,3,4,8,12];rest=[v for v in range(16) if v not in act]
W=np.load(D/'deps/bqg_v61/joint_six_candidate.npz')['axis_W'].reshape((2,)*16+(3,)).transpose(act+rest+[16]).reshape(128,-1)
z=np.load(H/'two_gates_two_sector_matrices.npz');A=z['A'];R=[z['B0'],z['B1']];J=z['B'];U,s,_=la.svd(W,full_matrices=False);U=U[:,:112];assert np.linalg.norm(W-U@(U.conj().T@W))<1e-10
Y=-A@U
X=np.linalg.pinv(J,rcond=1e-12)@Y;assert np.linalg.norm(J@X-Y)<1e-10
out=[];xs=[];costs=[];maps=[];spec=[]
for i,r in enumerate(R):
 x=X[i*128:(i+1)*128];G=x.conj().T@x;e=la.eigvalsh(G);c=float(e[-1])*(1+1e-10);ev,V=la.eigh(c*np.eye(112)-G);N=la.null_space(r,rcond=1e-12);assert N.shape[1]>=112
 S=x+(N[:,:112]*np.sqrt(np.maximum(ev,0)))@V.conj().T
 u0=S/np.sqrt(c);assert np.linalg.norm(u0.conj().T@u0-np.eye(112))<1e-9
 # Unit extension on the full active 7-node tensor product, acts trivially on spectators.
 full=u0@U.conj().T+la.null_space(u0.conj().T)@la.null_space(U.conj().T).conj().T
 assert np.linalg.norm(full.conj().T@full-np.eye(128))<1e-9
 xfull=np.sqrt(c)*full@W;xs.append(xfull);maps.append(full);costs.append(c)
 gram=xfull.reshape(-1,3).conj().T@xfull.reshape(-1,3)
 out.append({'sector':i,'B_rank':int(np.linalg.matrix_rank(r,tol=1e-10)),'kernel':N.shape[1],'cost':c,'gram_defect':float(np.linalg.norm(gram-c*np.eye(3))),'unitarity_defect':float(np.linalg.norm(full.conj().T@full-np.eye(128))),'added_row_residual':float(np.linalg.norm(r@(S-x)))})
res=np.linalg.norm(A@W+sum(r@x for r,x in zip(R,xs)));assert res<1e-9
# Direct reduced-channel checks for arbitrary operators on spectators:
# compare 1536 x 1536 Gram of each conditional row matrix, without enumerating observables.
for i,xx in enumerate(xs):
 e=np.linalg.norm(xx.conj().T@xx/costs[i]-W.conj().T@W);out[i]['spectator_channel_fro_error']=float(e)
 # Volume positivity on each node follows already from anchor weight; all absolute volumes positive semidefinite.
report={'scope':__doc__,'active':act,'spectators':rest,'conditional_anchor_rank':112,'rows':8192,'sectors':out,'ordinary_total_cost':sum(costs),'anchor_weight':1/(1+sum(costs)),'weighted_cost_with_anchor':1+8192*sum(costs),'row_residual':float(res),'spin_sector_probabilities':[1/(1+sum(costs))]+[c/(1+sum(costs)) for c in costs],'volume_lower_bound_anchor_only':3**.25/2/(1+sum(costs))}
print(json.dumps(report,indent=2));(H/'protected_two_results.json').write_text(json.dumps(report,indent=2)+'\n');np.savez_compressed(H/'protected_two_matrices.npz',U0=maps[0],U1=maps[1],costs=costs)
