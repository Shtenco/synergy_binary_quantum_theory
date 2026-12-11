"""Restricted actual E0 ray: all four edges of square 0123 have doubled spin m,
other edges 1. Only output m even, same square. Not full constraint or asymptotic proof.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys,json,math,time,gc
from pathlib import Path
import numpy as np
H=Path(__file__).resolve().parent; D=H/'deps';sys.path.insert(0,str(D/'bqg_work59/bqg_v55'));import factor_open as F
P=F.P; q=(1,2); ns=(0,1,2,3); edges={P.edge(u,v) for u,v in ((0,1),(1,3),(3,2),(2,0))}
def s(m):return tuple(m if e in edges else 1 for e in range(32))
meta=json.loads((D/'bqg_v61/isolated_higher_results.json').read_text())['maps'];r=next(r for r in meta if tuple(r['source'])==s(3) and r['square']==list(q));a=np.load(D/'bqg_v61/isolated_higher_maps.npz')['A'+str(r['index'])];A0=np.load(D/'bqg_v60/anchor_cost_3x3.npz')['anchor_block'];W=np.load(D/'bqg_v61/joint_six_candidate.npz')['axis_W'].reshape(16,-1);X=np.eye(16,dtype=complex);cost=np.eye(3,dtype=complex);weighted=np.eye(3,dtype=complex);rows=[];matrices={};start=time.time();maximum=int(sys.argv[1]) if len(sys.argv)>1 else 8
first=2
if (H/'spin_ray_results.json').exists():
 rows=json.loads((H/'spin_ray_results.json').read_text())['rows'];matrices=dict(np.load(H/'spin_ray_matrices.npz'));
 for r in rows:
  m=r['output_doubled_spin']; X=matrices['M'+str(m)]@X; f=(X@W).reshape(-1,3); g=f.conj().T@f; cost+=g; weighted+=(m+1)**13*g
 first=rows[-1]['output_doubled_spin']+2
for m in range(first,maximum+1,2):
 if m==2:lo,hi=A0,a;leak=0.
 else:
  lo0=F.square_block(s(m-1),s(m),*q);hi0=F.square_block(s(m+1),s(m),*q);lo=-2*lo0[3]/3;hi=-2*hi0[3]/3;leak=max(lo0[-1],hi0[-1]);assert lo.shape==hi.shape==(16,16)
 sig=np.linalg.svd(hi,compute_uv=False);assert sig[-1]>1e-10
 ratio=-np.linalg.solve(hi,lo);res=np.linalg.norm(hi@ratio+lo);X=ratio@X;f=(X@W).reshape(-1,3);g=f.conj().T@f;cost+=g;weighted+=(m+1)**13*g
 ev=np.linalg.svd(ratio,compute_uv=False);row={'output_doubled_spin':m,'new_input_doubled_spin':m+1,'min_upper_singular':float(sig[-1]),'transfer_min_singular':float(ev[-1]),'transfer_max_singular':float(ev[0]),'transfer_residual':float(res),'gauss_leak':float(leak),'shell_cost_eigenvalues':np.linalg.eigvalsh(g).tolist(),'total_cost_eigenvalues':np.linalg.eigvalsh(cost).tolist(),'weighted_cost_eigenvalues':np.linalg.eigvalsh(weighted).tolist(),'seconds':time.time()-start};rows.append(row);matrices['lo'+str(m)]=lo;matrices['hi'+str(m)]=hi;matrices['M'+str(m)]=ratio
 print(json.dumps(row),flush=True);(H/'spin_ray_results.json').write_text(json.dumps({'scope':__doc__,'rows':rows},indent=2)+'\n');np.savez_compressed(H/'spin_ray_matrices.npz',**matrices)
 F.cv.cache_clear();F.localmat.cache_clear();P.vol.cache_clear();P.basis.cache_clear();P.sing.cache_clear();gc.collect()
