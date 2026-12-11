"""Independent analysis of saved V4 matrices; no new historical transitions."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import json,numpy as np
from pathlib import Path
H=Path(__file__).resolve().parent;D=H.parent/'bqg_hd_v3'
if not D.exists(): D=H/'deps'/'bqg_hd_v3'
z=np.load(H/'ray_reduced_matrices.npz');ms=np.array([40,48,64,96,128]);v=np.stack([np.diag(z['M'+str(m)]).real for m in ms]);a=ms[:,None]/2*np.log(abs(v));fits={str(k):np.polyfit(1/ms,a,k)[-1].tolist() for k in (1,2)}
W=np.load(D/'deps/bqg_v61/joint_six_candidate.npz')['axis_W'];act=[0,1,2,3,4,8,12];rest=[i for i in range(16) if i not in act];w=W.reshape((2,)*16+(3,)).transpose(act+rest+[16]).reshape(128,-1)
Z=np.load(H/'patch_kkv_matrices.npz');A,B=Z['A'],Z['B'];Y=A@w;u,sv,vh=np.linalg.svd(B,full_matrices=False);assert sv[-1]>.13;X=-np.linalg.pinv(B)@Y;G=X.reshape(-1,3).conj().T@X.reshape(-1,3);res=np.linalg.norm(B@X+Y);one=Z['B15'];X1=-np.linalg.pinv(one)@Y;G1=X1.reshape(-1,3).conj().T@X1.reshape(-1,3)
assert np.linalg.norm(A@w)<.102;assert res<1e-12
report={'ray_fit_scope':'empirical finite-spin extrapolation, not analytic proof','n_equals_m_over_2':True,'m':ms.tolist(),'n_log_abs_transfer':a.tolist(),'fits_in_1_over_m':fits,'logical_residual_squared_eigenvalues':np.linalg.eigvalsh(Y.reshape(-1,3).conj().T@Y.reshape(-1,3)).tolist(),'all_16_B_maps_cost':np.linalg.eigvalsh(G).tolist(),'single_full_rank_B_map_cost':np.linalg.eigvalsh(G1).tolist(),'repair_residual':float(res),'single_repair_residual':float(np.linalg.norm(one@X1+Y)),'single_map_sigma_min':float(np.linalg.svd(one,compute_uv=False)[-1]),'target_spectator_dimension':512,'target_full_dimension':4096,'max_anchor_local_basis_diagonal_weight_defect':float(np.max(abs(np.sum(abs(W.reshape(16,-1,3))**2,axis=1)-1/16)))}
(H/'analysis_results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k not in ('n_log_abs_transfer','fits_in_1_over_m')},indent=2))
