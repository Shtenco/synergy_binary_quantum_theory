"""Exact minimum-cost repair of one lowering row within the all-half space.
W^*F=I, not F restricted to original code. Test local Pauli compressions numerically.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import json,itertools as it,numpy as np
H=Path(__file__).resolve().parent;D=H.parent/'bqg_hd_v3'
if not D.exists():D=H/'deps'/'bqg_hd_v3'
W=np.load(D/'deps/bqg_v61/joint_six_candidate.npz')['axis_W'].reshape(65536,3)
F=W.reshape(16,-1,3).copy();F[8]=0;F=F.reshape(65536,3)*(16/15);V=F*np.sqrt(15/16)
assert np.linalg.norm(W.conj().T@F-np.eye(3))<1e-12
assert np.linalg.norm(F.conj().T@F-(16/15)*np.eye(3))<1e-12
paulis=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
def apply(A,u,V):
 z=np.moveaxis(V.reshape((2,)*16+(3,)),u,0);z=(A@z.reshape(2,-1)).reshape(z.shape);return np.moveaxis(z,0,u).reshape(65536,3)
rows=[]
for i in range(16):
 for p,A in enumerate(paulis):
  M=V.conj().T@apply(A,i,V);dif=M-np.trace(M)/3*np.eye(3);rows.append((i,'XYZ'[p],float(np.linalg.norm(dif,2)),np.linalg.eigvalsh(M).tolist()))
rows.sort(key=lambda r:r[2],reverse=True)
# Test all two-node Pauli products via 12x12 reduced cross-Gram matrices.
pairs=[]
for uv in it.combinations(range(16),2):
 z=V.reshape((2,)*16+(3,)).transpose(list(uv)+[u for u in range(16) if u not in uv]+[16]).reshape(4,-1,3).transpose(0,2,1).reshape(12,-1)
 g=(z.conj()@z.T).reshape(4,3,4,3)
 for i,j in it.product(range(3),repeat=2):
  M=np.einsum('ab,aibj->ij',np.kron(paulis[i],paulis[j]),g);dif=M-np.trace(M)/3*np.eye(3);pairs.append((uv,'XYZ'[i]+'XYZ'[j],float(np.linalg.norm(dif,2)),np.linalg.eigvalsh((M+M.conj().T)/2).tolist()))
pairs.sort(key=lambda r:r[2],reverse=True)
report={'scope':__doc__,'exact_total_cost':'16/15','exact_correction_cost':'1/15','exact_anchor_weight':'15/16','anchor_error':float(np.linalg.norm(W.conj().T@F-np.eye(3))),'row_projection_error':float(np.linalg.norm(F.reshape(16,-1,3)[8])),'local_error_diagnostics':rows,'max_single_node_nonscalar':rows[0],'two_node_checks':len(pairs),'two_node_nonscalar_count':sum(r[2]>1e-10 for r in pairs),'max_two_node_nonscalar':pairs[0]}
(H/'anchor_freedom_results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k!='local_error_diagnostics'},indent=2))
