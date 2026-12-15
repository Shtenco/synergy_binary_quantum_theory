"""Reverse comparison with actual archived KKV row and exact null-direction metric rank.
The chosen tetrahedral/edge normals are a target geometry, not derived physical characteristics.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import itertools as it,json,math
from pathlib import Path
import numpy as np
import sympy as s
R=Path(__file__).parent
j=json.loads((R/'bqg_reverse_core_results.json').read_text())
Z=[s.sympify(x) for x in j['exact_tensor']]
V=np.array([float(z*s.sqrt(s.Rational(36,7))) for z in Z]).reshape(2,16).T
U4=np.kron(np.kron(V,V),np.kron(V,V));U2=U4@V
# Frozen root0 boundary KKV row from original V12.
base=R/'bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12'
B=np.load(base/'parallel_B_block.npz')['B']
meta=json.loads((base/'parallel_B_results.json').read_text());active=meta['active'];others=[v for v in range(16) if v not in active]
# Convert from axis-ordered four-valent basis to the frozen neighbor-ordered Gauss basis.
import sys
sys.path.insert(0,str(base))
import frontier as F,e_pilot as E
# For unambiguous test use declared direct identification into stored local basis.
# Norm lower bound holds for every basis/port assignment, independently of this control.
def apply(U):
 y=B@U.reshape((2,)*16+(U.shape[1],)).transpose(active+others+[16]).reshape(64,-1)
 return y.reshape(-1,U.shape[1])
res={}
for label,U in [('four_roots',U4),('one_root',U2)]:
 Y=apply(U);ev=np.linalg.eigvalsh(Y.conj().T@Y)
 res[label]=dict(residual_singular_values=np.sqrt(ev).tolist(),min_residual=float(np.sqrt(ev[0])),max_residual=float(np.sqrt(ev[-1])))
# Lorentzian cone target: tetrahedral normals, opposite directions, and six bisectors.
ns=[s.Matrix(x)/s.sqrt(3) for x in [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]]
axes=[]
for a,b in it.combinations(ns,2):
 n=a+b;n=n/s.sqrt(n.dot(n));axes.append(n)
inds=list(it.combinations_with_replacement(range(4),2))
def rows(normals):
 out=[]
 for n in normals:
  k=[s.Integer(1),*n];out.append([k[a]*k[b]*(1 if a==b else 2) for a,b in inds])
 return s.Matrix(out)
M1=rows(ns);M2=rows(ns+[-v for v in ns]);M3=rows(ns+axes)
assert (M1.rank(),M2.rank(),M3.rank())==(4,7,9)
g=M3.nullspace()[0];assert g==s.Matrix([-1,0,0,0,1,0,0,1,0,1])
j['archived_KKV_reverse_test']={'scope':'Direct placement control in archived neighbor-ordered local basis; no dressing. Exact V16 lower bound applies independently of basis','source_block_shape':list(B.shape),'numerical_min_singular':float(np.linalg.svd(B,compute_uv=False)[-1]),'archived_certified_sigma_lower':0.0179,'core_residuals':res}
j['null_metric_target']={'tetrahedron_rank':M1.rank(),'tetrahedron_and_opposites_rank':M2.rank(),'tetrahedron_and_six_bisectors_rank':M3.rank(),'symmetric_metric_unknowns':10,'nullspace_basis':[str(x) for x in g],'scope':'Assumed geometric null directions in common frame, not derived physical propagation. Overall positive scale needs independent volume calibration.'}
(R/'bqg_reverse_core_results.json').write_text(json.dumps(j,indent=2)+'\n')
print(res);print('null rank',M1.rank(),M2.rank(),M3.rank(),'kernel',list(g))
