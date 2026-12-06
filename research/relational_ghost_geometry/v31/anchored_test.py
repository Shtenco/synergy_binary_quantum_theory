#!/usr/bin/env python3
"""Odd-output lower bound on full H, selected V30 invariant even carrier plus tau.
No unknown Lorentzian even-input columns replaced by zero. Not a full master form.
"""
import numpy as np,json,hashlib,sys
from pathlib import Path
P=Path(__file__).resolve().parent; R=P.parent
sys.path.insert(0,str(R/'bqg_v28'));import second_joint as S
f=R/'bqg_v30/extension_quick_maps.npz';z=np.load(f);A=z['A']; b=z['b']; c=np.linalg.norm(np.load(R/'bqg_v26/joint_even_maps.npz')['solution']);ks=z['keys']
rows={};off=0
for q in ks:
 q=tuple(map(int,q));d=S.dim(q);rows[q]=slice(off,off+d);off+=d
assert off==len(b)
e=np.load(R/'bqg_v27/even_E0.npz');E=np.vstack([2/3*e[f'b{i}'] for i in range(len(e['keys']))]);D=np.vstack([A[rows[tuple(map(int,q))],:5] for q in e['keys']]);W=np.linalg.lstsq(E,D,rcond=1e-12)[0]
geo=[3,4];G=W[-32:,geo];assert np.linalg.norm(G.conj().T@G-np.eye(2))<1e-10 and np.linalg.norm(W[:-32,geo])<1e-10
# Odd output of H on even x plus t*tau is -A*x+t*b/c; b=c*B0*tau.
K=np.column_stack((-A,b/c));nuis=[i for i in range(K.shape[1]) if i not in geo];N=K[:,nuis];Q=K[:,geo]
U,s,Vh=np.linalg.svd(N,full_matrices=False);r=sum(s>1e-10);U=U[:,:r];Rgeo=Q-U@(U.conj().T@Q);M=5*Rgeo.conj().T@Rgeo;v,V=np.linalg.eigh(M)
# Check actual minimizing nuisance coefficients and orthogonality.
X=np.linalg.lstsq(N,-Q,rcond=1e-12)[0];err=np.linalg.norm(Q+N@X-Rgeo);orth=np.linalg.norm(N.conj().T@Rgeo)
assert err<1e-9 and orth<1e-9 and v[0]>0
out={'scope':'Necessary odd-output residual on selected S5-invariant even V30 carrier (3508 kinematic states, 56 invariant directions) plus normalized uniform triangle. Full H not evaluated on even inputs. Not a global obstruction. Conditional on signed covariance and archived float amplitudes.','geo_indices':geo,'reconstruction_error':float(np.linalg.norm(E@W-D)),'geo_orthonormality_error':float(np.linalg.norm(G.conj().T@G-np.eye(2))),'nuisance_rank':int(r),'schur_matrix':[[[float(a.real),float(a.imag)] for a in row] for row in M],'schur_eigenvalues':v.tolist(),'joint_residual_per_unit_geo_min':float(np.sqrt(v[0])),'joint_residual_per_unit_geo_max':float(np.sqrt(v[-1])),'least_squares_check':float(err),'orthogonality_error':float(orth),'source_sha256':hashlib.sha256(f.read_bytes()).hexdigest()}
(P/'anchored_results.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(P/'anchored_geometry.npz',G=G,schur=M,nuisance_solution=X);print(json.dumps(out,indent=2))
