#!/usr/bin/env python3
"""Exact anchor-preserving dressing benchmark for the V48 diagnostic constraints.
Not a physical BQG Hamiltonian. Same algebra applies to actual open constraint columns.
"""
import contextlib,io,json,sys
from pathlib import Path
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bqg_v48'))
with contextlib.redirect_stdout(io.StringIO()): import verify_kernel_qfi as q
V,R,T,D,L=q.V,q.R,q.T,q.D,q.L
n=len(R);stars=[sum(1<<(v^(1<<j)) for j in range(4)) for v in V]
selected=[i for i,o in enumerate(R) if all((o[0]&m) not in (0,m) for m in stars)]
B=sp.eye(n)[:,selected]; K=B*sp.Matrix.hstack(*(T*B).nullspace()); assert K.cols==3
# L/sqrt(96) is normalized, P_K is the D-orthogonal projector on the kernel.
P=K*(K.T*D*K).inv()*K.T*D
G=L.T*D*P*L/96; assert G.is_positive_definite
F=P*L*G.inv(); assert T*F==sp.zeros(n,3) and L.T*D*F==96*sp.eye(3)
assert all(F[i,:]==sp.zeros(1,3) for i in range(n) if i not in selected)
# F is unnormalized dressing with fixed L overlap; its squared norm is G^-1.
C=F-L; assert L.T*D*C==sp.zeros(3)
assert F.T*D*F/96==G.inv(); assert C.T*D*C/96==G.inv()-sp.eye(3)
# Every kernel vector with prescribed anchor is unique (3-dimensional K and full rank anchor).
# General open C permits a nonunique minimum norm dressing, with this formula if full anchor rank.
M=G.inv()-sp.eye(3)
import numpy as np
r={'scope':'Exact V48 diagnostic common kernel; anchor-preserving dressing benchmark, not physical Hamiltonian','G':[[str(x) for x in row] for row in G.tolist()],'correction_gram':[[str(x) for x in row] for row in M.tolist()],'correction_gram_eigenvalues_numeric':np.linalg.eigvalsh(np.array(M,dtype=float)).tolist(),'mean_original_weight_in_normalized_projected_code':float(sp.trace(G)/3),'anchor_rank':G.rank(),'all_three_anchor_directions_admit_dressing':True,'all_two_site_protection_restored':False,'status':'PASS'}
Path(__file__).with_name('dressing_results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
