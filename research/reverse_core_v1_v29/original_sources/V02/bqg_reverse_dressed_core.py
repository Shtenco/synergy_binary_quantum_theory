"""Recheck V12 interval feasibility for an isometry on the entire anchor space.
Then build the rank-three V48-to-K5 polar transport and selected-row dressed core.
The exact statement is conditional on the archived interval inputs and support rule.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys,json,math,itertools as it
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as s
from scipy.linalg import null_space
R=Path(__file__).parent;base=R/'bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12';sys.path.insert(0,str(base))
from interval_b import B,up,gamma,eye
from certify_logical_kl import fro,pos
# Re-run the actual finite interval checks, not the previously reported flag.
a=np.load(base/'exact_A_intervals.npz');b=np.load(base/'kkv_interval_matrix.npz');z=np.load(base/'logical_kl_candidate.npz')
AA=B(a['center'],a['radius']);BB=B(b['center'],b['radius']);x=B(z['X0']);Y=B(-np.linalg.solve(z['A']@z['A'].T,z['B']))
errA=pos(AA@AA.T,.30**2,1e-4);errX=pos(eye(64).mul(F(.4146**2))-x.T@x,0,1e-6)
r=fro(AA@x+BB);rs=fro(x-AA.T@Y);dx=float(up(r/.30+rs));assert .4146+dx<.415 and .415**2<.18
# Use actual archived operator midpoint and an arbitrary kernel isometry, no fitted code.
A=a['center'];C=b['center'];X0=-np.linalg.pinv(A)@C;N=null_space(A);assert N.shape==(128,64)
e,Q=np.linalg.eigh(.18*np.eye(64)-X0.T@X0);assert e[0]>0;X=X0+N@((Q*np.sqrt(e))@Q.T)
row=float(np.linalg.norm(A@X+C));iso=float(np.linalg.norm(X.T@X-.18*np.eye(64)))
# The reverse rank-3 core from the V48 overlap. Recover K5 isometry and V48 basis.
j=json.loads((R/'bqg_reverse_core_results.json').read_text());z0=list(map(s.sympify,j['exact_tensor']));V=np.array([float(x*6/s.sqrt(7)) for x in z0]).reshape(2,16).T
U=np.kron(np.kron(V,V),np.kron(V,V));Ybasis=np.array([[1,1],[1j,-1j]])/np.sqrt(2)
# Reproduce exact V48 orbit construction in an independent compact form.
vs=range(16);gr=[]
for p in it.permutations(range(4)):
 odd=sum(p[i]>p[k] for i in range(4) for k in range(i+1,4))%2
 for t in vs:gr.append((tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in vs),65535*odd))
orb=[];owner={}
for x in range(65536):
 if x.bit_count()!=8 or x in owner:continue
 o=sorted({sum(1<<q[i] for i in vs if x>>i&1)^c for q,c in gr});i=len(orb);orb.append(o);owner.update({y:i for y in o})
D=s.diag(*map(len,orb));T=s.zeros(72);ed=[(1<<a)|(1<<(a^(1<<d))) for a in vs for d in range(4) if not a>>d&1]
for i,o in enumerate(orb):
 for e in ed:
  if (o[0]&e).bit_count()==1:T[i,owner[o[0]^e]]+=1
stars=[sum(1<<(v^(1<<d)) for d in range(4)) for v in vs];par=sum(1<<v for v in vs if v.bit_count()%2==0)
sel=[i for i,o in enumerate(orb) if all(all((x&m) not in (0,m) for m in stars) and (x&par).bit_count()==4 for x in o)];L=s.eye(72)[:,sel];K=L*s.Matrix.hstack(*(T*L).nullspace());assert K.cols==3
W=np.zeros((2,)*16+(3,));kn=np.array(K,dtype=float)
for i,o in enumerate(orb):
 for x in o:W[tuple((x>>v)&1 for v in vs)]=kn[i]
for ax in vs:W=np.moveaxis(np.tensordot(Ybasis,W,axes=(1,ax)),0,ax)
W=W.reshape(65536,3);W=W@np.linalg.inv(np.linalg.cholesky(W.conj().T@W).conj().T)
# QP polar isometry from V48 into the tree. Exact rank certified independently by bqg_reverse_joint_core.py.
S=U.conj().T@W;e,Q=np.linalg.eigh(S.conj().T@S);assert e[0]>0
J=S@(Q*(1/np.sqrt(e)))@Q.conj().T;F0=U@J
meta=json.loads((base/'parallel_B_results.json').read_text());active=meta['active'];rest=[v for v in vs if v not in active];f=F0.reshape((2,)*16+(3,)).transpose(active+rest+[16]).reshape(64,-1)
g=X@f
row_core=float(np.linalg.norm((A@g+C@f)/math.sqrt(1.18)))
Ff=f.reshape(-1,3);Gg=g.reshape(-1,3);gram=(Ff.conj().T@Ff+Gg.conj().T@Gg)/1.18
vol=json.loads((base/'volume_certificate.json').read_text())
out=dict(scope='Exact V12 selected-row isometric lift of the reverse V48/K5 rank-three carrier, conditional on the archived interval input/support. Numerical realization uses midpoint matrices. Does not imply that undressed V48 star/exchange constraints are satisfied; they are transported observables.',sigma_A_lower=.30,approx_X0_norm_upper=.4146,exact_X0_perturbation_upper=dx,exact_X0_norm_upper=.415,c='9/50',anchor_weight='50/59',volume_lower=vol['normalized_anchor_lower'],full_anchor_dimension=65536,reverse_core_dimension=3,local_row_residual=row,local_isometry_residual=iso,root_polar_isometry_defect=float(np.linalg.norm(J.conj().T@J-np.eye(3))),dressed_core_gram_defect=float(np.linalg.norm(gram-np.eye(3))),dressed_selected_row_residual=row_core,overlap_eigenvalues=e.tolist(),interval_A_cholesky_defect=errA,interval_X_cholesky_defect=errX)
(R/'bqg_reverse_dressed_core_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));print('PASS')
