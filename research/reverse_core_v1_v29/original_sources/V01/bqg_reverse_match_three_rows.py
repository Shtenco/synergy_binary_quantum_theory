"""Apply the original three-row E/KKV trial operator to K5-derived boundary states.
No new Hamiltonian coefficients or extra spin sectors. This tests a reverse target
using previously archived selected rows, not the full physical constraints.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys,json,math,itertools as it
from pathlib import Path
import numpy as np
import sympy as sy
from scipy import sparse as sp
from scipy.sparse.linalg import splu
R=Path(__file__).parent;base=R/'bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12';sys.path.insert(0,str(base))
import frontier as F,e_pilot as E
from logical_kl import W46
j=json.loads((R/'bqg_reverse_core_results.json').read_text());Z=[sy.sympify(x) for x in j['exact_tensor']]
V=np.array([float(z*sy.sqrt(sy.Rational(36,7))) for z in Z]).reshape(2,16).T
U4=np.kron(np.kron(V,V),np.kron(V,V))
W=W46().reshape(65536,3);UY=np.array([[1,1],[1j,-1j]])/math.sqrt(2)
Wreal=W.reshape((2,)*16+(3,))
for ax in range(16):Wreal=np.moveaxis(np.tensordot(UY,Wreal,axes=(1,ax)),0,ax)
Wreal=Wreal.reshape(65536,3);overlap=U4.T@Wreal;G0=overlap.conj().T@overlap
old=json.loads((R/'bqg_joint_transfer_results.json').read_text());new=json.loads((R/'bqg_three_row_transfer_results.json').read_text());z1=np.load(R/'bqg_joint_transfer_matrices.npz');z2=np.load(R/'bqg_three_row_transfer_matrices.npz')
ts=[F.parse(t) for t in new['targets']];s0=(1,)*32;ss=[F.parse(x['source']) for x in old['records']];private=[F.parse(x['source']) for x in new['private_maps']]
u=tuple(sorted({v for q in F.QS for v in (0,*q,q[0]^q[1])}));rest=tuple(v for v in F.V if v not in u);dt=[E.dims(t) for t in ts];du=[[dd[v] for v in u] for dd in dt];d=[math.prod(dd) for dd in du];spect=2**len(rest)
def embed(M,ns,s,k):
 ds=E.dims(s);other=tuple(v for v in u if v not in ns);order=ns+other;assert all(ds[v]==dt[k][v] for v in other);X=sp.kron(sp.coo_matrix(M),sp.eye(math.prod(ds[v] for v in other)),format='coo');p=[order.index(v) for v in u];r=np.ravel_multi_index(np.array(np.unravel_index(X.row,[dt[k][v] for v in order]))[p],du[k]);c=np.ravel_multi_index(np.array(np.unravel_index(X.col,[ds[v] for v in order]))[p],[ds[v] for v in u]);return sp.coo_matrix((X.data,(r,c)),shape=(d[k],math.prod(ds[v] for v in u))).tocsc()
Gs={p:sp.csc_matrix((sum(d),sum(d)),dtype=complex) for p in (0,13)};bindex={b['source_index']:b for b in new['B_cross_blocks']}
for i,s in enumerate(ss):
 parts=[];n=math.prod(E.dims(s)[v] for v in u)
 for k in range(2):
  rec=old['records'][i]['rows'][k];parts.append(embed(z1[f'E{k}_{i}'],tuple(rec['active']),s,k) if rec is not None else sp.csc_matrix((d[k],n),dtype=complex))
 parts.append(embed(z2[f'B3_{i}'],tuple(bindex[i]['active']),s,2) if i in bindex else sp.csc_matrix((d[2],n),dtype=complex));B=sp.vstack(parts,format='csc');gram=B@B.conj().T
 for p in Gs:Gs[p]+=gram/max(s)**p
for i,s in enumerate(private):
 rec=new['private_maps'][i];A=embed(z2[f'E3_{i}'],tuple(rec['active']),s,2);B=sp.vstack([sp.csc_matrix((d[0]+d[1],A.shape[1]),dtype=complex),A],format='csc');gram=B@B.conj().T
 for p in Gs:Gs[p]+=gram/max(s)**p
meta=json.loads((base/'parallel_B_results.json').read_text());ba=tuple(meta['active']);q=E.q_for(s0,ts[2]);ns=tuple(sorted((0,*q,q[0]^q[1])));B0=sp.vstack([embed(z1['B1'],ba,s0,0),embed(z1['B2'],ba,s0,1),embed(z2['E3_anchor'],ns,s0,2)],format='csc')
# Work in the same declared direct local basis as the earlier KKV placement control.
# Verify against the previous original W46 run before using the new target.
def form(U):return B0@U.reshape((2,)*16+(U.shape[1],)).transpose(u+rest+(16,)).reshape(2**len(u),-1)
def cost(Y,p,n):
 g=Gs[p];x=splu(g).solve(Y);C=np.einsum('ai,aj->ij',Y.reshape(-1,n).conj(),x.reshape(-1,n));C=(C+C.conj().T)/2;return C,float(np.linalg.norm(g@x-Y))
Yw=form(W);assert np.linalg.norm(Yw-z2['Y'])<1e-10
Y=form(U4);results={}
for p in Gs:
 Cw,rw=cost(Yw,p,3);target=np.array(new['results'][str(p)]['cost_eigenvalues']);assert np.max(np.abs(np.linalg.eigvalsh(Cw)-target))<1e-8
 C,err=cost(Y,p,16);G=np.eye(16)+C
 # Effective anchor compression after exact min-norm three-row dressing.
 H=overlap.conj().T@np.linalg.solve(G,overlap);H=(H+H.conj().T)/2
 # The Gram of the three exact anchor-normalized combinations in the chosen root subspace.
 vals=np.linalg.eigvalsh(H);results[str(p)]={'prior_W_cost_regression_max_difference':float(np.max(np.abs(np.linalg.eigvalsh(Cw)-target))), 'root_cost_min':float(np.linalg.eigvalsh(C)[0]),'root_cost_max':float(np.linalg.eigvalsh(C)[-1]),'normal_equation_residual':err,'V46_dressed_tree_overlap_eigenvalues':vals.tolist(),'anchor_normalized_min_norm_cost_max':float(1/vals[0])}
 print(p,results[str(p)],flush=True)
j['reverse_three_rows']={'scope':'Numerical minimum-norm reverse match, original three root0 E/KKV rows and 170 correction sectors; no new rows. Assumes the declared local port/basis identification. Prior interval surjectivity certificate applies to selected trial operator, not all H constraints.','root_dimension':16,'V46_overlap_rank':3,'results':results}
(R/'bqg_reverse_core_results.json').write_text(json.dumps(j,indent=2)+'\n')
print('PASS',flush=True)
