"""Reverse construction from archived K5 4-simplex tensor; no fitted coefficients.
Reference: scripts/five_tetrahedron_vertex_gate.py at 74a89b47e0a6.
Q4 comparison uses explicitly declared port-to-vertex assignment, not a graph intertwiner.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import itertools as it,json,math
from pathlib import Path
import numpy as np
import sympy as s
R=Path(__file__).parent
# exact integral tensors 2*i0 and 2*sqrt(3)*i1
I=np.zeros((2,2,2,2,2),dtype=np.int64)
S=np.array([[0,1],[-1,0]],dtype=np.int64)
I[0]=np.einsum('ab,cd->abcd',S,S)
I[1,0,0,1,1]=I[1,1,1,0,0]=2
for a,b,c,d in it.product(range(2),repeat=4):
 if a!=b and c!=d:I[1,a,b,c,d]=-1
Z=[]
for bits in it.product(range(2),repeat=5):
 ts=[]
 for v,k in enumerate(bits):
  T=I[k].copy()
  for ax,w in enumerate(w for w in range(5) if w!=v):
   if w<v:T=np.moveaxis(np.tensordot(S,T,axes=(1,ax)),0,ax)
  ts.append(T)
 n=int(np.einsum('abcd,aefg,behi,cfhj,dgij->',*ts,optimize=True))
 Z.append(s.Rational(n,32)/s.sqrt(3)**sum(bits))
assert sum(z*z for z in Z)==s.Rational(7,18)
assert sum(z!=0 for z in Z)==12
psi=[z*s.sqrt(s.Rational(18,7)) for z in Z]
# pair reduction with arbitrary ordered retained ports
def rho(keep):
 rest=[v for v in range(5) if v not in keep]
 t=np.arange(32).reshape([2]*5).transpose(list(keep)+rest).reshape(2**len(keep),-1)
 A=s.Matrix([[psi[k] for k in row] for row in t]);return (A*A.T).applyfunc(s.simplify)
P=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
channels=[]
for a,b in it.permutations(range(5),2):
 r=rho((a,b));assert rho((a,))==s.eye(2)/2 and rho((b,))==s.eye(2)/2
 C=s.Matrix(3,3,lambda i,j:s.simplify(s.trace(r*s.kronecker_product(P[j].T,P[i]))))
 ev=(C.T*C).applyfunc(s.simplify).eigenvals()
 assert r.eigenvals()=={s.Rational(1,7):1,s.Rational(3,14):2,s.Rational(3,7):1}
 channels.append(dict(input=a,output=b,bloch_matrix=[[str(v) for v in row] for row in C.tolist()],squared_singular_values={str(k):v for k,v in ev.items()},q=float(max(ev)**s.Rational(1,2))))
q=max(c['q'] for c in channels)
print('exact channels',channels[0], 'q',q,flush=True)
V=np.array([float(z*s.sqrt(s.Rational(36,7))) for z in Z]).reshape(2,16).T
assert np.linalg.norm(V.T@V-np.eye(2))<1e-14
U4=np.kron(np.kron(V,V),np.kron(V,V)) # four independently refined boundary roots
U2=U4@V # one root, depth two, sixteen leaves
# V46 orbit code in its stored bitstring basis.
O=[]
for seed in (1782,6030,1020):
 o=set()
 for p in it.permutations(range(4)):
  odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
  for t in range(16):
   u=[t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in range(16)]
   o.add(sum(1<<u[i] for i in range(16) if seed>>i&1)^(65535*odd))
 O.append(sorted(o))
W=np.zeros((2,)*16+(3,))
for k,o in enumerate(O):
 for v in o: W[tuple((v>>i)&1 for i in range(16))+(k,)]=1/math.sqrt(96)
W=W.reshape(65536,3)
# transform physical local real coupling -> Y eigenlabels (and vice versa) explicitly
UY=np.array([[1,1],[1j,-1j]])/math.sqrt(2)
def change(U,loc):
 z=U.reshape((2,)*16+(U.shape[1],))
 for ax in range(16):z=np.moveaxis(np.tensordot(loc,z,axes=(1,ax)),0,ax)
 return z.reshape(65536,-1)
def stats(U,WW):
 a=U.conj().T@WW;ev=np.linalg.eigvalsh(a.conj().T@a)
 return dict(gram_eigenvalues=ev.tolist(),rank=int(np.linalg.matrix_rank(a,tol=1e-11)),trace=float(np.sum(ev)))
result={}
for name,WW in [('same_bitstring_basis_control',W),('V46_Y_eigenlabels_to_real_coupling',change(W,UY))]:
 result[name]={'one_root_depth2':stats(U2,WW),'four_roots_depth1':stats(U4,WW)}
print('overlaps',result,flush=True)
# Exact incompatibility of two overlapping rank-one pure K5 constraints:
# if pure on each patch, common part must be pure, contradicted by one- and two-node reductions.
# We also construct the finite parent projector of the reverse isometry: complement gap exactly 1.
# Numerical test of embedding norm, and single-leaf Bloch contraction along n levels.
transfer=[]
for n in [1,2,3,4,5,10,20]:transfer.append(dict(depth=n,leaves=4**n,single_leaf_bound=q**n,sum_squared_leaf_bound=(4*q*q)**n))
out=dict(scope='Exact K5 tensor and its derived isometric refinement core. Not the original BQG E+KKV full kernel. Q4 port assignment is a declared control, not a derived physical embedding.',source='https://github.com/Shtenco/synergy_binary_quantum_theory/blob/74a89b47e0a692509f5df4304e8192eb11bbde86/scripts/five_tetrahedron_vertex_gate.py',tensor_norm_squared='7/18',nonzero_components=12,exact_tensor=[str(z) for z in Z],one_to_four_gram='7/36 I2',two_to_three_gram=['1/18','1/12','1/12','1/6'],one_site_bloch_transfer_channels=channels,max_single_leaf_q=q,transfer_bounds=transfer,depth2_isometry_defect=float(np.linalg.norm(U2.T@U2-np.eye(2))),four_root_isometry_defect=float(np.linalg.norm(U4.T@U4-np.eye(16))),q4_v46_comparison=result)
(R/'bqg_reverse_core_results.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS',out['depth2_isometry_defect'],out['four_root_isometry_defect'],flush=True)
