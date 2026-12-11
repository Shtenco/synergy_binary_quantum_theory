#!/usr/bin/env python3
"""Independent archive checks: full anchor image, spin ray and exact dimension residues."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import json,math
from pathlib import Path
import numpy as np
import opt_einsum as oe
H=Path(__file__).resolve().parent
p=json.loads((H/'pair_amplitudes_results.json').read_text());z=np.load(H/'pair_amplitudes.npz');R,A=z['R'],z['A']
u,s,v=np.linalg.svd(R,full_matrices=False);rank=int(sum(s>1e-10));Q=u[:,:rank];err=float(np.linalg.norm(A-Q@(Q.conj().T@A)));assert rank==246 and err<1e-12
x=p['global_cost_eigenvalues_if_covariant'];weights=1/(1+np.array(x));
ray=json.loads((H/'spin_ray_results.json').read_text());z=np.load(H/'spin_ray_matrices.npz');off=[];errs=[];product=np.eye(16,dtype=complex)
for row in ray['rows']:
 m=row['output_doubled_spin'];M=z['M'+str(m)];lo=z['lo'+str(m)];hi=z['hi'+str(m)];off.append(float(np.linalg.norm(M-np.diag(np.diag(M)))));errs.append(float(np.linalg.norm(hi@M+lo)));product=M@product
assert max(off)<1e-10 and max(errs)<1e-10
# Reorder contraction using a different path and different prime for independent checks up to M=3.
E=sorted((v,v^(1<<a)) for v in range(16) for a in range(4) if not(v>>a&1));labels=[[i for i,e in enumerate(E) if v in e] for v in range(16)];counts=json.loads((H/'spin_count_results.json').read_text());checks=[];prime=999983
for row in counts['rows'][:4]:
 M=row['max_doubled_spin'];q=M+1;T=np.zeros((q,)*4,np.int64)
 for ind in np.ndindex(T.shape):
  a,b,c,d=ind;T[ind]=len(set(range(abs(a-b),a+b+1,2))&set(range(abs(c-d),c+d+1,2)))
 # Reverse order of the nodes to choose a separate greedy contraction.
 nodes=[(T,lab) for lab in labels[::-1]];args=[]
 for a,L in nodes:args.extend([a,L])
 path,_=oe.contract_path(*args,[],optimize='greedy')
 for i,j in path:
  a,A0=nodes[i];b,B0=nodes[j];common=[k for k in A0 if k in B0];C=[k for k in A0 if k not in common]+[k for k in B0 if k not in common];assert (prime-1)**2*q**len(common)<2**63
  v=np.tensordot(a,b,axes=([A0.index(k) for k in common],[B0.index(k) for k in common]))%prime
  for k in sorted((i,j),reverse=True):nodes.pop(k)
  nodes.append((v,C))
 r=int(nodes[0][0]);assert r==int(row['dimension'])%prime;checks.append({'M':M,'prime':prime,'residue':r})
result={'pair_full_128_column_anchor_image_residual':err,'pair_numerical_rank':rank,'largest_numerical_zero_sv':float(s[rank]),'smallest_nonzero_sv':float(s[rank-1]),'anchor_weights_conditional':weights.tolist(),'spin_label_compression_spread_numerical':float(np.ptp(weights)),'ray_transfer_offdiagonal_max':max(off),'ray_transfer_residual_max':max(errs),'dimension_independent_modular_checks':checks}
(H/'verify_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
