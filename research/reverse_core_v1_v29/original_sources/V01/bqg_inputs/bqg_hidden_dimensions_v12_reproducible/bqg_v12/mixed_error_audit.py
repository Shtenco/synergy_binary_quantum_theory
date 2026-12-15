"""Test products of spin-label projectors with spectator Pauli errors on the
V12 numerical balanced code. Not an assertion of physical error algebra.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np,itertools as it,json
from pathlib import Path
H=Path(__file__).parent
z=np.load(H/'logical_kl_candidate.npz');W=z['W_active'];X=z['X'];active=json.loads((H/'parallel_B_results.json').read_text())['active'];rest=[i for i in range(16) if i not in active];p=np.arange(1024);phase=np.array([(-1)**i.bit_count() for i in p]);ys=[W,np.einsum('ab,bpj->apj',X[:64],W),np.einsum('ab,bpj->apj',X[64:],W)]
# Reduced spectator matrix R_{ij}[p,q]=<F_i(p)|F_j(q)>.
R=[np.einsum('api,aqj->ijpq',y,y,optimize=True)/1.18 for y in ys];records=[]
for weight in range(1,4):
    mx=0;wit=None;totalmax=0;n=0;per=[0.,0.,0.]
    for sites in it.combinations(range(10),weight):
        for labels in it.product('XYZ',repeat=weight):
            f=sum(1<<(9-i) for i,c in zip(sites,labels) if c in 'XY');m=sum(1<<(9-i) for i,c in zip(sites,labels) if c in 'YZ');ph=phase[p&m]*(1j**labels.count('Y'));M=[r[:,:,p^f,p]@ph for r in R]
            de=[float(np.linalg.norm(a-np.trace(a)/3*np.eye(3),2)) for a in M];ds=float(np.linalg.norm(sum(M)-np.trace(sum(M))/3*np.eye(3),2));totalmax=max(totalmax,ds);per=[max(x,y) for x,y in zip(per,de)];n+=1
            if max(de)>mx:mx=max(de);wit=dict(vertices=[rest[i] for i in sites],paulis=''.join(labels),sector=int(np.argmax(de)),defect=mx,gram_real=M[int(np.argmax(de))].real.tolist(),gram_imag=M[int(np.argmax(de))].imag.tolist())
    records.append(dict(weight=weight,tested=n,max_separate_sector_defect=mx,per_sector_max=per,combined_spectator_defect=totalmax,witness=wit));print(records[-1],flush=True)
out=dict(scope=__doc__,spectator_vertices=rest,records=records);(H/'mixed_error_results.json').write_text(json.dumps(out,indent=2)+'\n')
