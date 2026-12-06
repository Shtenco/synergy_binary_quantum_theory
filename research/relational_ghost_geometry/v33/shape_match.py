#!/usr/bin/env python3
"""Independent equal-spin face-shape diagnostic on K5 (dual boundary of 4-simplex).
Squared flux-cross lengths at fixed equal nonzero volume; ordering chosen explicitly.
No HDA or physical-state claim.
"""
import itertools as it,json
from pathlib import Path
import numpy as np
import sympy as s
HERE=Path(__file__).resolve().parent
I=s.eye(2); X=s.Matrix([[0,1],[1,0]]); Z=s.diag(1,-1)
# Pair Casimirs on the standard k12=0,1 invariant basis, from recoupling.
A=-I/4-Z/2; B=-I/4+Z/4-s.sqrt(3)*X/4; C=-I/4+Z/4+s.sqrt(3)*X/4
pairs={(0,1):A,(2,3):A,(0,2):B,(1,3):B,(0,3):C,(1,2):C}
N={v:[w for w in range(5) if w!=v] for v in range(5)}
def op(v,w,u):
    q=tuple(sorted((N[v].index(w),N[v].index(u))))
    return s.kronecker_product(*[pairs[q] if k==v else I for k in range(5)])
D=[]
for v,w in it.combinations(range(5),2):
    for u in range(5):
        if u not in (v,w): D.append(op(v,w,u)-op(w,v,u))
M=sum((a*a for a in D),s.zeros(32));p=s.factor(M.charpoly().as_expr());ev=np.linalg.eigvalsh(np.array(M,dtype=float));print(p);print(ev)
# Independent check of local Casimirs using full 4-spin states.
import sys
sys.path.insert(0,str(HERE.parent/'bqg_v6'));import pw_core as P
J=P.spin_mats_cached(1); W=np.stack([P.intertwiner_tensor_cached((1,)*4,k).ravel() for k in (0,2)],axis=1)
err=0
for (a,b),q in pairs.items():
    mat=sum(np.kron(np.kron(np.kron(*[J[mu] if k in (a,b) else np.eye(2) for k in range(4)][:2]),J[mu] if 2 in (a,b) else np.eye(2)),J[mu] if 3 in (a,b) else np.eye(2)) for mu in range(3))
    err=max(err,float(np.linalg.norm(W.conj().T@mat@W-np.array(q,dtype=complex))))
assert err<1e-12,err
out=dict(scope='K5 equal-half spin Gauss sector; face shape tested by pair-dot equality, equivalent to equality of chosen squared-cross-flux lengths at constant volume. Not a universal metric or physical constraint.',constraints=len(D),dimension=32,characteristic_polynomial=str(p),spectrum=ev.tolist(),min_eigenvalue=float(ev[0]),max_eigenvalue=float(ev[-1]),local_reference_error=err)
(HERE/'shape_results.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
