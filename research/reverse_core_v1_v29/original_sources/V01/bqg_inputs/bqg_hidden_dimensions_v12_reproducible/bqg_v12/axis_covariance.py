"""Exact root-zero covariance under swapping axes 4 and 8 for V41/V42 formula.
Every canonical edge orientation is preserved. Magnetic leg permutation is
unitary; on Gauss spaces it is a recoupling matrix. Alternating Q changes sign,
absolute volume V is invariant. E and K each acquire the permutation sign;
KKV acquires the outer triple sign (two K signs cancel). No assertion about
arbitrary root translations or graph-changing HDA.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np,itertools as it,math,json
from pathlib import Path
import e_pilot as E
import frontier as F
from interval_b import B,basis,eye,kron
H=Path(__file__).parent
p=lambda v:(v&3)|((v&4)<<1)|((v&8)>>1)
def spins(s):
    t=[0]*32
    for k,(v,w) in enumerate(F.ED):assert p(v)<p(w);t[F.edge(p(v),p(w))]=s[k]
    return tuple(t)
def local_map(s,v):
    sv=E.local(s,v);t=spins(s);tv=E.local(t,p(v));order=[list(E.N[v]).index(p(w)) for w in E.N[p(v)]];assert tuple(sv[i] for i in order)==tv
    a=basis(v,sv);b=basis(p(v),tv);d=a.c.shape[1];a=a.reshape(tuple(x+1 for x in sv)+(d,)).transpose(order+[4]).reshape(math.prod(x+1 for x in sv),d);return b.T@a

def main():
    j=json.loads((H/'parallel_B_results.json').read_text());s,t=tuple(j['s']),tuple(j['t']);u=tuple(j['active']);assert tuple(sorted(p(v) for v in u))==tuple(p(v) for v in u)
    # Check oriented triple parity for all terms and the edge orientations.
    for a,b,c in it.permutations(F.AX,3):assert E.signs(p(a),p(b),p(c))==-E.signs(a,b,c)
    Si=kron([local_map(s,v) for v in u]);So=kron([local_map(t,v) for v in u]);di=(Si.T@Si-eye(64)).normbound();do=(So.T@So-eye(64)).normbound();assert max(di,do)<1e-10
    q=np.load(H/'kkv_interval_matrix.npz');A=B(q['center'],q['radius']);Z=-(So@A@Si.T);Y=B(np.linalg.inv(Z.c));defect=(eye(64)-Y@Z).normbound();assert defect<1
    regression=None
    if (H/'boundary_block_00.npz').exists():
        ref=np.load(H/'boundary_block_00.npz')['B'];regression=float(np.linalg.norm(Z.c-ref.imag));assert regression<1e-9,regression
    out=dict(scope=__doc__,edge_orientation_checks=32,oriented_triple_checks=24,source_basis_defect=di,target_basis_defect=do,rank=64,interval_inverse_defect=defect,independent_numeric_regression=regression)
    np.savez_compressed(H/'boundary_anchor_interval.npz',center=Z.c,radius=Z.r,left_inverse=Y.c,source_basis=Si.c,target_basis=So.c)
    (H/'axis_covariance_results.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
