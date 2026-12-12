"""Exact signed root-zero axis permutation transports boundary KKV blocks.
The matrices are numerical (source blocks numeric); independent overlaps test
covariance. No arbitrary root translation or all-row kernel asserted.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys,json,itertools as it,math
from pathlib import Path
import numpy as np
H=Path(__file__).resolve().parent;D=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else H.parent/'bqg_v13';sys.path.insert(0,str(D))
import coupled_boundary as C
import e_pilot as E
import frontier as F
from interval_b import B,basis,eye,kron
p=lambda v:(v&12)|((v&1)<<1)|((v&2)>>1)

def spins(s):
    t=[0]*32
    for k,(v,w) in enumerate(F.ED):
        assert p(v)<p(w);t[F.edge(p(v),p(w))]=s[k]
    return tuple(t)
def local_map(s,v):
    sv=E.local(s,v);t=spins(s);tv=E.local(t,p(v));order=[list(E.N[v]).index(p(w)) for w in E.N[p(v)]];assert tuple(sv[i] for i in order)==tv
    a=basis(v,sv);b=basis(p(v),tv);d=a.c.shape[1];a=a.reshape(tuple(x+1 for x in sv)+(d,)).transpose(order+[4]).reshape(math.prod(x+1 for x in sv),d);return b.T@a

def tensor_map(s):
    u=C.union;v=tuple(p(i) for i in u);l=[local_map(s,i) for i in u];ds=[a.c.shape[1] for a in l];dt=[a.c.shape[0] for a in l];M=kron(l);M=M.reshape(tuple(dt+ds)).transpose([v.index(i) for i in u]+list(range(len(u),2*len(u)))).reshape(math.prod(dt),math.prod(ds));return M

def main():
    assert spins(C.t)==C.t
    assert all(E.signs(p(a),p(b),p(c))==-E.signs(a,b,c) for a,b,c in it.permutations(F.AX,3))
    assert {tuple(sorted(map(p,q))) for q in (C.q1,C.q2)}=={C.q1,C.q2}
    T=tensor_map(C.t); assert (T.T@T-eye(T.c.shape[1])).normbound()<1e-10
    source={i:np.load(D/f'boundary_block_{i:02}.npz')['B'] for i in range(16) if (D/f'boundary_block_{i:02}.npz').exists()};allb=dict(source);rows=[]
    for i,A in source.items():
        s=C.bs[i];j=C.bs.index(spins(s));S=tensor_map(s);err=(S.T@S-eye(S.c.shape[1])).normbound();assert err<1e-10
        Z=-T.c@A@S.c.T
        if j in source:
            reg=float(np.linalg.norm(Z-source[j]));assert reg<1e-9,(i,j,reg)
        else:
            reg=None;allb[j]=Z;np.savez_compressed(H/f'boundary_transferred_{j:02}.npz',B=Z,source=i,source_map=S.c,source_radius=S.r,target_map=T.c,target_radius=T.r)
        rows.append(dict(source=i,target=j,independent_regression=reg,source_map_orthogonality_bound=err))
    def stats(ids):
        M=np.hstack([allb[i] for i in ids]);u,s,vh=np.linalg.svd(M,full_matrices=False);r=int(sum(s>1e-10));Q=u[:,:r];B0=allb[0];res=B0-Q@(Q.conj().T@B0)
        return dict(ids=ids,shape=list(M.shape),rank=r,min_positive=float(s[r-1]),anchor_residual=float(np.linalg.norm(res)),relative_residual=float(np.linalg.norm(res)/np.linalg.norm(B0)))
    out=dict(scope=__doc__,direct=len(source),available=len(allb),missing=sorted(set(range(16))-allb.keys()),transfers=rows,stack=stats(sorted(set(allb)-{0})),target_map_orthogonality_bound=(T.T@T-eye(T.c.shape[1])).normbound())
    (H/'boundary_symmetry_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
