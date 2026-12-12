"""Test sector-resolved active-site Gauss-basis projectors on the V14 repair.
Exact dyadic evaluation for the strongest witness, with a uniform bound on
its variation throughout the certified local solution ball.  Not a no-go
for other repairs or for unspecified physical error algebras.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys,json,itertools as it,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
H=Path(__file__).resolve().parent;D=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else H.parent/'bqg_v13';sys.path.insert(0,str(D))
from interval_b import B
from logical_kl import W46
import e_pilot as E
import frontier as G

def main():
    z=np.load(D/'logical_kl_candidate.npz');u=np.load(D/'joint_error_candidate.npz');ss=np.triu(z['S'])+np.triu(z['S'],1).T;X=(B(z['X0'])+B(z['N'])@B(u['U'])@B(ss)).c
    active=json.loads((D/'parallel_B_results.json').read_text())['active'];rest=[i for i in range(16) if i not in active];W=W46().transpose(active+rest+[16]).reshape(64,1024,3);assert np.array_equal(W,z['W_active'])
    rows=json.loads((D/'repair_B_leakage_results.json').read_text())['rows'][:2];stats=[]
    for b,row in enumerate(rows):
        s=G.parse(row['sector']);ds=[len(E.ks(E.local(s,v))) for v in active];assert math.prod(ds)==64
        Y=np.einsum('ab,bpj->apj',X[64*b:64*(b+1)],W)
        for a,v in enumerate(active):
            if ds[a]==1:continue
            for k in range(ds[a]):
                ids=np.flatnonzero(np.indices(ds)[a].reshape(-1)==k);M=np.einsum('api,apj->ij',Y[ids],Y[ids])/1.18
                for i,j in it.combinations(range(3),2):stats.append(dict(sector=b,vertex=v,intertwiner_index=k,i=i,j=j,diag_difference=float(M[i,i]-M[j,j]),indices=ids.tolist(),dims=ds))
    best=max(stats,key=lambda x:abs(x['diag_difference']));b=best['sector'];Y=X[64*b:64*(b+1)];i,j=best['i'],best['j'];ids=best['indices'];
    def exact(j):
        summ=F(0);sup=(W[:,:,j]!=0)
        for p in np.flatnonzero(np.any(sup,axis=0)):
            aa=np.flatnonzero(sup[:,p]);
            for r in ids:
                s=sum((F(float(Y[r,a])) for a in aa),F(0));summ+=s*s
        return summ*F(50,59*96)
    exactdiff=exact(i)-exact(j)
    assert abs(float(exactdiff)-best['diag_difference'])<1e-12
    # From certified y-ball ||y||<=2e-6, ||R||<335, ||K||F=sqrt(2)||R y||.
    # ||X*-Xhat||F <=7e-8 + .425 sqrt(2)335(2e-6) <.000403.
    delta=F(403,1000000);assert 7e-8+.425*math.sqrt(2)*335*2e-6<float(delta)
    # For a contraction projector and each normalized W column the difference
    # of quadratic forms is <= delta(2*.425+delta), divided by 1+c.
    err=2*delta*(F(85,100)+delta)*F(50,59);lower=abs(exactdiff)-err
    out=dict(scope=__doc__,tests=len(stats),witness=best,exact_dyadic_difference=float(exactdiff),exact_difference_rational=str(exactdiff),candidate_distance_upper=float(delta),diagonal_difference_error_upper=float(err),certified_absolute_lower=float(lower),certified=lower>0)
    (H/'active_error_witness.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));assert lower>0
if __name__=='__main__':main()
