"""Actual E on two complementary squares at root 0, uniform spins on each.
Select uniform output rows only. Full input preimages *within this ansatz*.
Never confuse with all E/B rows or the full spin carrier.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import json,time,math,itertools as it
import numpy as np
import scipy.linalg as la
import reduced_ray as R
P=R.P; H=R.H; D=R.D
Q=[(1,2),(4,8)];act=[0,1,2,3,4,8,12];rest=[v for v in P.V if v not in act]
edges=[{P.edge(x,y) for x,y in [(0,a),(a,a^b),(a^b,b),(b,0)]} for a,b in Q]
def s(m,n):return tuple(m if e in edges[0] else n if e in edges[1] else 1 for e in range(32))
def dim(x):return [len(P.ks(P.local(s(*x),v))) for v in act]
def nd(x):return math.prod(dim(x))
def emb(A,xy,uv,q):
    a,b=q; nodes=tuple(sorted((0,a,b,a^b)));di=dim(xy);do=dim(uv);i=[act.index(v) for v in nodes];other=[k for k in range(7) if k not in i];order=i+other;inv=np.argsort(order);d=math.prod(di[k] for k in other);assert all(di[k]==do[k] for k in other)
    return np.kron(A,np.eye(d)).reshape(tuple(do[k] for k in order)+tuple(di[k] for k in order)).transpose(list(inv)+list(inv+7)).reshape(nd(uv),nd(xy))
cache={}
def map_(x,y):
    key=(x,y)
    if key in cache:return cache[key]
    d=[k for k in range(2) if x[k]!=y[k]]; assert len(d)==1 and abs(x[d[0]]-y[d[0]])==1
    q=Q[d[0]];A=R.block(s(*x),s(*y),*q);cache[key]=emb(A,x,y,q);R.clear();return cache[key]
def near(y):
    for k in range(2):
        for e in (-1,1):
            x=list(y);x[k]+=e
            if min(x)>=0:yield tuple(x)
def slices(xs):
    a=0;z={}
    for x in xs:z[x]=slice(a,a+nd(x));a+=nd(x)
    return a,z

def main():
    W=np.load(D/'deps/bqg_v61/joint_six_candidate.npz')['axis_W'].reshape((2,)*16+(3,)).transpose(act+rest+[16]).reshape(128,-1)
    rows=[]; start=time.time()
    for L in (1,2,3,4):
        targets=[y for y in it.product(range(L+1),repeat=2) if sum(y)%2==1];ins=sorted({x for y in targets for x in near(y)}-{(1,1)});nr,rs=slices(targets);nc,cs=slices(ins);A=np.zeros((nr,128),complex);B=np.zeros((nr,nc),complex)
        for y in targets:
            for x in near(y):
                block=map_(x,y)
                if x==(1,1):A[rs[y]]=block
                else:B[rs[y],cs[x]]=block
        # Anchor held fixed. Solve in the regularity-weighted norm, not the unweighted norm.
        weights=np.concatenate([np.full(nd(x),max(1,*x)**6.5) for x in ins]);Dmat=B/weights
        u,sv,vh=la.svd(Dmat,full_matrices=False,lapack_driver='gesdd');rank=int(sum(sv>max(1e-12,max(sv)*1e-11)));p=u[:,:rank];rhs=A@W
        Y=p.conj().T@rhs;err=np.linalg.norm(rhs-p@Y);f=-(vh[:rank].conj().T/sv[:rank])@Y
        weighted=f.reshape(-1,3).conj().T@f.reshape(-1,3);X=f/weights[:,None];ordinary=X.reshape(-1,3).conj().T@X.reshape(-1,3);res=B@X+rhs
        row={'L':L,'targets':len(targets),'inputs':len(ins),'rows':nr,'columns':nc,'rank':rank,'max_singular':float(sv[0]),'min_nonzero_singular':float(sv[rank-1]) if rank else 0,'max_discarded_singular':float(sv[rank]) if rank<len(sv) else 0,'rhs_norm':float(np.linalg.norm(rhs)),'residual':float(np.linalg.norm(res)),'projection_residual':float(err),'weighted_cost_eig':np.linalg.eigvalsh(weighted).tolist(),'unweighted_cost_eig':np.linalg.eigvalsh(ordinary).tolist(),'elapsed':time.time()-start}
        rows.append(row);print(json.dumps(row),flush=True);(H/'coupled_squares_results.json').write_text(json.dumps({'scope':__doc__,'rows':rows},indent=2)+'\n')
        np.savez_compressed(H/f'coupled_L{L}.npz',A=A,B=B,weights=weights,targets=np.array(targets),inputs=np.array(ins),logical_cost=weighted)
if __name__=='__main__':main()
