"""Original V18 source: mixed metric/history action and ordered-route defect.
The doubled ordered-route block is an algebraic realization, not an
identification with original physical degrees of freedom. No fitted terms.
"""
import hashlib, importlib.util, itertools, json, pathlib, sys, tempfile
from collections import Counter
import sympy as S
import numpy as np

def load(path,name):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);return mod

def verify(path):
    mon=load(path,'original_payload');payload=mon.payload()
    key='V18/bqg_reverse_v18/micro_inverse.py';src=mon.original_bytes(payload,key)
    sha=hashlib.sha256(src).hexdigest();assert sha=='864c43c6e0499b2a0b603c93f51dca887822a05464558220679403b751825451'
    route=mon.original_bytes(payload,'V18/bqg_reverse_v18/route_metric.py');assert hashlib.sha256(route).hexdigest()=='63589caf559ecc33dcce1a67e56130b32132958ffa08d5d0194ea33ebd72da51'
    with tempfile.TemporaryDirectory() as d:
        p=pathlib.Path(d)/'micro_inverse.py';p.write_bytes(src);m=load(p,'v18');raw,paths=m.build_raw()
    D=S.diag(*map(int,m.G));K=raw+raw.transpose(0,2,1);J=[4*D.inv()*S.Matrix(a.tolist()) for a in K]
    assert paths==30720 and all(A.T*D==D*A and all(x.is_Integer for x in A) for A in J)
    N=S.Matrix(K.reshape(700,140).tolist()).nullspace();assert len(N)==3
    n=next(v/v[4] for v in N if v[4]!=0);assert (n.T*D*n)[0]==464
    for j in J:assert j*n==S.zeros(140,1)
    # On the exact one-dimensional support of n, the flux is rational.
    # Q120 diagonal components in those singlets follow original route_metric.py.
    labels=list(itertools.combinations_with_replacement(range(3),2));qn=[S.zeros(140,1) for _ in labels]
    groups=Counter();tests=nonzero=0;mask73=None
    for mask,(neigh,deg,ds,ix,dim) in m.mask_meta.items():
        if dim!=1:continue
        assert all(d in (0,2) for d in deg)
        q=S.zeros(3)
        for v in m.V:
            legs=m.NEIG[v][:3]
            for a,b in itertools.product(range(3),repeat=2):
                if legs[a] in neigh[v] and legs[b] in neigh[v]:q[a,b]+=1 if a==b else -1
        for l,(a,b) in enumerate(labels):qn[l][ix]=18*q[a,b]*n[ix]
        for a,b in itertools.combinations(range(3),2):
            x,y,z=map(S.Integer,(q[a,a],q[b,b],q[a,a]+q[b,b]+2*q[a,b]));assert min(x,y,z)>=0
            A,B,C=map(S.sqrt,(x,y,z))
            old=S.expand(S.Rational(3,320)*(x-y-C*(A-B)))
            odd=S.expand(S.Rational(3,320)*((C-B)*B-(C-A)*A))
            assert S.simplify(old-odd)==0
            tests+=1;nonzero+=int(S.simplify(old)!=0)
            if mask==73 and (a,b)==(0,1):mask73=str(S.simplify(old))
            if n[ix]!=0 and (a,b)==(0,1):groups[int(x),int(y),int(z)]+=int(m.G[ix])*int(n[ix])**2
    assert tests==114 and nonzero==65 and sum(groups.values())==464
    V=S.Matrix.hstack(*[j*v for j in J for v in qn]);G=V.T*D*V
    rank=V.rank();assert rank==G.rank()
    diag=[int(G[i,i]) for i in range(30)];assert all(x>=0 for x in diag)
    example=S.Rational(diag[1],464*2*120**2);assert example>0
    mean=lambda f:S.simplify(sum(w*f(a,b,c) for (a,b,c),w in groups.items())/464)
    A,B,C=[mean(lambda a,b,c:S.sqrt(a)),mean(lambda a,b,c:S.sqrt(b)),mean(lambda a,b,c:S.sqrt(c))]
    qa,qb=mean(lambda a,b,c:a),mean(lambda a,b,c:b)
    old=mean(lambda a,b,c:S.Rational(3,320)*(a-b-S.sqrt(c)*(S.sqrt(a)-S.sqrt(b))))
    compressed=S.simplify(S.Rational(3,320)*(2*(qa-qb)-(A*A-B*B)-C*(A-B)))
    Q=np.zeros((3,3,140,140))
    for mask,(neigh,deg,ds,ix,dim) in m.mask_meta.items():
        for v in m.V:
            legs=m.NEIG[v][:3];d=deg[v];T=m.B[d].reshape(ds[v],-1).astype(float);T/=np.linalg.norm(T,axis=1)[:,None]
            for a,b in itertools.product(range(3),repeat=2):
                if legs[a] not in neigh[v] or legs[b] not in neigh[v]:continue
                if a==b:local=.75*np.eye(ds[v])
                else:
                    ta,tb=neigh[v].index(legs[a]),neigh[v].index(legs[b]);sw=T.reshape((ds[v],)+(2,)*d).swapaxes(ta+1,tb+1).reshape(ds[v],-1)
                    local=.5*(T@sw.T)-.25*np.eye(ds[v])
                block=np.ones((1,1))
                for u in m.V:block=np.kron(block,local if u==v else np.eye(ds[u]))
                Q[a,b,ix:ix+dim,ix:ix+dim]+=block/5
    from functools import lru_cache
    @lru_cache(None)
    def omega(k):
        X=np.einsum('a,b,abij->ij',k,k,Q);W=np.zeros_like(X)
        for _,(_,_,_,ix,dim) in m.mask_meta.items():
            sl=slice(ix,ix+dim);lam,U=np.linalg.eigh(X[sl,sl]);assert min(lam)>-1e-10
            W[sl,sl]=(U*np.sqrt(np.maximum(lam,0)))@U.T
        return W
    full=[]
    for k in [(0,0,0),(5,4,3),(7,3,-2),(4,-5,6)]:
        for s,r in [((1,0,0),(0,1,0)),((1,0,0),(0,0,1)),((0,1,0),(0,0,1)),((1,1,0),(0,1,1)),((1,0,-1),(1,1,0)),((0,1,-1),(1,0,1))]:
            ks=tuple(x+y for x,y in zip(k,s));kr=tuple(x+y for x,y in zip(k,r));kt=tuple(x+y for x,y in zip(ks,r))
            W,A,B,C=map(omega,[k,ks,kr,kt])
            even=((C+B)@(B+W)-(C+A)@(A+W))/16
            odd=((C-B)@(B-W)-(C-A)@(A-W))/16
            shift=np.einsum('a,b,abij->ij',np.array(k)+(np.array(s)+r)/2,np.array(r)-s,Q)/4
            err=float(np.linalg.norm(even-odd-shift));scale=max(1.,float(np.linalg.norm(shift)))
            assert err/scale<1e-10
            full.append(dict(k=k,s=s,r=r,relative_error=err/scale,old_defect=float(np.linalg.norm(even-shift))))
    return dict(full_matrix_tests=len(full),full_matrix_entries=len(full)*140*140,maximum_relative_error=max(t['relative_error'] for t in full),maximum_old_defect=max(t['old_defect'] for t in full),full_matrix_results=full,scope='Original V18 finite Euclidean route; ordered-pair completion is not a proven microscopic identification',source_sha256=sha,paths=paths,common_kernel_dimension=3,n1_norm_squared=464,scalar_sector_checks=tests,nonzero_defects=nonzero,exact_ordering_defect_matches=tests,mask73_residual=mask73,projected_residual=str(old),projected_residual_approx=float(old),project_each_route_residual=str(compressed),project_each_route_residual_approx=float(compressed),mixed_vectors=30,mixed_rank=rank,mixed_positive_norm_count=sum(x>0 for x in diag),mixed_gram_diagonal=diag,example_Q01_H0_squared_norm=str(example))

if __name__=='__main__':
    r=verify(sys.argv[1]);print(json.dumps(r,indent=2));pathlib.Path(sys.argv[2]).write_text(json.dumps(r,indent=2)+'\n')
