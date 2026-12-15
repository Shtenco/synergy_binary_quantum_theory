#!/usr/bin/env python3
"""Projected KKV82 witness, conditional on original signed Q4 covariance.
Exact dyadic local CG recoupling; inherited outward binary64 midpoint/radius
contract. Sampled output rows provide a rank LOWER bound, not full rank.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import sys,json,itertools,math,time,argparse
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
import numpy as np
from scipy.linalg import qr
HERE=Path(__file__).resolve().parent
OMEGA=HERE.parent/'bqg_omega_x'
if not OMEGA.is_dir(): OMEGA=HERE.parent/'feshbach_pass10'
ORIG=HERE.parent/'original_sources/V01/bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12'
if ORIG.is_dir(): sys.path.insert(0,str(ORIG))
import certify_unique as C
try:
    import replay_kkv as K
except ModuleNotFoundError:
    import interval_b as K
sys.path.insert(0,str(OMEGA))
from frontier_rebuild import group,ED,N,INC,trace,dim,outputs,E,K as K_WORDS

def loc(s,v):return tuple(s[k] for k in INC[v])
def image(s,inv):return tuple(s[k] for k in inv)
@lru_cache(None)
def local_map(sp,perm):
    # perm[old leg] = new leg. Use outgoing basis, edge reversals counted once globally.
    inv=tuple(perm.index(i) for i in range(4));t=tuple(sp[i] for i in inv)
    B=C.basis(0,sp);Q=C.basis(0,t)
    out=C.project(Q,tuple({tuple(k[i] for i in inv):v for k,v in col.items()} for col in B))
    return K.fromI(out)
def maps(s,g):
    return [local_map(loc(s,v),tuple(N[g[v]].index(g[w]) for w in N[v])) for v in range(16)]
def phase(s,g):return (-1)**sum(s[i] for i,(v,w) in enumerate(ED) if g[v]>g[w])
def axis(M,X,axis):
    order=(axis,)+tuple(i for i in range(X.c.ndim) if i!=axis)
    Y=X.transpose(order);sh=Y.c.shape
    Z=M@Y.reshape(sh[0],-1)
    return Z.reshape(M.c.shape[0],*sh[1:]).transpose(tuple(np.argsort(order)))
def act(s,g,X):
    ds=tuple(len(C.basis(0,loc(s,v))) for v in range(16));Y=X.reshape(*ds,-1)
    for v,m in enumerate(maps(s,g)):Y=axis(m,Y,v)
    Y=Y.transpose(tuple(g.index(v) for v in range(16))+(16,))
    return Y.reshape(math.prod(Y.c.shape[:-1]),-1).mul(phase(s,g))
def rankcert(A):
    # Numerical QR chooses a square minor only; interval inverse certifies it.
    _,R,p=qr(A.c,pivoting=True,mode='economic');d=np.abs(np.diag(R));r=int(np.sum(d>1e-9));print('numerical rank',r,'diag tail',d[max(0,r-3):r+3],flush=True)
    assert r>0
    for n in sorted(set([r,min(r,384),min(r,256),min(r,128),min(r,64)]),reverse=True):
        cols=p[:n];_,_,rp=qr(A.c[:,cols].T,pivoting=True,mode='economic');rows=rp[:n]
        B=A[np.ix_(rows,cols)];Y=K.B(np.linalg.inv(B.c));D=K.eye(n)-Y@B
        def normup(X):return float(K.up(np.max(K.up(np.sum(K.up(abs(X.c)+X.r),axis=1)*(1+K.gamma(X.c.shape[1]))))))
        defect=normup(D);yn=normup(Y);print('rank gate',n,defect,yn,flush=True)
        if defect<1:
            lower=F(1)-F(defect);lower/=F(yn)
            return dict(rank_lower=n,numerical_rank=r,rows=rows.tolist(),columns=cols.tolist(),defect_upper=defect,inverse_norm_upper=yn,infinity_lower_exact=str(lower),infinity_lower=float(lower)),B,Y,D
    raise ValueError('no certified minor')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--samples',type=int,default=512);ap.add_argument('--batch',type=int,default=-1);ap.add_argument('--assemble',action='store_true');a=ap.parse_args()
    j=(json.loads((HERE/'KKV_REPLAY.json').read_text())['blocks'][0] if (HERE/'KKV_REPLAY.json').exists() else json.loads((HERE/'KKV82_CERTIFICATE.json').read_text()));s=tuple(map(int,j['source']));t=tuple(map(int,j['target']));active=tuple(j['active_nodes']);spect=tuple(v for v in range(16) if v not in active);G=list(group());H=[(g,sg,inv) for a,g,sg,inv in G if a==0];stab=[g for _,g,_,inv in G if image(s,inv)==s]
    support={x for op in E+K_WORDS for x in outputs(t,op)}
    preimages=support & {image(s,inv) for _,g,sg,inv in G}
    assert {image(s,inv) for g,sg,inv in H}==preimages
    assert len(preimages)==24 and len(stab)==2 and len(H)==24
    # Exact character dimensions, and check local recoupling orthogonality by interval inclusion.
    assert sum(trace(s,g) for g in stab)//len(stab)==528
    assert sum(sg*trace(t,g) for g,sg,_ in H)//24==2864
    U=K.B(np.asarray(j['center']),np.asarray(j['radius']));assert all(len(C.basis(0,loc(s,v)))==1 for v in active);assert all(len(C.basis(0,loc(s,v)))==2 for v in spect)
    # deterministic sample of output rows, use all 1024 source columns
    rng=np.random.default_rng(20261215);allrows=np.sort(rng.choice(65536,a.samples,replace=False));rows=allrows if a.batch<0 else allrows[a.batch*256:(a.batch+1)*256];rbits=((rows[:,None]>>np.arange(15,-1,-1))&1);cols=np.arange(1024);cbits=((cols[:,None]>>np.arange(9,-1,-1))&1)
    start=time.monotonic()
    if a.assemble:
        assert a.batch<0
        cs=[];rs=[];rr=[];orth=0
        for bi in range((a.samples+255)//256):
            with np.load(HERE/f'projected_{a.samples}_batch{bi}.npz',allow_pickle=False) as z:
                cs.append(z['center']);rs.append(z['radius']);rr.append(z['rows']);orth+=int(z['orth'])
        assert np.array_equal(np.concatenate(rr),rows)
        A=K.B(np.vstack(cs),np.vstack(rs))
    else:
        M=K.zeros(len(rows),1024);orth=0
        for g,sg,_ in H:
            ms=maps(t,g)
            for m in ms:
                q=m.T@m-K.eye(m.c.shape[1]);assert np.all(abs(q.c)<=q.r);orth+=1
            u=U.reshape(*(2,)*6,1)
            for i,v in enumerate(active):u=axis(ms[v],u,i)
            # active output coefficients evaluated at transported vertices; factors in old vertex order
            u=u.reshape(64);ix=rbits[:,[g[v] for v in active]]@np.array([32,16,8,4,2,1]);Z=K.B(u.c[ix,None],u.r[ix,None]);
            for i,v in enumerate(spect):
                m=ms[v];r=rbits[:,g[v]];c=cbits[:,i];Z=Z.mul(K.B(m.c[r[:,None],c[None,:]],m.r[r[:,None],c[None,:]]))
            M=M+Z.mul(sg*phase(t,g))
        # Sum on source stabilizer. It consists of identity and an involution; U_k^T=U_k.
        S=K.zeros(*M.c.shape)
        for g in stab:
            assert tuple(g[g[v]] for v in range(16))==tuple(range(16));S=S+act(s,g,M.T).T
        A=S.mul(F(1,384))
        if a.batch>=0:
            np.savez_compressed(HERE/f'projected_{a.samples}_batch{a.batch}.npz',center=A.c,radius=A.r,rows=rows,orth=orth)
            print('batch',a.batch,'rows',len(rows),'max radius',A.r.max(),'seconds',time.monotonic()-start,flush=True);return
    print('projected',A.c.shape,'max radius',A.r.max(),'seconds',time.monotonic()-start,flush=True)
    # Independent check of source involution on basis vectors.
    X=K.B(np.eye(1024)[:,:8]);g=stab[-1];Z=act(s,g,act(s,g,X))-X;assert np.all(abs(Z.c)<=Z.r)
    cert,B,Y,D=rankcert(A)
    np.savez_compressed(HERE/'KKV82_INVARIANT_MINOR.npz',center=B.c,radius=B.r,preconditioner=Y.c,defect_center=D.c,defect_radius=D.r,output_rows=rows[np.array(cert['rows'])],source_columns=np.array(cert['columns']))
    out={'scope':__doc__,'source_orbit':669,'source':j['source'],'target':j['target'],'root_stabilizer_size':24,'source_stabilizer_size':2,'source_stabilizer_dimension':528,'target_signed_invariant_dimension':2864,'root0_preimages_covered':24,'local_orthogonality_checks':orth,'unique_root_action_vertex_pairs':384,'source_involution_checks':8,'sampled_output_rows':len(rows),'all_source_columns':1024,'max_radius':float(A.r.max()),'normalization':'root0 component of A P_G i_s = (1/384) sum_{h in H} sign(h) U_h B sum_{k in G_s} U_k; unweighted H, nonzero V28 sector weight omitted for rank','cert':cert,'source_rank_exact':cert['rank_lower']==528,'full_orbit_rank_proved':False,'joint_compensation_proved':False,'full_kernel_proved':False,'physical_HDA_proved':False,'elapsed_seconds':time.monotonic()-start}
    (HERE/'KKV82_INVARIANT_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='cert'}));print({k:v for k,v in cert.items() if k not in ('rows','columns')})
if __name__=='__main__':main()
