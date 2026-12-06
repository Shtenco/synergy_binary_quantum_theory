#!/usr/bin/env python3
"""V21: independent finite relabeling audit of measured V20 returns.
No assertion that a graph automorphism is a continuum diffeomorphism.
Inputs are actual archived E and F/R Gram matrices, not recomputed amplitudes.
"""
import itertools as it, json, hashlib, argparse
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent

def parity(p): return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])

def kron(xs):
    a=np.ones((1,1))
    for b in xs:a=np.kron(a,b)
    return a

def local_basis():
    sing=np.array([[0,1],[-1,0]])/np.sqrt(2)
    t0=np.array([[0,1],[1,0]])/np.sqrt(2)
    pp=np.diag([1.,0]);mm=np.diag([0.,1])
    return np.column_stack([np.kron(sing.ravel(),sing.ravel()),(np.kron(pp.ravel(),mm.ravel())+np.kron(mm.ravel(),pp.ravel())-np.kron(t0.ravel(),t0.ravel()))/np.sqrt(3)])

def recouplings():
    B=local_basis();out={};leak=0.
    for p in it.permutations(range(4)):
        T=np.stack([a.reshape((2,)*4).transpose(p).ravel() for a in B.T],axis=1)
        out[p]=B.T@T;leak=max(leak,float(np.linalg.norm(T-B@out[p])))
    assert leak<1e-12
    return out,leak

def k5_rep(g,recs):
    V=range(5);N=[tuple(w for w in V if w!=v) for v in V];ig=np.argsort(g)
    dims=[2]*5;P=np.eye(32).reshape(dims+[32]).transpose(tuple(ig)+(5,)).reshape(32,32)
    loc=[None]*5;sign=[None]*5
    for v in V:
        p=tuple(N[v].index(int(ig[w])) for w in N[g[v]])
        loc[g[v]]=recs[p];sign[v]=parity(p)
    return kron(loc)@P,np.array(sign)

def q4():
    V=list(range(16));edges=sorted({tuple(sorted((x,x^(1<<i)))) for x in V for i in range(4)})
    EI={e:k for k,e in enumerate(edges)};squares=[]
    for i,j in it.combinations(range(4),2):
        for x in V:
            if x&((1<<i)|(1<<j)):continue
            y=x^(1<<i);z=x^(1<<j);w=y^(1<<j)
            squares.append((x,y,w,z))
    # oriented real incidence for chain complex; edge direction lower->higher.
    d1=np.zeros((16,32),int);d2=np.zeros((32,24),int)
    for k,(x,y) in enumerate(edges):d1[x,k]=-1;d1[y,k]=1
    for k,s in enumerate(squares):
        for x,y in zip(s,s[1:]+s[:1]):d2[EI[tuple(sorted((x,y)))],k]=1 if x<y else -1
    assert not np.any(d1@d2)
    r1=np.linalg.matrix_rank(d1);r2=np.linalg.matrix_rank(d2)
    def move(x,p,b):return b^sum(((x>>i)&1)<<p[i] for i in range(4))
    perms=[tuple(move(x,p,b) for x in V) for p in it.permutations(range(4)) for b in V]
    assert len(set(perms))==384 and all({tuple(sorted((g[x],g[y]))) for x,y in edges}==set(edges) for g in perms)
    T=[np.eye(16,dtype=int)[:,[x^(1<<i) for x in V]] for i in range(4)]
    assert all(np.array_equal(t@u,u@t) for t in T for u in T)
    # Independent graph gradient on scalar functions, not gravitational D.
    f=np.array([(-1)**(x&1) for x in V]);g=f.copy();df=T[0]@f-f;dg=T[0]@g-g;dfg=T[0]@(f*g)-f*g
    assert np.array_equal(dfg,df*g+f*dg+df*dg)
    # Full minimal spin sectors counted via cycle code and tensor Gauss multiplicities.
    # 17 free chords; derive basis cycles from spanning tree.
    parent={0:None};tree=set()
    for x in V[1:]:
        y=x&(x-1);parent[x]=y;tree.add(tuple(sorted((x,y))))
    def pathmask(x):
        r=0
        while x:
            y=parent[x];r^=1<<EI[tuple(sorted((x,y)))];x=y
        return r
    cycles=[(1<<EI[e])^pathmask(e[0])^pathmask(e[1]) for e in edges if e not in tree]
    assert len(cycles)==17
    masks=[0]
    for c in cycles:masks += [m^c for m in masks]
    assert len(set(masks))==2**17
    inc=[sum(1<<k for k,e in enumerate(edges) if v in e) for v in V]
    hist={};dim=0
    for m in masks:
        deg=[(m&a).bit_count() for a in inc];assert all(d%2==0 for d in deg)
        n=deg.count(4);hist[n]=hist.get(n,0)+1;dim+=2**n
    return {'vertices':16,'edges':32,'square_faces':24,'incidence_ranks':[int(r1),int(r2)],'square_boundaries_span_cycle_space':bool(r2==32-r1),'automorphisms_verified':len(perms),'translations_commute':True,'unit_spacing_leibniz_defect_max':int(max(abs(dfg-df*g-f*dg))),'minimal_binary_spin_configurations':len(masks),'minimal_Gauss_dimension':dim,'degree4_histogram':hist,'fixed_all_half_dimension':2**16}

def run(data,symmetric=None,original=None):
    with np.load(data) as z:E=z['E'];J=z['FR']
    n=32;I=np.eye(n);R=E.reshape(25,n,n);pairs=list(it.combinations(range(5),2))
    adj_err=float(np.max(abs(E-E.transpose(1,0,3,2).conj())))
    # Reconstruct E from F/R, including cross-node terms.
    reconstructed=np.array([[(J[2*v,2*w]-J[2*v,2*w+1]-J[2*v+1,2*w]+J[2*v+1,2*w+1])/4 for w in range(5)] for v in range(5)])
    frerr=float(np.max(abs(E-reconstructed)))
    assert max(adj_err,frerr)<1e-10
    G=E.transpose(0,2,1,3).reshape(160,160);gmin=float(np.linalg.eigvalsh(G)[0]);assert gmin>0
    M=sum(E[v,v] for v in range(5));C=np.array([(E[v,w]-E[w,v])/1j for v,w in pairs]);assert np.max(abs(C-C.transpose(0,2,1).conj()))<1e-10
    # Recompute the commutant gap directly from the saved numerical blocks.
    L=np.zeros((1024,1024),complex)
    for r in R:
        K=np.kron(I,r)-np.kron(r.T,I);L+=K.conj().T@K
    lam=np.linalg.eigvalsh(L);gap=float(lam[1]);assert abs(lam[0])<1e-9 and gap>0
    recs,rec_err=recouplings();perms=list(it.permutations(range(5)))
    Us={g:k5_rep(g,recs) for g in perms};unit=max(float(np.linalg.norm(U.T@U-I)) for U,s in Us.values())
    # Check representation law; all transpositions as generators, all group elements.
    gens=[g for g in perms if sum(i!=x for i,x in enumerate(g))==2]
    law=max(float(np.linalg.norm(Us[g][0]@Us[h][0]-Us[tuple(g[x] for x in h)][0])) for g in perms for h in gens)
    assert max(unit,law)<1e-10
    rows=[]
    for g,(U,s) in Us.items():
        # local oriented volume convention may give local parity on E; sign-free Gram diagonal test as well.
        err=max(float(np.linalg.norm(U@E[v,w]@U.T-s[v]*s[w]*E[g[v],g[w]])) for v in range(5) for w in range(5))
        derr=max(float(np.linalg.norm(U@E[v,v]@U.T-E[g[v],g[v]])) for v in range(5))
        preserve=all(g[max(w for w in range(5) if w!=v)]==max(w for w in range(5) if w!=g[v]) for v in range(5))
        rows.append({'permutation':g,'preserves_omitted_leg':preserve,'covariance_error_F':err,'diagonal_error_F':derr,'master_error_F':float(np.linalg.norm(U@M@U.T-M))})
    # Most generous real span of antisymmetric parts of ALL finite graph relabelings.
    # Project each imaginary Hermitian commutator onto this predeclared span.
    B=np.stack([(U-U.T).ravel() for U,s in Us.values()],axis=1)
    Q,sv,_=np.linalg.svd(B,full_matrices=False);rank=int(np.sum(sv>1e-10));Q=Q[:,:rank]
    proj=[]
    for p,c in zip(pairs,C):
        x=c.imag.ravel();y=Q@(Q.T@x);norm=float(np.linalg.norm(c));res=float(np.sqrt(np.linalg.norm(x-y)**2+np.linalg.norm(c.real)**2))
        proj.append({'pair':p,'commutator_F':norm,'relative_residual':res/norm,'fraction_squared_norm_in_relabeling_span':1-(res/norm)**2})
    # Additional independent check of volume alternative, if its archived outputs exist.
    stabilizer={}
    for name,path in [('original',original),('symmetric',symmetric)]:
        if path is None or not Path(path).exists():continue
        with np.load(path) as z:A=sum(z[k].conj().T@z[k] for k in z.files if k.startswith('b'))
        errs=[float(np.linalg.norm(U@A@U.T-A)) for g,(U,s) in Us.items() if g[0]==0]
        stabilizer[name]={'stabilizer_order':len(errs),'covariant_count_1e_9':sum(e<1e-9 for e in errs),'max_error_F':max(errs),'relative_max_error_F':max(errs)/float(np.linalg.norm(A))}
    # Rank-r common-invariance lower bound, conditional on archived gap and exact matrices.
    # Because the list is adjoint closed, sum leakage squared is half the commutator norm sum.
    # A rank-2 subspace cannot be invariant for all 25 returns.
    result={'scope':'Independent graph relabeling (not a continuum D), measured V20 fixed-spin Euclidean matrices; no physical HDA or full KKV.', 'archive_sha256':hashlib.sha256(Path(data).read_bytes()).hexdigest(),'E_adjoint_pair_error':adj_err,'E_reconstruction_from_FR_error':frerr,'joint_E_min':gmin,'commutant_gap':gap,'commutant_numeric_nullity':int(sum(lam<1e-9)),'rank2_leakage_F_squared_lower_bound':gap*2*(1-2/32)/2,'rank16_leakage_F_squared_lower_bound':gap*16*(1-16/32)/2,'local_recoupling_leakage':rec_err,'representation_unitarity_error':unit,'representation_law_error':law,'K5_automorphism_order':len(perms),'K5_covariant_count':sum(r['covariance_error_F']<1e-9 for r in rows),'K5_diag_covariant_count':sum(r['diagonal_error_F']<1e-9 for r in rows),'K5_omitted_leg_preserving_count':sum(r['preserves_omitted_leg'] for r in rows),'K5_max_covariance_error_F':max(r['covariance_error_F'] for r in rows),'K5_max_master_error_F':max(r['master_error_F'] for r in rows),'K5_covariance_on_preserving_max':max(r['covariance_error_F'] for r in rows if r['preserves_omitted_leg']),'K5_relabeling_skew_span_rank':rank,'K5_relabeling_projection':proj,'K5_stabilizer_comparison':stabilizer,'Q4':q4(),'all_permutations':rows}
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--data',type=Path,default=HERE.parent/'bqg_v20'/'return_grams.npz');p.add_argument('--original',type=Path,default=HERE.parent/'bqg_v16'/'original_E_full.npz');p.add_argument('--symmetric',type=Path,default=HERE.parent/'bqg_v16'/'symmetric_E_full.npz');a=p.parse_args();r=run(a.data,a.symmetric,a.original);(HERE/'automorphism_results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items() if k!='all_permutations'},indent=2))
