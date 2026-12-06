#!/usr/bin/env python3
"""Independent Wilson triple high-spin support audit, not an HDA derivation.
Uses original Peter-Weyl hit conventions; no H or B is used to construct candidates.
Only highest total doubled-spin output of nine fundamental hits is considered.
"""
import itertools as it, functools as ft, json, math, hashlib, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'bqg_v6'))
import pw_core as P
from mixed_spin import projected

def kron(xs):
    a=np.ones(1,complex)
    for x in xs:a=np.kron(a,x)
    return a

@ft.lru_cache(None)
def local(v,spins,ops):
    return projected(v,(0,)*4,ops).ravel()

def wilson_top(words):
    # Each cyclic word consists of vertices, with closing edge implicit.
    # All hits must increase doubled spin by 1 to reach sum(2j)=9.
    s=[0]*10; edges=[]; visit=[]; amp=1.
    for w in words:
        start=len(visit); visit.extend(w)
        for r,x in enumerate(w):
            y=w[(r+1)%len(w)];k=P.EIDX[tuple(sorted((x,y)))];si=s[k];so=si+1;s[k]=so
            amp*=math.sqrt((si+1)/(so+1)) if x<y else math.sqrt((so+1)/(si+1))
            edges.append((x,y,si,so,start+r,start+(r+1)%len(w)))
    s=tuple(s);vals=[]
    for v in P.VERT:
        q=P.local_spins(s,v);inds=[i for i,x in enumerate(visit) if x==v]
        z=np.zeros(len(P.allowed_k2_t(*q)),complex)
        for bits in it.product(range(2),repeat=len(inds)):
            idx=dict(zip(inds,bits));ops=[]
            for x,y,si,so,i,j in edges:
                if v not in (x,y):continue
                # Only the auxiliary index at this endpoint affects its hit matrix.
                ops.append(('H',x,y,si,so,idx.get(i,0),idx.get(j,0)))
            z+=local(v,q,tuple(ops))
        vals.append(z)
    return s,amp*kron(vals)

def orient(t,v,rev):
    w=tuple(t);k=w.index(v);w=w[k:]+w[:k];return w if not rev else (w[0],)+w[:0:-1]

def joined_words(ts):
    # independent all pairs joined at any common vertex, and all successive joins
    # of the three loops. Keep orientation choices; trace identity may give dependencies.
    out={tuple(ts)}
    for a,b in it.combinations(range(3),2):
        c=3-a-b
        for v in set(ts[a])&set(ts[b]):
            for r in (False,True):
                w=orient(ts[a],v,False)+orient(ts[b],v,r)
                out.add((w,ts[c]))
                for j,x in enumerate(w):
                    if x not in ts[c]:continue
                    for rc in (False,True):
                        out.add((w[:j]+orient(ts[c],x,rc)+w[j:],))
    return sorted(out)

def span(vectors,dim):
    W=np.stack(vectors,axis=1) if vectors else np.zeros((dim,0));u,s,_=np.linalg.svd(W,full_matrices=False);return u[:,s>1e-11],s

def run():
    file=ROOT/'bqg_v32/vacuum_hda_maps.npz';z=np.load(file);C=z['commutators'];dims=z['dims'];keys=z['keys'];p=0
    tris=list(it.combinations(range(5),3));decomp={}
    for ts in it.combinations_with_replacement(tris,3):
        q=[0]*10
        for t in ts:
            for e in it.combinations(t,2):q[P.EIDX[e]]+=1
        decomp.setdefault(tuple(q),[]).append(ts)
    total=0.;covered=0.;fit1=0.;fit2=0.;res1=[];res2=[];records=[];ranks={};maxrev=0.;maxtrace=0.
    C1=np.zeros_like(C);C2=np.zeros_like(C)
    for q,d in zip(keys,dims):
        q=tuple(map(int,q));d=int(d);A=C[p:p+d];w=float(np.linalg.norm(A)**2);total+=w
        # No magnitude-dependent selection within target grade; include every matching output block.
        if sum(q)!=9 or max(q)!=2 or q not in decomp:p+=d;continue
        covered+=w;v1=[];v2=[];candidates=0
        for ts in decomp[q]:
            s,x=wilson_top(ts);assert s==q;v1.append(x);v2.append(x)
            _,xr=wilson_top(tuple(tuple(reversed(t)) for t in ts));maxrev=max(maxrev,float(np.linalg.norm(x-xr)))
            for words in joined_words(ts):
                s,y=wilson_top(words);assert s==q;v2.append(y);candidates+=1
            # Verify SU2 character identity Tr(A)Tr(B)=Tr(AB)+Tr(AB^-1), with spectator loop.
            for a,b in it.combinations(range(3),2):
                c=3-a-b
                for v in set(ts[a])&set(ts[b]):
                    t=orient(ts[a],v,False);u=orient(ts[b],v,False);ur=orient(ts[b],v,True)
                    _,f=wilson_top((t+u,ts[c]));_,g=wilson_top((t+ur,ts[c]));maxtrace=max(maxtrace,float(np.linalg.norm(x-f-g)))
        U,s1=span(v1,d);V,s2=span(v2,d);B=U@(U.conj().T@A);D=V@(V.conj().T@A);C1[p:p+d]=B;C2[p:p+d]=D
        fit1+=float(np.linalg.norm(B)**2);fit2+=float(np.linalg.norm(D)**2)
        r=(d,U.shape[1],V.shape[1]);ranks[str(r)]=ranks.get(str(r),0)+1
        records.append(dict(spins2=q,dim=d,decompositions=len(decomp[q]),joined_candidates=candidates,rank_product=U.shape[1],rank_joined=V.shape[1],source_weight=w,product_weight=float(np.linalg.norm(B)**2),joined_weight=float(np.linalg.norm(D)**2)))
        p+=d
    assert p==len(C);assert maxrev<1e-10 and maxtrace<1e-10,(maxrev,maxtrace)
    out=dict(scope='Independent Wilson trace products and concatenated loop words, projected onto highest nine-hit spin signature; kinematic span test only. Per-block independent coefficients give optimistic coverage, no fixed deformation operator or HDA established.',source_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),source_norm_squared=total,target_blocks=len(records),covered_weight=covered,product_fraction=fit1/total,joined_fraction=fit2/total,rank_histogram=ranks,reverse_trace_error=maxrev,mandelstam_error=maxtrace,per_pair_product_fraction=(np.linalg.norm(C1,axis=0)**2/np.linalg.norm(C,axis=0)**2).tolist(),per_pair_joined_fraction=(np.linalg.norm(C2,axis=0)**2/np.linalg.norm(C,axis=0)**2).tolist(),product_residual_singular=np.linalg.svd(C-C1,compute_uv=False).tolist(),joined_residual_singular=np.linalg.svd(C-C2,compute_uv=False).tolist(),records=records)
    (HERE/'multiloop_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='records'},indent=2))
if __name__=='__main__':run()
