#!/usr/bin/env python3
"""Adaptive open-output Euclidean K5 screening, using archived V6/V7 maps.
No new Hamiltonian; no inference of a full physical kernel. Requires V6/V7
source and generated node*.npz / extended_gram.npy. Double spin labels.
"""
import itertools as it, math, json, sys, time, concurrent.futures as cf
from collections import defaultdict
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
V6=HERE.parent/'bqg_v6'; V7=HERE.parent/'bqg_v7'
if not V6.exists(): V6=HERE.parent/'v6'; V7=HERE.parent/'v7'
sys.path.insert(0,str(V6));sys.path.insert(0,str(V7))
import mixed_spin as M
import higher_spin as H
PW=M.PW
GEO=np.arange(108,140)

def roots(A):
    e,U=np.linalg.eigh(A); assert min(e)>0
    return (U/np.sqrt(e))@U.conj().T

def diagnostic(G):
    n=len(G);rest=np.array([i for i in range(n) if i not in set(GEO)])
    A=G[np.ix_(GEO,GEO)];B=G[np.ix_(GEO,rest)];D=G[np.ix_(rest,rest)]
    e,U=np.linalg.eigh(D); pos=e>1e-9;Dplus=(U[:,pos]/e[pos])@U[:,pos].conj().T
    K=Dplus@B.conj().T; C=B@K; S=A-C;R=roots(A)
    eta=np.linalg.eigvalsh(R@C@R);se=np.linalg.eigvalsh(S)
    assert min(eta)>-1e-10 and max(eta)<=1+1e-10
    X=np.zeros((n,32),complex);X[GEO]=np.eye(32);X[rest]=-K
    assert np.max(abs(X.conj().T@G@X-S))<1e-9
    ret=dict(dimension=n,eta_min=float(eta[0]),eta_max=float(eta[-1]),eta_mean=float(eta.mean()),eta_eigenvalues=eta.tolist(),min_principal_angle_deg=float(np.degrees(np.arccos(np.sqrt(np.clip(eta[-1],0,1))))),schur_min=float(se[0]),extension_norm_operator=float(np.linalg.norm(K,2)),extension_norm_frobenius=float(np.linalg.norm(K)),geometric_weight_lower_bound=float(1/(1+np.linalg.norm(K,2)**2)),range_defect=float(np.linalg.norm(B@U[:,~pos])),complement_min_positive=float(e[pos][0]),schur_residual_identity=float(np.max(abs(X.conj().T@G@X-S))))
    return ret,X@R,R@S@R

def read_blocks(node):
    with np.load(V6/f'node{node}_amplitudes.npz') as d:
        old={tuple(k):d[f'b{i}'] for i,k in enumerate(d['keys'])}
    with np.load(V7/f'node{node}_new_amplitudes.npz') as d:
        new={tuple(k):d[f'b{i}'] for i,k in enumerate(d['keys'])}
    out={}
    for k in old.keys()|new.keys():
        a=old.get(k);b=new.get(k);nr=(a if a is not None else b).shape[0]
        out[k]=np.hstack((a if a is not None else np.zeros((nr,140),complex),b if b is not None else np.zeros((nr,110),complex)))
    return out

def inverse_support(q,node,max_spin2=3):
    # Necessary support from triangle and doubled spur; no amplitude assumed.
    for a,b,c in it.permutations(PW.NEIG[node],3):
        if a>b:continue
        tri=[PW.EIDX[tuple(sorted(e))] for e in [(node,a),(a,b),(b,node)]]
        sp=PW.EIDX[tuple(sorted((node,c)))]
        for shifts in it.product((-1,1),repeat=3):
            for k in (-2,0,2):
                s=list(q)
                for i,d in zip(tri,shifts):s[i]+=d
                s[sp]+=k
                if min(s)>=0 and max(s)<=max_spin2 and all(M.local_labels(tuple(s),v) for v in PW.VERT):yield tuple(map(int,s))

def rank_candidates(X):
    old,new,n=H.candidate_sectors(); known={s for s,*_ in old+new};weights=defaultdict(float); hits=defaultdict(int)
    for v in PW.VERT:
        bs=read_blocks(v)
        for q,a in bs.items():
            w=float(np.linalg.norm(a@X)**2)
            if w<1e-20:continue # ranking proxy only; actual map never pruned
            for s in set(inverse_support(q,v))-known:
                weights[s]+=w;hits[s]+=1
    rows=[]
    for s,w in weights.items():
        dim=math.prod(len(M.local_labels(s,v)) for v in PW.VERT)
        rows.append(dict(spins2=s,dim=dim,overlap_proxy=w,proxy_per_dimension=w/dim,matched_output_blocks=hits[s]))
    rows.sort(key=lambda x:(-x['proxy_per_dimension'],x['spins2']))
    return rows

def run_node(args):
    v,ss=args; old=read_blocks(v);N=sum(d for s,d in ss);bs={};off=0;steps=0;t=time.monotonic()
    for s,d in ss:
        z,c=M.calc(tuple(s),v,cutoff=max(s)+2);steps+=c
        for q,a in z.items():
            assert (sum(q)-sum(s))%2==1
            if q not in bs:bs[q]=np.zeros((a.shape[0],N),complex)
            bs[q][:,off:off+d]+=a
        off+=d
    B=np.zeros((250,N),complex);D=np.zeros((N,N),complex)
    for q,a in bs.items():
        D+=a.conj().T@a
        if q in old:B+=old[q].conj().T@a
    keys=sorted(bs);np.savez_compressed(HERE/f'node{v}_adaptive_amplitudes.npz',keys=np.array(keys),**{f'b{i}':bs[k] for i,k in enumerate(keys)})
    info=dict(node=v,paths=steps,output_blocks=len(bs),shared_blocks=len(set(old)&set(bs)),seconds=time.monotonic()-t)
    print(json.dumps(info),flush=True)
    return B,D,info

def main():
    G=np.load(V7/'extended_gram.npy');base,X,_=diagnostic(G);old=diagnostic(G[:140,:140])[0]
    print('BASE',json.dumps({k:v for k,v in base.items() if k!='eta_eigenvalues'}),flush=True)
    rows=rank_candidates(X);print('RANK',len(rows),json.dumps(rows[:12]),flush=True)
    # deterministic, cost-aware support proxy: take six best. No assumption of permutation covariance.
    sel=rows[:6];ss=[(r['spins2'],r['dim']) for r in sel]
    (HERE/'candidate_ranking.json').write_text(json.dumps(dict(scope='Necessary support proxy, not actual amplitude ranking',candidates=rows,selected=sel),indent=2)+'\n')
    with cf.ProcessPoolExecutor(max_workers=4) as pool:res=list(pool.map(run_node,[(v,ss) for v in PW.VERT]))
    B=sum(r[0] for r in res);D=sum(r[1] for r in res);T=np.block([[G,B],[B.conj().T,D]]);T=(T+T.conj().T)/2
    np.save(HERE/'adaptive_gram.npy',T)
    ext,_,_=diagnostic(T); ev=np.linalg.eigvalsh(T); assert min(ev)>-1e-9;assert ext['eta_max']+1e-12>=base['eta_max']
    # True amplitude score for each sector using precomputed whitened residual X.
    BX=B.conj().T@X; off=0
    for r in sel:
        d=r['dim'];r['actual_residual_gradient_frobenius2']=float(np.linalg.norm(BX[off:off+d])**2);r['actual_residual_gradient_per_dimension']=r['actual_residual_gradient_frobenius2']/d
        idx=np.r_[0:250,250+off:250+off+d];r['eta_max_if_alone']=diagnostic(T[np.ix_(idx,idx)])[0]['eta_max'];off+=d
    result=dict(scope='Adaptive selected sectors, open-output fixed K5 Euclidean local primitive transcription; not complete spin cutoff, no full physical kernel',V6=old,V7=base,V9=ext,number_ranked_candidates=len(rows),selected=sel,node_rows=[r[2] for r in res],eigenvalues=ev.tolist(),numerical_nullity=int(sum(ev<1e-9)),positive_min=float(ev[ev>1e-9][0]),old_matrix_error=float(np.max(abs(T[:250,:250]-G))),max_imag=float(np.max(abs(T.imag))))
    (HERE/'adaptive_results.json').write_text(json.dumps(result,indent=2)+'\n'); print('RESULT',json.dumps({k:v for k,v in result.items() if k!='eigenvalues'}),flush=True)
if __name__=='__main__':main()
