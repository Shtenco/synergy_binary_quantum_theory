#!/usr/bin/env python3
"""Two permutation-closed higher-spin orbits, open-output Euclidean constraints.
Requires V6 mixed_spin.py, pw_core.py, mixed_gram.npy and node*_amplitudes.npz.
Not a complete higher-spin cutoff or physical Lorentzian test.
"""
import concurrent.futures as cf,itertools as it,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
V6=HERE.parent/'bqg_v6'
if not V6.exists(): V6=HERE.parent/'v6'
sys.path.insert(0,str(V6))
import mixed_spin as M
PW=M.PW

def candidate_sectors():
    old,N=M.sectors();new=[];off=N
    A=[tuple(3 if i==e else 1 for i in range(10)) for e in range(10)]
    B=[]
    for half in it.combinations(range(10),4):
        for e in set(range(10))-set(half):
            s=tuple(2 if i==e else 1 if i in half else 0 for i in range(10))
            if all(M.local_labels(s,v) for v in PW.VERT):B.append(s)
    assert len(A)==10 and len(B)==30
    for name,ss in [('A_single_j3half',A),('B_cycle_with_j1_diagonal',sorted(B))]:
        for s in ss:
            labels=[M.local_labels(s,v) for v in PW.VERT];assert all(labels)
            dim=math.prod(map(len,labels));new.append((s,labels,off,dim,name));off+=dim
    assert off==250
    return old,new,off

def job(node):
    old,new,N=candidate_sectors();n0=140;t=time.monotonic()
    with np.load(V6/f'node{node}_amplitudes.npz') as d:
        old_blocks={tuple(k):d[f'b{i}'] for i,k in enumerate(d['keys'])};G0=d['gram']
    blocks={};steps=0;parity_error=0.
    for index,(s,l,offset,dim,name) in enumerate(new):
        out,c=M.calc(s,node,cutoff=5);steps+=c
        for key,a in out.items():
            if (sum(s)-sum(key))%2!=1:parity_error=max(parity_error,float(np.linalg.norm(a)))
            if key not in blocks:blocks[key]=np.zeros((a.shape[0],N-n0),complex)
            blocks[key][:,offset-n0:offset-n0+dim]+=a
        if (index+1)%10==0:print(f'node={node} new_sectors={index+1}/40 elapsed={time.monotonic()-t:.1f}',flush=True)
    B=np.zeros((n0,N-n0),complex);D=np.zeros((N-n0,N-n0),complex)
    for k,a in blocks.items():
        D+=a.conj().T@a
        if k in old_blocks:B+=old_blocks[k].conj().T@a
    G=np.block([[G0,B],[B.conj().T,D]])
    keys=sorted(blocks);np.savez_compressed(HERE/f'node{node}_new_amplitudes.npz',keys=np.array(keys),**{f'b{i}':blocks[k] for i,k in enumerate(keys)})
    row=dict(node=node,new_blocks=len(blocks),shared_output_blocks=len(set(blocks)&set(old_blocks)),nonzero_primitive_paths=steps,parity_violation_norm=parity_error,seconds=time.monotonic()-t)
    print('DONE',json.dumps(row),flush=True);return G,row

def schur(G,keep):
    keep=np.array(keep,int);keep_set=set(keep);rest=np.array([i for i in range(len(G)) if i not in keep_set],int)
    A=G[np.ix_(keep,keep)];B=G[np.ix_(keep,rest)];D=G[np.ix_(rest,rest)]
    e,U=np.linalg.eigh(D);pos=e>1e-9;Dplus=(U[:,pos]/e[pos])@U[:,pos].conj().T
    S=A-B@Dplus@B.conj().T;S=(S+S.conj().T)/2
    se,sv=np.linalg.eigh(S);x=sv[:,0];y=-Dplus@B.conj().T@x
    u=np.zeros(len(G),complex);u[keep]=x;u[rest]=y
    return dict(spectrum=se.tolist(),complement_nullity=int(sum(~pos)),range_error=float(np.linalg.norm(B@U[:,~pos])),complement_positive_min=float(e[pos][0]),reconstruction_identity_error=float(abs(np.vdot(u,G@u).real-se[0])),optimal_extension_norm2=float(np.vdot(y,y).real),normalized_trial_residual=float(np.vdot(u,G@u).real/np.vdot(u,u).real))

def main():
    old,new,N=candidate_sectors();print('dimensions',N,flush=True)
    with cf.ProcessPoolExecutor(max_workers=5) as p:rows=list(p.map(job,range(5)))
    G=sum(r[0] for r in rows);G=(G+G.conj().T)/2;np.save(HERE/'extended_gram.npy',G)
    G0=np.load(V6/'mixed_gram.npy');err=float(np.max(abs(G[:140,:140]-G0)));assert err<1e-10
    e,U=np.linalg.eigh(G);tol=1e-9;assert min(e)>-tol
    p=np.concatenate([np.full(n,sum(s)%2) for s,l,o,n in old]+[np.full(n,sum(s)%2) for s,l,o,n,name in new]);even=np.flatnonzero(p==0);odd=np.flatnonzero(p==1)
    pe=float(np.max(abs(G[np.ix_(even,odd)])));assert pe<1e-10
    idx=np.arange(108,140);prev=schur(G0,idx);a=schur(G[:220,:220],idx);bidx=np.r_[0:140,220:250];b=schur(G[np.ix_(bidx,bidx)],idx);s=schur(G,idx)
    assert s['spectrum'][0]<=min(a['spectrum'][0],b['spectrum'][0])+1e-9
    assert max(z['range_error'] for z in [prev,a,b,s])<1e-8
    assert max(z['reconstruction_identity_error'] for z in [prev,a,b,s])<1e-8
    result=dict(scope='Two full permutation orbits beyond V6; Euclidean local transcription, unpruned open output. No full higher-spin cutoff, Lorentzian or physical kernel.',dimensions=dict(old=140,orbit_A=80,orbit_B=30,total=N,even=len(even),odd=len(odd)),sectors=[dict(spins2=sp,offset=o,dimension=n,orbit=name) for sp,l,o,n,name in new],node_rows=[r[1] for r in rows],old_gram_max_error=err,eigenvalues=e.tolist(),rank=int(sum(e>tol)),nullity=int(sum(e<=tol)),positive_minimum=float(e[e>tol][0]),vacuum_residual_norm2=float(G[0,0].real),kernel_max_old_geometric_projection=float(np.linalg.norm(U[idx,:int(sum(e<=tol))],2)**2),max_eigenpair_residual=float(np.linalg.norm(G@U-U*e,2)),max_parity_cross_gram=pe,old_new_cross_norm=float(np.linalg.norm(G[:140,140:],2)),original_geometric_cross_norm=float(np.linalg.norm(G[108:140,140:],2)),schur_V6=prev,schur_orbit_A=a,schur_orbit_B=b,schur_combined=s)
    (HERE/'higher_spin_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k not in ('eigenvalues','sectors','node_rows')},indent=2),flush=True)
if __name__=='__main__':main()
