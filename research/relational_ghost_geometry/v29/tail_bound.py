#!/usr/bin/env python3
"""Necessary norm bounds for exact second-step solutions from complete finite-output preimages."""
import sys,math,json,hashlib
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'bqg_v28'));import second_joint as S
z=np.load(HERE/'finite_output_test.npz');A=z['C'].conj().T;y=z['y'];dims={}
for p in HERE.glob('adj_*.json'):
    with np.load(p.with_suffix('.npz')) as f:
        for i,s in enumerate(f['keys']):dims[tuple(map(int,s))]=f[f'b{i}'].shape[0]
labels=[s for s in sorted(dims) for _ in range(dims[s])];assert len(labels)==A.shape[1]
known={S.canonical(s) for s in S.M.O}|{tuple(d['spins2']) for d in json.loads((S.HERE/'expanded_results.json').read_text())['rows']}
def ls(M,v):
    U,sv,Vh=np.linalg.svd(M,full_matrices=False);keep=sv>1e-11;U=U[:,keep];return U,sv[keep],Vh[keep],int(sum(keep))
def bound(name,mask):
    mask=np.asarray(mask,bool);L=A[:,mask];T=A[:,~mask];U,_,_,r=ls(L,y);b=y-U@(U.conj().T@y);D=T-U@(U.conj().T@T);u,s,vh,k=ls(D,b)
    if k:
        t=vh.conj().T@((u.conj().T@b)/s)
        # Dual witness maximizing the tail norm lower bound: D^dagger w = minimum-norm tail.
        w=u@((u.conj().T@b)/(s*s));overlap=float(abs(np.vdot(w,y)));leak=float(np.linalg.norm(L.conj().T@w));taildual=float(np.linalg.norm(T.conj().T@w));bound=overlap/taildual if taildual>1e-12 else 0.
    else:t=np.zeros(T.shape[1],complex);w=np.zeros(len(y),complex);overlap=leak=taildual=bound=0.
    return dict(name=name,inside_columns=int(sum(mask)),outside_columns=int(sum(~mask)),inside_rank=r,projected_rank=k,uncompensated_with_inside=float(np.linalg.norm(b)),minimum_tail_norm=float(np.linalg.norm(t)),dual_bound=bound,dual_inside_defect=leak,dual_tail_norm=taildual,dual_overlap=overlap,tail_fit_residual=float(np.linalg.norm(D@t-b)))
rows=[bound('entire V28 selected carrier',[s in known for s in labels])]+[bound(f'max doubled spin <= {k}',[max(s)<=k for s in labels]) for k in range(1,6)]
x,_,rank,sv=np.linalg.lstsq(A,y,rcond=1e-12);ans=dict(scope='Necessary numerical norm bounds for any invariant exact second-step solution on unbounded spin carrier, based on complete finite-output inverse support. Conditional on operator covariance and numerical amplitudes; not interval certified.',total_minimum_norm=float(np.linalg.norm(x)),restricted_residual=float(np.linalg.norm(A@x-y)),rows=rows,source_sha256=hashlib.sha256((HERE/'finite_output_test.npz').read_bytes()).hexdigest())
(HERE/'tail_results.json').write_text(json.dumps(ans,indent=2)+'\n');print(json.dumps(ans,indent=2))
