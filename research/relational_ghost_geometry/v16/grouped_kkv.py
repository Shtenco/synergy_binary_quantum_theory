#!/usr/bin/env python3
"""Exact grouped raw and Hermitian KKV actions with open spin outputs.
Full column driver; vacuum fast gate, not a general finished spectrum.
"""
import argparse, itertools as it, json, sys, time, math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;BASE=HERE.parent
sys.path.insert(0,str(BASE/('bqg_v15' if (BASE/'bqg_v15').is_dir() else 'v15')))
import safe_kkv as A
from volume_extension_audit import symapply
P=A.P

def orientation(a,b,c,neighbors):
    omitted=next(i for i,w in enumerate(neighbors) if w not in (a,b,c))
    return (-1)**(omitted+sum(x>y for i,x in enumerate((a,b,c)) for y in (a,b,c)[i+1:]))

def grouped(neighbors,kind):
    for a,b in it.combinations(neighbors,2):
        if kind=='original' and neighbors[-1] in (a,b):continue
        legs=[(orientation(a,b,c,neighbors),c) for c in neighbors if c not in (a,b) and (kind!='original' or c!=neighbors[-1])]
        if legs:yield a,b,legs

def run(kind,seed,wall):
    if kind=='symmetric':P.apply_volume_tensor_oriented=symapply
    A.WALL=wall;m=A.modes();neigh=P.NEIG[A.V];start=time.monotonic()
    x={(0,)*10:np.ones((1,1),complex)} if seed=='vacuum' else A.seed((1,)*10,'walsh');X=A.trlift(x)
    E=A.E(x,m);K=A.K(x,m);CV={};CK={}
    for c in neigh:
        if kind=='original' and c==neigh[-1]:continue
        CV[c]=A.apply(lambda s:A.cv(s,m,c),X);CK[c]=A.CK(X,m,c,K0=A.trlift(K))
    diag={'scope':'All-output grouped KKV action; analytic omitted-leg identity in original. Vacuum fast gate only if all initial legs vanish analytically; otherwise numeric legs only.','volume':kind,'seed':seed,'wall2':wall,'E_norm':A.norm(E),'K_norm':A.norm(K),'CK_norms':{str(c):A.norm(z) for c,z in CK.items()},'CV_norms':{str(c):A.norm(z) for c,z in CV.items()},'pairs':[]}
    def save():
        (HERE/f'{kind}_{seed}_grouped.json').write_text(json.dumps(diag,indent=2)+'\n');print(json.dumps(diag,indent=2),flush=True)
    save()
    # For the all-zero vacuum C(V) is exactly zero: one hit creates at most one nonzero face.
    # CK may not vanish; evaluate it rather than assume. A zero CK numerical result is not a proof.
    if seed=='vacuum':return
    def comm(a,b,Z):return A.lin(A.CK(A.CK(Z,m,b),m,a),A.CK(A.CK(Z,m,a),m,b),-1)
    def D(legs,Z):
        d={}
        for sg,c in legs:d=A.lin(d,A.apply(lambda s:A.cv(s,m,c),Z),sg)
        return d
    raw={}; adj={}
    for a,b,legs in grouped(neigh,kind):
        d=D(legs,X);left=comm(a,b,d);right=D(legs,A.lin(A.CK(CK[b],m,a),A.CK(CK[a],m,b),-1))
        raw=A.lin(raw,left);adj=A.lin(adj,right,-1)
        diag['pairs'].append({'a':a,'b':b,'D':legs,'raw_norm':A.norm(left),'adjoint_norm':A.norm(right),'seconds':time.monotonic()-start});save()
    L=A.untrace(raw);Ld=A.untrace(adj);S={k:-.5j*v for k,v in A.lin(L,Ld,-1).items()};H=A.lin({k:-2/3*v for k,v in E.items()},S,-32/9)
    diag.update(L_norm=A.norm(L),Ldag_norm=A.norm(Ld),S_norm=A.norm(S),H_norm=A.norm(H),H_blocks=len(H),seconds=time.monotonic()-start,scope='Completed open column for declared seed, local transcription, not full physical kernel')
    for name,z in [('L',L),('Ld',Ld),('S',S),('H',H)]:
        ks=sorted(z);np.savez_compressed(HERE/f'{kind}_{seed}_{name}.npz',keys=np.array(ks),**{f'b{i}':z[k] for i,k in enumerate(ks)})
    save()
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--kind',choices=['original','symmetric'],required=True);p.add_argument('--seed',choices=['vacuum','walsh'],default='vacuum');p.add_argument('--wall2',type=int,default=7);a=p.parse_args();run(a.kind,a.seed,a.wall2)
