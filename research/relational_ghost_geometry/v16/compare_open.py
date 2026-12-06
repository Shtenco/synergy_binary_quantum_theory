#!/usr/bin/env python3
"""Matched open E/K and selected KKV return amplitude, original vs symmetric.
Run from sibling bqg_v15, bqg_v14, bqg_v6 folders. No intermediate wall reached.
Not a complete open KKV column or physical kernel test.
"""
import sys, time, json, argparse, math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'bqg_v15'))
import safe_kkv as A
from volume_extension_audit import symapply
P=A.P; F=A.F

def gauss_leak(z):
    err=0.
    for t,a in z.items():
        b=F.localbasis(A.V,P.local_spins(t,A.V),'G')
        d=A.B(A.V,t,'free').shape[1];x=a.reshape(d,-1)
        err+=float(np.linalg.norm(x-b@(b.conj().T@x))**2)
    return math.sqrt(err)

def main():
    p=argparse.ArgumentParser();p.add_argument('--kind',choices=['original','symmetric'],required=True);p.add_argument('--edge',type=int,default=4);p.add_argument('--term',action='store_true');p.add_argument('--wall2',type=int,default=7);a=p.parse_args();A.WALL=a.wall2
    if a.kind=='symmetric':P.apply_volume_tensor_oriented=symapply
    m=A.modes();s=(1,)*10;x=A.seed(s,'walsh');X=A.trlift(x);start=time.monotonic()
    r={'scope':'Open E and K and C(V)/C(K) seed maps, selected exact return amplitude if completed, not full KKV or physical kernel. Same frozen coefficient conventions.','volume':a.kind,'input':'all-jhalf, uniform local Walsh (1,i)/sqrt(2) on five nodes','wall2':a.wall2,'source':0,'legs':[]}
    def save():
        (HERE/(a.kind+'_results.json')).write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2),flush=True)
    E=A.E(x,m);K=A.K(x,m);r.update(E_norm=A.norm(E),K_norm=A.norm(K),E_blocks=len(E),K_blocks=len(K),E_gauss_leak=gauss_leak(E),K_gauss_leak=gauss_leak(K));assert max(r['E_gauss_leak'],r['K_gauss_leak'])<1e-10
    save()
    def store(name,z):
        ks=sorted(z);np.savez_compressed(HERE/(a.kind+'_'+name+'.npz'),keys=np.array(ks),**{f'b{i}':z[k] for i,k in enumerate(ks)})
    store('E',E);store('K',K)
    CV={}; CK={}
    for c in range(1,5):
        CV[c]=A.apply(lambda s:A.cv(s,m,c),X);ie=A.identity(X,m,c);assert ie<1e-10
        r['legs'].append({'edge':c,'CV_norm':A.norm(CV[c]),'hh_identity_error':ie,'CV_blocks':len(CV[c])});store(f'CV{c}',CV[c])
    save()
    for c in ([2,4] if a.term else [a.edge]):
        CK[c]=A.CK(X,m,c,K0=A.trlift(K));r['legs'][c-1].update(CK_norm=A.norm(CK[c]),CK_blocks=len(CK[c]));store(f'CK{c}',CK[c]);save()
    if a.term:
        y=A.CK(CV[4],m,3,set(CK[2]));z=-A.inner(CK[2],y);r['selected_term']={'edges':[2,3,4],'orientation_sign':1,'raw_return_re':float(z.real),'raw_return_im':float(z.imag),'middle_projected_output_norm':A.norm(y),'scope':'One exact scalar return, not full open output. Target restriction only on final middle output, no intermediate spin pruning.'};save()
    r['seconds']=time.monotonic()-start;save()
if __name__=='__main__':main()
