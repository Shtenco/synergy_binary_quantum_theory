#!/usr/bin/env python3
"""Open E on full minimal odd carrier at node 0; vacuum cancellation necessary test.
Uses symmetric volume and V6 local transcription. No Lorentzian action on odd inputs is inferred.
"""
import sys,json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
for v in (6,15):sys.path.insert(0,str(ROOT/(f'bqg_v{v}' if (ROOT/f'bqg_v{v}').exists() else f'v{v}')))
from mixed_spin import PW,calc,projected,sectors
from volume_extension_audit import symapply

def part(k):
    PW.apply_volume_tensor_oriented=symapply;projected.cache_clear()
    odd=[(s,d) for s,l,o,d in sectors()[0] if sum(s)%2];D=sum(d for s,d in odd);assert D==62
    blocks={};off=0;paths=0;st=time.monotonic();tri=[]
    for i,(s,d) in enumerate(odd):
        if sum(s)==3:tri.extend(range(off,off+d))
        if i%4==k:
            z,n=calc(s,0,3);paths+=n
            for t,a in z.items():
                assert sum(t)%2==0 and a.shape[1]==d
                if t not in blocks:blocks[t]=np.zeros((a.shape[0],D),complex)
                blocks[t][:,off:off+d]+=a
        off+=d
    ks=sorted(blocks);np.savez_compressed(HERE/f'odd_part{k}.npz',keys=np.array(ks),paths=paths,tri=tri,**{f'b{i}':blocks[t] for i,t in enumerate(ks)})
    print(k,len(blocks),paths,time.monotonic()-st,flush=True)

def assemble():
    blocks={};paths=0
    for k in range(4):
        with np.load(HERE/f'odd_part{k}.npz') as z:
            paths+=int(z['paths']);tri=z['tri']
            for i,t in enumerate(z['keys']):
                t=tuple(map(int,t));a=z[f'b{i}'];blocks[t]=blocks.get(t,0)+a
    with np.load(HERE/'vacuum_H_open.npz') as z:b={tuple(map(int,t)):z[f'b{i}'].ravel() for i,t in enumerate(z['keys'])}
    keys=sorted(blocks.keys()|b.keys());E=[];Y=[]
    for t in keys:
        d=blocks[t].shape[0] if t in blocks else len(b[t]);E.append(blocks.get(t,np.zeros((d,62),complex)));Y.append(b.get(t,np.zeros(d,complex)))
    E=np.concatenate(E);y=np.concatenate(Y);A=2/3*E
    def test(inds):
        B=A[:,inds];u,res,rank,sv=np.linalg.lstsq(B,y,rcond=1e-12);r=y-B@u;return dict(dim=len(inds),rank=int(rank),min_singular=float(sv[-1]),optimal_coefficient_norm=float(np.linalg.norm(u)),residual_norm=float(np.linalg.norm(r)),fraction_cancelled=float(1-np.linalg.norm(r)**2/np.linalg.norm(y)**2),normal_equation_residual=float(np.linalg.norm(B.conj().T@r)))
    d=dict(scope='Full minimal odd input at node 0, original ordering with symmetric volume, open E output; even equation for vacuum plus odd states only. No full mixed H.',paths=paths,output_rows=len(y),output_blocks=len(keys),vacuum_norm=float(np.linalg.norm(y)),triangle=test(tri),full_odd=test(np.arange(62)))
    np.savez_compressed(HERE/'vacuum_odd_maps.npz',E=E,Bvac=y,tri=tri);(HERE/'vacuum_odd_results.json').write_text(json.dumps(d,indent=2)+'\n');print(json.dumps(d,indent=2))
if __name__=='__main__':
    if sys.argv[1]=='assemble':assemble()
    else:part(int(sys.argv[1]))
