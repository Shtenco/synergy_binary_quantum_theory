#!/usr/bin/env python3
"""Open symmetric E on all 30 bowtie Gauss states; vacuum excluded analytically by parity plus B."""
import itertools as it,json,sys,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
for v in (6,15):sys.path.insert(0,str(ROOT/(f'bqg_v{v}' if (ROOT/f'bqg_v{v}').exists() else f'v{v}')))
from mixed_spin import PW,calc,projected
from volume_extension_audit import symapply

def sectors():
    out=[]
    for v in PW.VERT:
        a,b,c,d=PW.NEIG[v]
        for p in (((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))):
            edges={tuple(sorted((v,w))) for w in PW.NEIG[v]}|{tuple(sorted(e)) for e in p}
            s=tuple(int(e in edges) for e in PW.EDGES);out.append((v,s))
    assert len(set(s for v,s in out))==15
    return out

def run(node):
    PW.apply_volume_tensor_oriented=symapply;projected.cache_clear();ss=sectors();D=2*len(ss);out={};paths=0;start=time.monotonic();vac,_=calc((0,)*10,node,3);verr=math.sqrt(sum(np.linalg.norm(a)**2 for a in vac.values()))
    assert verr<1e-10
    for i,(v,s) in enumerate(ss):
        z,n=calc(s,node,3);paths+=n
        for k,a in z.items():
            assert a.shape[1]==2 and sum(k)%2==1
            if k not in out:out[k]=np.zeros((a.shape[0],D),complex)
            out[k][:,2*i:2*i+2]+=a
        print(node,i+1,paths,time.monotonic()-start,flush=True)
    G=sum(a.conj().T@a for a in out.values());e=np.linalg.eigvalsh(G)
    np.savez_compressed(HERE/f'bowtie_E_node{node}.npz',gram=G,spins2=np.array([s for _,s in ss]),centers=np.array([v for v,_ in ss]))
    r=dict(node=node,dimension=D,paths=paths,output_blocks=len(out),output_rows=sum(a.shape[0] for a in out.values()),vacuum_residual=verr,min_eigenvalue=float(e[0]),max_eigenvalue=float(e[-1]),rank=int(sum(e>1e-9)),trace=float(np.trace(G).real),seconds=time.monotonic()-start)
    (HERE/f'bowtie_E_node{node}.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
