#!/usr/bin/env python3
"""Independent numerical tensor-network sign checks and local volume ranks for minimal nonzero mixed-spin sectors."""
import itertools as it,json,sys
from pathlib import Path
import numpy as np
import opt_einsum as oe
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'bqg_v50'))
import reconstruct_open_E as P
# Avoid rerunning direct synthesis on import: independent transition-system implementation.
eps=np.array([[0,1],[-1,0]],complex);A=np.einsum('ab,cd->abcd',eps,eps);B=np.einsum('ac,bd->abcd',eps,eps)
E=P.E;I=P.I;V=range(16)
def edge(x,y):return I[tuple(sorted((x,y))) ]
def circuits(mask):
    todo=set(E);out=[];sign=1
    while todo:
        start=min(todo);a,b=start;path=[]
        while True:
            todo.remove(tuple(sorted((a,b))));path.append(a);i=(a^b).bit_length()-1;j=i^(2 if (mask>>b)&1 else 1)
            sign*=(-1)**((a<b)+(i>j));a,b=b,b^(1<<j)
            if (a,b)==start:break
        out.append(path)
    return out,sign
rng=np.random.default_rng(1354);err=0.;n=0
for trial in range(3):
    links={};tensors=[]
    for k,e in enumerate(E):
        a,b,c,d=rng.normal(size=4);L=np.array([[a+1j*b,c+1j*d],[-c+1j*d,a-1j*b]])/np.linalg.norm([a,b,c,d]);links[e]=L;tensors.extend([L@eps,[2*k,2*k+1]])
    idx=[[2*edge(v,v^(1<<i))+int(v>v^(1<<i)) for i in range(4)] for v in V]
    for mask in [0,65535,1782,6030,1020,*map(int,rng.integers(0,65536,5))]:
        args=tensors.copy()
        for v in V:args.extend([B if mask>>v&1 else A,idx[v]])
        z=oe.contract(*args,[],optimize='greedy');loops,sg=circuits(mask);w=complex(sg)
        for loop in loops:
            M=np.eye(2,dtype=complex)
            for a,b in zip(loop,loop[1:]+loop[:1]):
                L=links[tuple(sorted((a,b)))];M=M@(L if a<b else L.conj().T)
            w*=np.trace(M)
        err=max(err,abs(z-w));n+=1
assert err<1e-10
rows=[]
for s in it.product((1,2),repeat=4):
    if sum(s)%2:continue
    b=P.basis(0,s);v=b.conj().T@P.vol(s)@b;ev=np.linalg.eigvalsh(v);rank=int(sum(ev>1e-9));assert rank==2
    rows.append(dict(spins2=s,gauss_dimension=b.shape[1],volume_rank=rank,eigenvalues=ev.tolist()))
assert len(rows)==8
m=json.loads((HERE/'mixed_parity_results.json').read_text());total=sum(o['size']*o['minimal_nonzero_spin_carrier_dimension'] for o in m['orbits']);result=dict(scope='Independent tensor-network sign check and numerical local symmetric volume on minimal nonzero mixed spin assignments; no B matrix or physical kernel',direct_network_checks=n,max_error=float(err),local_quartets=rows,total_unreduced_minimal_nonzero_gauss_dimension=total,positive_volume_product_rank_per_sector=2**16,total_positive_volume_rank=m['candidate_sectors']*2**16)
(HERE/'independent_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
