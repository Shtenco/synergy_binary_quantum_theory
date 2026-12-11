#!/usr/bin/env python3
"""Exact Gauss-invariant dimension on fixed Q4, doubled spins 0..M.
Integer tensor-network contraction modulo primes, CRT above rigorous dimension bound.
"""
import itertools as it,math,json,time,sys
from pathlib import Path
import numpy as np
import opt_einsum as oe
from sympy import nextprime
H=Path(__file__).resolve().parent
E=sorted((v,v^(1<<a)) for v in range(16) for a in range(4) if not(v>>a&1)); labels=[[i for i,e in enumerate(E) if v in e] for v in range(16)]
def local(a,b,c,d):
    if (a+b-c-d)%2:return 0
    lo=max(abs(a-b),abs(c-d));hi=min(a+b,c+d)
    return max(0,(hi-lo)//2+1)
def count(M):
    size=M+1;T=np.zeros((size,)*4,dtype=np.int64)
    for idx in np.ndindex(T.shape):T[idx]=local(*idx)
    args=[]
    for lab in labels:args.extend([T,lab])
    path,info=oe.contract_path(*args,[],optimize='greedy')
    bound=size**48;mod=1;answer=0;prime=1000000;residues=[]
    while mod<=bound:
        prime=int(nextprime(prime));nodes=[(T,lab) for lab in labels]
        for i,j in path:
            a,A=nodes[i];b,B=nodes[j];common=[k for k in A if k in B];ax=[A.index(k) for k in common];bx=[B.index(k) for k in common];C=[k for k in A if k not in common]+[k for k in B if k not in common]
            assert (prime-1)**2*size**len(common)<2**63
            z=np.tensordot(a,b,axes=(ax,bx))%prime
            for k in sorted((i,j),reverse=True):nodes.pop(k)
            nodes.append((z,C))
        assert len(nodes)==1 and not nodes[0][1]
        residue=int(nodes[0][0]);answer+=mod*((residue-answer)*pow(mod,-1,prime)%prime);mod*=prime;residues.append([prime,residue])
    assert answer<=bound and all(answer%p==x for p,x in residues)
    return answer,residues,int(info.largest_intermediate)
# Independent M=1 via cycle basis, spanning tree rooted at 0.
tree={tuple(sorted((v,v^(v&-v)))) for v in range(1,16)}
idx={e:i for i,e in enumerate(E)}
def path(v):
    x=0
    while v:
        p=v^(v&-v);x^=1<<idx[tuple(sorted((v,p)))];v=p
    return x
basis=[(1<<i)^path(u)^path(v) for i,(u,v) in enumerate(E) if (u,v) not in tree];assert len(basis)==17
masks=[0]
for b in basis:masks += [x^b for x in masks]
vm=[sum(1<<i for i in l) for l in labels];assert all(all((x&v).bit_count()%2==0 for v in vm) for x in masks)
check=sum(2**sum((x&v)==v for v in vm) for x in masks)
rows=json.loads((H/'spin_count_results.json').read_text())['rows'] if (H/'spin_count_results.json').exists() else [];start=time.time()
for M in range(len(rows),int(sys.argv[1])+1 if len(sys.argv)>1 else 4):
    result,primes,peak=count(M)
    if M==1:assert result==check
    row={'max_doubled_spin':M,'dimension':str(result),'modular_certificates':primes,'peak_tensor_entries':peak,'seconds':time.time()-start};rows.append(row);print(row,flush=True)
    (H/'spin_count_results.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'independent_M1_cycle_basis_count':str(check),'cycle_space_dimension':17,'dimension_order':'Theta(M^48)'},indent=2)+'\n')
