"""Exact support obstruction for local constraint terms on the V46 code.
Rows are outside-configuration-conditioned amplitudes of each code basis state.
A full-rank modular minor certifies full rank over Q; singular cases use SymPy.
"""
import itertools as it
from collections import Counter
import json
from pathlib import Path
import sympy as sp
import numpy as np
V=range(16)
G=[]
for p in it.permutations(range(4)):
    odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
    for t in V:
        q=tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in V)
        G.append((q,65535*odd))
def orbit(s):return sorted({sum(1<<q[i] for i in V if s>>i&1)^c for q,c in G})
O=[orbit(s) for s in (1782,6030,1020)]
assert [len(o) for o in O]==[96]*3
parity_counts=Counter(sum((s>>i)&1 for i in V if i.bit_count()%2==0) for o in O for s in o)
assert parity_counts=={4:288}

def rank_mod(A,prime=101):
    a=A.copy()%prime
    rows,cols=a.shape;r=0
    for c in range(cols):
        hit=np.flatnonzero(a[r:,c])
        if not len(hit):continue
        k=r+int(hit[0]);a[[r,k]]=a[[k,r]]
        a[r]=(a[r]*pow(int(a[r,c]),-1,prime))%prime
        mask=np.flatnonzero(a[:,c]);mask=mask[mask!=r]
        a[mask]=(a[mask]-a[mask,c,None]*a[r])%prime
        r+=1
        if r==rows:break
    return r

def gram(sites):
    n=1<<len(sites);mask=sum(1<<i for i in sites)
    A=np.zeros((n,n),dtype=np.int64)
    for o in O:
        outside={}
        for s in o:
            idx=sum(((s>>i)&1)<<j for j,i in enumerate(sites))
            outside.setdefault(s&~mask,[]).append(idx)
        for indices in outside.values():
            A[np.ix_(indices,indices)]+=1
    return A

out={}
singular_sets=[]
for k in (1,2,3,4):
    ranks=Counter();witness=None;min_diag=288;mod_full=0;exact_checks=0
    for R in it.combinations(V,k):
        A=gram(R);n=1<<k
        r=rank_mod(A)
        if r<n:
            r=int(sp.Matrix(A.tolist()).rank());exact_checks+=1
        else:mod_full+=1
        ranks[r]+=1
        min_diag=min(min_diag,int(np.min(np.diag(A))))
        if r<n and k==4:
            singular_sets.append(R)
            kernel=sp.Matrix(A.tolist()).nullspace()
            assert kernel==[sp.eye(16)[:,0],sp.eye(16)[:,15]]
        if r<n and witness is None:
            kernel=sp.Matrix(A.tolist()).nullspace()
            witness={'sites':R,'rank':r,'first_null_vector':[str(x) for x in kernel[0]]}
    out[k]={'rank_counts':dict(sorted(ranks.items())),'full_rank_modular_certificates':mod_full,'exact_rank_checks':exact_checks,'min_diagonal_numerator_over_288':min_diag,'singular_witness':witness}
    print('weight',k,out[k],flush=True)
assert all(out[k]['rank_counts']=={1<<k:len(list(it.combinations(V,k)))} for k in (1,2,3))
stars={tuple(sorted(v^(1<<d) for d in range(4))) for v in V}
assert set(singular_sets)==stars
star_masks=[sum(1<<v for v in star) for star in stars]
# The positive parent projector built from the exact reduced supports is diagnostic only.
# Its diagonal zero sector avoids monochromatic open neighborhoods.
parent_survivors=[s for s in range(1<<16) if all((s&m) not in (0,m) for m in star_masks)]
parent_balanced=[s for s in parent_survivors if s.bit_count()==8]
parent_parity_balanced=[s for s in parent_balanced if sum((s>>i)&1 for i in V if i.bit_count()%2==0)==4]
assert set().union(*map(set,O)).issubset(parent_parity_balanced)
print('star support',len(stars),'parent kernel dimensions',len(parent_survivors),len(parent_balanced),len(parent_parity_balanced),flush=True)
result={'scope' :'Local terms on all-half Q4 code, not graph-changing constraint no-go','parity_occupation':dict(parity_counts),'local_code_marginal_ranks':out,'singular_four_site_supports':'exactly the 16 open neighborhoods','star_kernel_basis':['0000','1111'],'derived_parent_kernel_full':len(parent_survivors),'derived_parent_kernel_balanced':len(parent_balanced),'derived_parent_kernel_parity_balanced':len(parent_parity_balanced),'status':'PASS'}
print(json.dumps(result,indent=2))
Path(__file__).with_name('local_constraints_results.json').write_text(json.dumps(result,indent=2)+'\n')
