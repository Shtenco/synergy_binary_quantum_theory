"""Exact region readout and erasure classification for the historical V46 qutrit.
No third-party packages. Logical basis: normalized equal superpositions of 96 masks.
A local observable's compressed image is the transpose of the relevant reduced
transition matrix. Real matrix-unit rows suffice for complex linear rank;
Hermitian image has the same dimension over R. All ranks use integer elimination.
"""
import itertools as it
from collections import defaultdict,Counter
from math import gcd
from pathlib import Path
import json
N=16; ALL=(1<<N)-1; V=range(N)
G=[]
for p in it.permutations(range(4)):
    odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
    for t in V:
        q=tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in V)
        G.append((q,ALL*odd))
def perm(s,q):
    ans=0
    while s:
        b=s&-s;ans|=1<<q[b.bit_length()-1];s^=b
    return ans
O=[sorted({perm(s,q)^c for q,c in G}) for s in (1782,6030,1020)]
assert list(map(len,O))==[96]*3 and len(set().union(*map(set,O)))==288
owner={s:i for i,o in enumerate(O) for s in o}
# Integer vectors in row-major logical matrix order, with scalar part removed.
def traceless(v):
    return [v[0]-v[8],v[4]-v[8],v[1],v[2],v[3],v[5],v[6],v[7]]
def primitive(v):
    g=0
    for x in v:g=gcd(g,abs(x))
    if g>1:v=[x//g for x in v]
    if next((x for x in v if x),1)<0:v=[-x for x in v]
    return v
class Basis:
    def __init__(self):self.b={}
    def add(self,v):
        v=primitive(list(v))
        for p,u in sorted(self.b.items()):
            if v[p]:v=primitive([u[p]*x-v[p]*y for x,y in zip(v,u)])
        p=next((i for i,x in enumerate(v) if x),None)
        if p is not None:self.b[p]=v
        return p is not None
    def rank(self):return len(self.b)
def rows(mask):
    # For every same-complement pair, a local matrix element contributes to W^dagger O W.
    # Include all nine entries; common normalization 1/96 irrelevant to rank.
    groups=defaultdict(list)
    for s,i in owner.items():groups[s&(ALL^mask)].append((s&mask,i))
    d={}
    for g in groups.values():
        for a,i in g:
            for b,j in g:
                key=(a,b)
                if key not in d:d[key]=[0]*9
                d[key][3*i+j]+=1
    return d
def region_rank(mask):
    b=Basis()
    for v in rows(mask).values():
        b.add(traceless(v))
        if b.rank()==8:break
    return b.rank()
def orbit(mask):return sorted({perm(mask,q) for q,_ in G})
def sites(mask):return [i for i in V if mask>>i&1]
if __name__ == "__main__":
    # Orbit-by-orbit exact evaluation, independently sample alternative representatives.
    ranks={};records=[];hist=defaultdict(Counter);checks=0
    for mask in range(ALL+1):
        if mask in ranks:continue
        orb=orbit(mask); r=region_rank(mask)
        for q in orb:ranks[q]=r
        assert region_rank(orb[-1])==r
        checks+=1
        hist[mask.bit_count()][r]+=len(orb)
        records.append(dict(mask=mask,sites=sites(mask),size=mask.bit_count(),orbit_size=len(orb),rank=r))
    assert len(ranks)==65536
    assert all(ranks[m]<=ranks[m|(1<<i)] for m in ranks for i in V if not m>>i&1)
    assert all(ranks[m]==0 for m in ranks if m.bit_count()<=3)
    assert hist[4]=={0:1104,1:656,2:60}
    # Erasure recovery theorem: rank zero on complement iff erasing complement is correctable.
    recovery=defaultdict(Counter); minimal_tomo=[];minimal_recover=[]; maximal_hidden=[]
    for m,r in ranks.items():
        k=m.bit_count();rec=ranks[ALL^m]==0
        recovery[k]['recoverable']+=rec
        recovery[k]['tomography']+=(r==8)
        if rec:assert r==8
        if r==8 and all(ranks[m^(1<<i)]<8 for i in V if m>>i&1):minimal_tomo.append(m)
        if rec and all(ranks[ALL^(m^(1<<i))]>0 for i in V if m>>i&1):minimal_recover.append(m)
        if r==0 and all(ranks[m|(1<<i)]>0 for i in V if not m>>i&1):maximal_hidden.append(m)
    # Accumulated span of compressed Pauli of weight <=k equals span of all regions of size k.
    # Include explicit regions without orbit expansion to avoid implicitly assuming logical actions.
    b=Basis(); global_ranks={};witnesses=[]
    for k in range(17):
        for m,r in ranks.items():
            if m.bit_count()!=k or not r:continue
            for (a,c),v in rows(m).items():
                if b.add(traceless(v)):witnesses.append({'weight_bound':k,'sites':sites(m),'local_row':a,'local_col':c,'compressed_numerator':v})
                if b.rank()==8:break
            if b.rank()==8:break
        global_ranks[k]=b.rank()
        if b.rank()==8:break
    for k in range(max(global_ranks)+1,17):global_ranks[k]=8
    # Independent check: transpose pairs and symmetric/antisymmetric decomposition rank.
    # Compute on a minimally tomographically complete region and a maximal hidden one.
    def checks_region(m):
        B=Basis();S=Basis();A=Basis()
        d=rows(m)
        for (a,b),v in d.items():
            t=d[b,a]; assert t==[v[3*j+i] for i in range(3) for j in range(3)]
            B.add(traceless(v));S.add(traceless([x+y for x,y in zip(v,t)]));A.add(traceless([x-y for x,y in zip(v,t)]))
        assert B.rank()==S.rank()+A.rank()
        return {'sites':sites(m),'rank':B.rank(),'real_symmetric_rank':S.rank(),'imaginary_antisymmetric_rank':A.rank()}
    def group_count(masks):return dict(sorted(Counter(m.bit_count() for m in masks).items()))
    min_t=min(minimal_tomo,key=lambda m:(m.bit_count(),m)); min_r=min(minimal_recover,key=lambda m:(m.bit_count(),m));max_h=max(maximal_hidden,key=lambda m:(m.bit_count(),-m))
    result={'scope':'exact V46 kinematic code; not physical Hamiltonian kernel or extra spatial dimension', 'region_masks':len(ranks),'region_orbits':len(records),'independent_orbit_end_checks':checks,'histogram':{k:dict(sorted(v.items())) for k,v in sorted(hist.items())},'recovery':dict(sorted(recovery.items())),'global_readout_span_rank':global_ranks,'independent_global_matrix_unit_witnesses':witnesses,'minimal_tomographic_regions_by_size':group_count(minimal_tomo),'minimal_recovery_regions_by_size':group_count(minimal_recover),'maximal_hidden_regions_by_size':group_count(maximal_hidden),'minimum_tomography_example':checks_region(min_t),'minimum_recovery_example':checks_region(min_r),'maximum_hidden_example':checks_region(max_h),'complement_rank_of_minimum_tomography_example':ranks[ALL^min_t],'complement_rank_of_minimum_recovery_example':ranks[ALL^min_r],'region_orbit_records':records}
    Path(__file__).with_name('access_exact_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('region_orbit_records','independent_global_matrix_unit_witnesses')},indent=2))
