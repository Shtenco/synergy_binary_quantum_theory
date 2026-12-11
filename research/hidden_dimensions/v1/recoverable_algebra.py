"""Operator-algebra QEC for every V46 region and reference mutual information.
The commutant of compressed complementary-region errors is the exact correctable
logical algebra (finite-dimensional operator-algebra erasure theorem).
All algebra dimensions exact; entropies numerical diagnostic only.
"""
import json,math
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from access_exact import ALL, V, G, O, owner, perm, rows, orbit, Basis, traceless, sites
p=Path(__file__).parent
r=json.loads((p/'access_exact_results.json').read_text())
reps={x['mask']:x for x in r['region_orbit_records']}
lookup={}
for m in reps:
    for t in orbit(m):lookup[t]=m
assert len(lookup)==65536

def span(m):
    B=Basis()
    for v in rows(m).values():
        B.add(traceless(v))
        if B.rank()==8:break
    return B

def matrix(v):return [[v[0],v[2],v[3]],[v[4],v[1],v[5]],[v[6],v[7],0]]
# unknown X has 9 entries; solve [X,M]=0 over Q, hence over C.
def comm_dim(B):
    C=Basis()
    for v in B.b.values():
        M=matrix(v)
        for i in range(3):
            for j in range(3):
                c=[0]*9
                for k in range(3):c[3*i+k]+=M[k][j];c[3*k+j]-=M[i][k]
                C.add(c)
    return 9-C.rank()

def entropy(m):
    # rho_A from maximally mixed encoded logical state, using group Gram.
    # columns indexed by (complement configuration, logical label), rows by local bits.
    rr={};cc={};triples=[]
    for s,i in owner.items():
        a=rr.setdefault(s&m,len(rr));b=cc.setdefault((s&(ALL^m),i),len(cc));triples.append((a,b))
    X=np.zeros((len(rr),len(cc)),dtype=float)
    for a,b in triples:X[a,b]+=1/math.sqrt(288)
    gram=X.T@X if X.shape[0]>X.shape[1] else X@X.T
    e=np.linalg.eigvalsh(gram);assert e.min()>-1e-12 and abs(e.sum()-1)<1e-12
    e=e[e>1e-13];return float(-np.sum(e*np.log2(e)))

cdata={};ents={}
for m,x in reps.items():
    B=span(m);assert B.rank()==x['rank']
    cdata[m]=comm_dim(B);ents[m]=entropy(m)
assert set(cdata.values())<={1,2,3,5,9}
hist=defaultdict(Counter);mh=defaultdict(list);pairhist=Counter();diag=[];mutual=defaultdict(list);log3=math.log2(3)
for m,x in reps.items():
    b=lookup[ALL^m];d=cdata[b];rank=x['rank'];n=x['orbit_size'];k=x['size']
    assert (d==9)==(reps[b]['rank']==0)
    # Mutual information of logical reference R with accessible region A.
    I=log3+ents[m]-ents[b];I2=log3+ents[b]-ents[m]
    assert abs(I+I2-2*log3)<1e-12 and -1e-10<=I<=2*log3+1e-10
    assert (I<1e-10)==(rank==0)
    assert (I>2*log3-1e-10)==(d==9)
    hist[k][d]+=n;pairhist[(rank,d)]+=n;mutual[k].append((n,I));diag.append({'mask':m,'sites':x['sites'],'size':k,'orbit_size':n,'readout_rank':rank,'recoverable_algebra_dimension':d,'complement_rank':reps[b]['rank'],'I_reference_bits':I})
    if rank==8 and reps[b]['rank']==8:mh[k].append(n)
mutual_summary={k:{'min':min(y for _,y in v),'mean':sum(n*y for n,y in v)/sum(n for n,_ in v),'max':max(y for _,y in v)} for k,v in mutual.items()}
# Natural graph symmetries including orientation bit complement act trivially on all three orbit sums.
checks=0
for q,c in G:
    for o in O:
        assert {perm(s,q)^c for s in o}==set(o);checks+=1
result={'scope':'exact V46 recoverable operator algebras; entropy numerical; kinematics only', 'graph_symmetry_checks':checks,'logical_action_of_every_signed_automorphism':'I3','recoverable_algebra_histogram':{k:dict(sorted(v.items())) for k,v in sorted(hist.items())},'readout_vs_recoverable_histogram':{f'{a},{b}':n for (a,b),n in sorted(pairhist.items())},'both_complements_full_tomography':{k:sum(v) for k,v in sorted(mh.items())},'reference_mutual_information_bits':mutual_summary,'region_orbit_records':diag}
(p/'recoverable_algebra_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='region_orbit_records'},indent=2))
