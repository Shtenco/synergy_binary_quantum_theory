"""Joint injection on hidden E source orbits, permitting several incoming sectors per row.
Every local matrix is rebuilt from V12, including all symmetry-related source patterns.
"""
import sys,json,itertools as it,math
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,sys.argv[1])
import interval_b as I,parallel_B as N,numpy as np
R=json.loads(Path('e_hidden_rank.json').read_text())
# exact support from the verified GramBound enumerator
src=Path('GramBound/check.py').read_text()
exec(src[:src.index('records=[]')])
def n2(M):return F(M.normbound())*F(M.T.normbound())
out=[]
for i in (0,2):
 idx=[k for k,r in enumerate(R) if r['row']==i];t=bytes(map(int,R[idx[0]]['target']))
 fs={frozenset(f):q for f,q in zip(squares[0],it.combinations(axes,2))}
 C=candidates(t,0);entries={};active=set()
 for k in idx:
    z=bytes(map(int,R[k]['source']))
    incoming=sorted(images(z)&C)
    assert len(incoming)==R[k]['sources_per_row']
    entries[k]=[]
    for s in incoming:
        p=frozenset(j for j in range(32) if s[j]!=t[j])
        q=fs[p];assert all(abs(s[j]-t[j])==1 for j in p)
        assert all(p!=frozenset(a)^frozenset(b) for a,b in it.combinations_with_replacement(squares[0],2))
        M=I.fromI(I.C.block(tuple(s),tuple(t),q))
        a=N.nodes(q);active.update(a);entries[k].append((s,q,a,M))
 union=tuple(sorted(active));D=math.prod(N.gd(t,v) for v in union)
 blocks={}
 for k,es in entries.items():
    ms=[]
    for s,q,a,M in es:
        b=tuple(v for v in union if v not in a)
        assert all(N.gd(s,v)==N.gd(t,v) for v in b)
        M=M.kron(I.eye(math.prod(N.gd(t,v) for v in b)))
        z=list(a+b);order=[z.index(v) for v in union]
        p=np.arange(D).reshape(tuple(N.gd(t,v) for v in z)).transpose(order).ravel()
        ms.append(M[p,:])
    blocks[k]=I.bmat([ms])
 print('row',i,'union',union,'D',D,'cols',[(k,blocks[k].c.shape[1]) for k in idx],flush=True)
 # Test subsets in decreasing invariant input dimension; stop at first strict certificate.
 cases=[]
 for j in range(1,len(idx)+1):
    for ks in it.combinations(idx,j):
        if sum(blocks[k].c.shape[1] for k in ks)>D:continue
        cases.append((sum(R[k]['invariant_source_dimension'] for k in ks),ks))
 for rank,ks in sorted(cases,reverse=True):
    M=I.bmat([[blocks[k] for k in ks]])
    Y=I.B(np.linalg.pinv(M.c));e=n2(I.eye(M.c.shape[1])-Y@M)
    if e>=F(1,10**8):continue
    for lower in [F(1,10),F(9,100),F(1,20),F(1,100),F(1,1000)]:
        if lower**2*n2(Y)<F(9999,10000)**2:break
    else:continue
    h=min(R[k]['h'] for k in ks)
    rec=dict(row=i,indices=ks,active_vertices=union,shape=list(M.c.shape),
             rank_invariant_exact=rank,sigma_unweighted_lower=str(lower),
             defect_squared_upper=str(e),weighted_sigma_squared_lower=str(h*lower**2/F(3**17)),
             center=M.c.tolist(),radius=M.r.tolist(),left_inverse=Y.c.tolist())
    out.append(rec);print('CERTIFIED',i,ks,rank,M.c.shape,lower,flush=True);break
 else:print('no full column injection for row',i,flush=True)
Path('e_hidden_full_joint.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
