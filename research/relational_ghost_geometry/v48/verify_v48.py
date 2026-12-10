"""BQG V48: exact compatibility test of V46 logical qutrit and historical QFI metric.
No BQG physical constraints assumed; all calculations on the declared all-half Q4 carrier.
Run with Python 3.10+ and SymPy. Exact integer/rational certificates.
"""
import itertools as it
import json
from collections import Counter
import sympy as sp

N=16
V=range(N)
G=[]
for p in it.permutations(range(4)):
    odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
    for t in V:
        q=tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in V)
        G.append((q,65535*odd))
def orbit(s):
    return sorted({sum(1<<q[i] for i in V if s>>i&1)^c for q,c in G})
O=[orbit(s) for s in (1782,6030,1020)]
assert list(map(len,O))==[96]*3
owner={s:j for j,o in enumerate(O) for s in o}
assert len(owner)==288
assert min((s^t).bit_count() for s in owner for t in owner if s!=t)==4
assert all(s.bit_count()==8 for s in owner)

def red_cross(a,b,R):
    # Unnormalized partial trace of |phi_a><phi_b| (multiply by 96).
    n=2**len(R)
    M=sp.zeros(n)
    f=sum(1<<v for v in R)
    byoutside={}
    for t in O[b]:
        byoutside.setdefault(t&~f,[]).append(sum(((t>>v)&1)<<i for i,v in enumerate(R)))
    for s in O[a]:
        i=sum(((s>>v)&1)<<k for k,v in enumerate(R))
        for j in byoutside.get(s&~f,[]): M[i,j]+=1
    return M

C=sp.eye(N)
pairs_by_d=Counter()
examples={}
for R in it.combinations(V,2):
    d=(R[0]^R[1]).bit_count();pairs_by_d[d]+=1
    rho=red_cross(0,0,R)/96
    expected=sp.diag(*([sp.Rational(1,4)]*4 if d!=2 else [sp.Rational(5,24),sp.Rational(7,24),sp.Rational(7,24),sp.Rational(5,24)]))
    assert rho==expected
    for a,b in it.product(range(3),repeat=2):
        assert red_cross(a,b,R)==(96*expected if a==b else sp.zeros(4))
    K=sp.diag(0,1,-1,0)
    assert rho*K==K*rho
    C[R[0],R[1]]=C[R[1],R[0]]=sp.trace(rho*sp.diag(1,-1,-1,1))
    examples[d]={'diagonal':[str(rho[i,i]) for i in range(4)],'local_twist_QFI':0,'global_twist_QFI':str(2*(1-C[R[0],R[1]]))}
for R in it.combinations(V,1):
    for a,b in it.product(range(3),repeat=2):
        assert red_cross(a,b,R)==(48*sp.eye(2) if a==b else sp.zeros(2))

# Global pure-state Bures metric of independently applied local Z/2 rotations.
# Mean Z_i=0, so B=C/4. No dependence on logical state.
B=C/4
A2=sp.Matrix(N,N,lambda i,j:int((int(i)^int(j)).bit_count()==2))
assert B==(6*sp.eye(N)-A2)/24
spec= B.eigenvals()
assert spec=={sp.Rational(1,4):8,sp.Rational(1,3):6,sp.Integer(0):2}
assert B*sp.ones(N,1)==sp.zeros(N,1)
assert B*sp.Matrix([(-1)**i.bit_count() for i in V])==sp.zeros(N,1)
# Explicit character eigenbasis and multiplicities.
for u in V:
    ch=sp.Matrix([(-1)**((u&v).bit_count()) for v in V])
    ev={0:0,1:sp.Rational(1,4),2:sp.Rational(1,3),3:sp.Rational(1,4),4:0}[u.bit_count()]
    assert B*ch==ev*ch

# Historical exchange T=sum_e T_e, exact first and second moments via sparse images.
edges=[(a,a^(1<<d)) for a in V for d in range(4) if not (a>>d)&1]
def img(o,e):
    a,b=e; f=(1<<a)|(1<<b)
    return {s^f for s in o if (s&f).bit_count()==1}
I=[[img(o,e) for o in O] for e in edges]
M1=sp.zeros(3)
for im in I:
    for a,b in it.product(range(3),repeat=2):
        M1[a,b]+=sp.Rational(len(set(O[a])&im[b]),96)
assert M1==sp.zeros(3)
blocks={'same':sp.zeros(3),'incident':sp.zeros(3),'disjoint':sp.zeros(3)}
counts=Counter()
for e,f in it.product(range(len(edges)),repeat=2):
    kind='same' if e==f else 'incident' if set(edges[e])&set(edges[f]) else 'disjoint'
    counts[kind]+=1
    M=sp.Matrix(3,3,lambda a,b:sp.Rational(len(I[e][a]&I[f][b]),96))
    blocks[kind]+=M
assert counts=={'same':32,'incident':192,'disjoint':800}
assert blocks['same']==16*sp.eye(3)
assert blocks['incident']==sp.zeros(3)
assert blocks['disjoint']==sp.Matrix([[0,8,8],[8,8,0],[8,0,8]])
M2=sum(blocks.values(),sp.zeros(3))
assert M2==sp.Matrix([[16,8,8],[8,24,0],[8,0,24]])
assert M2.eigenvals()=={8:1,24:1,32:1}

def mat(M): return [[str(v) for v in row] for row in M.tolist()]
r={'scope':'Kinematic all-half Q4. Not a physical projector or continuum claim.', 'orbits':list(map(len,O)), 'pair_sites':120,'partial_trace_cross_blocks_checked':120*9+16*9,'pair_counts_by_hamming_distance':dict(pairs_by_d),'pair_examples':examples,'local_qfi_nonzero_pairs':0,'global_bures_rank':B.rank(),'global_bures_eigenvalues':{str(k):v for k,v in spec.items()},'global_bures_null_modes':['uniform','parity staggered'],'global_bures_graph_components':2,'exchange_ordered_pair_counts':dict(counts),'exchange_second_moment_blocks':{k:mat(v) for k,v in blocks.items()},'exchange_first_moment':mat(M1),'exchange_second_moment':mat(M2),'exchange_second_eigenvalues':[8,24,32],'status':'PASS'}
print(json.dumps(r,indent=2))
