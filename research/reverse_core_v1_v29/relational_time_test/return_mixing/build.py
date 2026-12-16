"""Signed marked-root reduction of V26. Cartesian axis order 1,2,4,8."""
import numpy as np, scipy.sparse as sp, itertools as it, sys,json
from pathlib import Path
from functools import reduce
v26=Path(sys.argv[1])
nodes=[0,1,2,4,5,6]
axes=(1,2,4,8)
order=nodes+sorted(set(range(16))-set(nodes))
z=complex(-.5,np.sqrt(3)/2)
def permmap(p,t):
    return [order.index(t^sum(1<<p[i] for i in range(4) if v>>i&1)) for v in order]
def shuffle(p,x):
    return sum(1<<(len(p)-1-v) for i,v in enumerate(p) if x>>(len(p)-1-i)&1)
def sign(p):
    return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
# Build recouplings exactly for four spin halves.
import sympy as sy
from sympy.physics.wigner import clebsch_gordan
@__import__('functools').lru_cache(None)
def rec(p):
    v=sy.Rational(1,2)
    states=list(it.product([v,-v],repeat=4))
    def coeff(m,k):
        a,b,c,d=m;q=a+b
        if sum(m) or abs(q)>k:return 0
        return clebsch_gordan(v,v,k,a,b,q)*clebsch_gordan(v,v,k,c,d,-q)*(-1)**(k-q)/sy.sqrt(2*k+1)
    X=sy.Matrix([[coeff(m,k) for k in [0,1]] for m in states])
    Y=sy.Matrix([list(X[states.index(tuple(m[i] for i in p)),:]) for m in states])
    return sy.simplify(X.T*Y)
chi=sy.Matrix([[1,1],[sy.I,-sy.I]])/sy.sqrt(2)
def angle(p):
    m=rec(p)
    q=chi.conjugate().T*m*chi
    r=complex(q[int(sign(p)<0),0].evalf())
    k=min(range(3),key=lambda j:abs(sign(p)*z**j-r))
    w=(-1+sy.I*sy.sqrt(3))/2
    assert sy.simplify(q[int(sign(p)<0),0]-sign(p)*w**k)==0
    assert sy.simplify(q[1-int(sign(p)<0),0])==0
    return k
def maps(full):
    for p in it.permutations(range(4)):
        for t in (range(16) if full else [0]):
            yield permmap(p,t),sign(p),angle(p)
def orbit(full):
    group=list(maps(full));seen=set();ii=[];jj=[];val=[];mags=[]
    for x in range(65536):
        if x in seen:continue
        m=16-2*x.bit_count();out={};good=True
        for p,sg,k in group:
            y=shuffle(p,x)^(65535 if sg<0 else 0)
            a=sg,(k*m)%3
            if y in out and out[y]!=a:good=False
            out[y]=a
        seen.update(out)
        if not good:continue
        for y,(sg,k) in out.items():
            ii.append(y);jj.append(len(mags));val.append(sg*z**k/np.sqrt(len(out)))
        mags.append(abs(m))
    return sp.csr_matrix((val,(ii,jj)),shape=(65536,len(mags))),np.array(mags)
def matrices():
    C=np.zeros(4096)
    for token in (v26/'kkv_center_sparse.txt').read_text().split():
        i,w=map(int,token.split(':'));C[i]=int(w)/2**40
    assert np.count_nonzero(C)==216 and sum(int(q*2**40)**2 for q in C)==798457861608540744114089
    assert sum(int(q*2**40)*(i+1) for i,q in enumerate(C))==-16637621429797890
    def axis(v):
        d=sorted(v^b for b in axes)
        return rec(tuple(d.index(v^b) for b in axes))
    X=reduce(np.kron,[np.array((axis(v)*chi).evalf(),complex) for v in nodes])
    # Each axis change multiplies a chirality vector by a sixth root of unity.
    # Its entries have squared norm 1/2. Check exact cyclotomic representation.
    for v in nodes:
        q=axis(v)*chi
        for entry in q:
            assert sy.simplify(2*entry*sy.conjugate(entry))==1
            assert sy.simplify(64*entry**12)==1
    C=C.reshape(64,64)@X
    def rot(a,b):return np.array([[a,-b],[b,a]])
    V=reduce(np.kron,[rot(-1/np.sqrt(6),(-1)**(i//3)*np.sqrt(5/6)) if i%3==0 else rot(1/np.sqrt(3),-(-1)**(i//3)*np.sqrt(2/3)) for i in range(6)])
    V=V[np.arange(64).reshape(8,8).T.ravel()]
    assert np.linalg.norm(V-V.T)<1e-12
    P=[order.index(v^4)-6 for v in order[6:]]
    assert np.linalg.norm(C)<.813 and np.linalg.norm(V.T@V-np.eye(64))<1e-12
    return C,V,np.array([shuffle(P,i) for i in range(1024)])
if __name__=='__main__':
    W,m=orbit(False);Y,u=orbit(True)
    assert np.max(np.diff(W.indptr))==1 and np.max(np.diff(Y.indptr))==1
    assert np.max(np.diff(W.tocsc().indptr))<=24
    assert W.shape[1]==2864 and Y.shape[1]==190
    assert sum(m!=0)==2297 and sum(u!=0)==171
    H=(W.conj().T@Y[:,u!=0]).toarray()
    assert np.linalg.norm(H.conj().T@H-np.eye(171))<1e-12
    C,V,p=matrices()
    I=sp.eye(1024)
    T=I.tocsr()[p]
    K=0
    for d,f in [(C.conj().T@C,I),(C.conj().T@V@C,T)]:
        K=K+12*(W.conj().T@(sp.kron(d,f,format='csr')@W)).toarray()
    print('hermitian',np.linalg.norm(K-K.conj().T),flush=True)
    np.savez('K.npz',K=K,m=m,H=H)
    print('spectrum',np.linalg.eigvalsh(K)[[0,-1]],flush=True)
