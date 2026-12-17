"""Three-row 49/81/88 cluster; five free spectator-pair bits and one forced k=1."""
import batch as J
from batch import *
from recouple import overlap
A=f.QS[1,8];B=f.QS[2,4];U=tuple(sorted(set(N0.nodes((1,8))+N0.nodes((2,4)))))
remote=U[1:];assert remote[0]==1
patterns=np.array([p for p in product(range(2),repeat=6) if p[0]==1])
J.remote=remote;J.patterns=patterns
P=J.P;C=J.C
W=['12231131211112111111311111111111','13331131311113111111311111111111','22241141211112111111411111111111']
T=[reps[49],reps[81],f.parse('11131131111111111111311111111111')]
assert rev[T[2]]==88
S0=[f.parse(w) for w in W]
cases=[(0,0),(1,1),(1,2),(2,1),(2,2)]
@lru_cache(None)
def channels(v,s):
    inside=tuple(i for i,w in enumerate(N[v]) if f.edge(v,w) in A+B)
    other=tuple(i for i in range(4) if i not in inside)
    assert len(inside)==len(other)==2 and all(s[i]==1 for i in other)
    ks=(2,) if v==1 else (0,2)
    assert (abs(s[inside[0]]-s[inside[1]])==2 if v==1 else s[inside[0]]==s[inside[1]]>=1)
    cols=[vector(v,s,(inside,other),k) for k in ks]
    assert all(overlap(x,y)==int(i==j) for i,x in enumerate(cols) for j,y in enumerate(cols))
    assert len(cols)==len(C.labs(s,0))
    return cols
@lru_cache(None)
def basis(v,s,J0=0,M=0):
    if v==0:return J.oldbasis(v,s,J0,M)
    assert J0==M==0
    cols=channels(v,s)
    ix=list(product(*(range(j,-j-1,-2) for j in s)))
    return I.fromI(np.array([[C.alg(x.get(k,S.S.Zero)) for x in cols] for k in ix],object))
J.basis=basis;I.basis=basis
def diagprod(rem):
    out=B0(np.ones(8))
    for i,g in enumerate(rem):
        if g.c.shape==(1,1):
            out=out.mul(g[0,0]);continue
        assert g.c.shape==(2,2)
        assert abs(g.c[0,1])<=g.r[0,1] and abs(g.c[1,0])<=g.r[1,0]
        ix=masks[:,i]
        out=out.mul(g[ix,ix])
    return out.reshape(8,1,1)
J.diagprod=diagprod
def raw(s,t,p,q):
    emb=basis(0,P.local(s,0));pr=basis(0,P.local(t,0)).T
    ds=emb.c.shape[1];dt=pr.c.shape[0]
    X=I.eye(2).kron(emb)
    cs={c:I.bmat(I.cv(P.local(s,0),P.N[0].index(c)))@X for c in P.N[0]}
    out=B0(np.zeros((32,dt,ds)))
    ids={r:patterns[:,[remote.index(v) for v in N0.nodes(r)[1:]]]@np.array([4,2,1]) for r in (p,q)}
    for i,(a,b,c) in enumerate(it.permutations(P.N[0],3)):
        D=B0(np.zeros(out.c.shape))
        for first,last in ((p,q),(q,p)):
            u=N0.midpoint(s,t,first,last)
            assert all(N0.gd(u,v)==(1 if v==1 else 2) for v in remote)
            V1=mm(J.CK(s,u,first,b),cs[c]);V2=mm(J.CK(u,t,last,a)[ids[last]],V1[ids[first]])
            n=V2.c.shape[1]//2
            D=D+mm(pr,V2[:,:n,:ds]+V2[:,n:,ds:])
        out=out+D.mul(-P.signs(a,b,c))
        print('raw term',i,'radius',float(np.max(out.r)),flush=True)
    return out
def audit():
    for s in S0:
        h=set(hits(s))
        assert all(j in (49,81,88,98,104,117) for j,v,t in h)
        assert all(v==0 and t in T for j,v,t in h if j in (49,81,88))
    for s in S0+T:
        assert math.prod(N0.gd(s,v) for v in V if v not in U)==512
        for v in remote:channels(v,P.local(s,v))
    print('support, 32 channels, exterior 512 verified',flush=True)
def run(n,tag):
    audit();a,b=cases[n];s,t=S0[a],T[b]
    if tag=='b':s,t=t,s
    [(p,q)]=list(pair(s,t))
    M=raw(s,t,p,q)
    save(f'cluster49/raw{n}{tag}.json',M)
    print('complete',n,tag,M.c.shape,flush=True)
if __name__=='__main__':run(int(sys.argv[3]),sys.argv[4])
