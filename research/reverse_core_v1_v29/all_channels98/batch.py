"""Apply original interval_b K/CK/RAW in conserved spectator-pair channels.
Root operations unchanged. All 64 channel amplitudes computed in one pass.
"""
from channel import *
from recouple import vector, rotation
from functools import lru_cache
from itertools import product
import sympy as S
P=I.P; N0=I.N; C=I.C; B0=I.B
oldbasis=I.basis
patterns=np.array(list(product(range(2),repeat=6)))
masks=np.array(list(product(range(2),repeat=3)))
remote=U[1:]
@lru_cache(None)
def basis(v,s,J=0,M=0):
    if v==0:return oldbasis(v,s,J,M)
    assert J==M==0
    inside=tuple(i for i,w in enumerate(N[v]) if f.edge(v,w) in A+B)
    other=tuple(i for i in range(4) if i not in inside)
    assert len(inside)==2 and s[inside[0]]==s[inside[1]]>=1 and all(s[i]==1 for i in other)
    cols=[vector(v,s,(inside,other),k) for k in (0,2)]
    ix=list(product(*(range(j,-j-1,-2) for j in s)))
    return I.fromI(np.array([[C.alg(x.get(k,S.S.Zero)) for x in cols] for k in ix],object))
I.basis=basis
def bp(a,b):
    n=a.shape[-1];return I.up(I.up((a@b)*(1+I.gamma(n)))+(n+2)*I.TINY)
def mm(a,b):
    n=a.c.shape[-1];c=a.c@b.c;ac,bc=abs(a.c),abs(b.c)
    r=I.up(I.up(bp(ac,b.r)+bp(a.r,bc))+bp(a.r,b.r))
    return B0(c,I.up(r+I.up(I.gamma(n)*bp(ac,bc)+(n+2)*I.TINY)))
def diagprod(rem):
    out=B0(np.ones(8))
    for i,g in enumerate(rem):
        assert g.c.shape==(2,2)
        assert abs(g.c[0,1])<=g.r[0,1] and abs(g.c[1,0])<=g.r[1,0]
        ix=masks[:,i]
        out=out.mul(g[ix,ix])
    return out.reshape(8,1,1)
def sumterms(s,t,q,free=None,fix=None):
    d=(math.prod(x+1 for x in P.local(t,0)),math.prod(x+1 for x in P.local(s,0)))
    out=B0(np.zeros((8,*d)))
    for z,rem in I.term_K(s,t,q,free):
        if fix:
            ix,RL,RR=fix;rem=rem.copy()
            rem[ix]=RL[0]@rem[ix]@RR[0]+RL[1]@rem[ix]@RR[1]
        out=out+z.reshape(1,*d).mul(diagprod(rem))
    return out
@lru_cache(None)
def CK(s,t,q,c):
    assert N0.valid(s,t,q);ns=N0.nodes(q);k=P.edge(0,c);x=s[k];w=t[k];l=P.N[0].index(c);ls=P.local(s,0)
    D=sumterms(s,t,q);Z=B0(np.zeros(D.c.shape));M=[[D if i==j else Z for j in range(2)] for i in range(2)]
    for y in (x-1,x+1):
        if y<0:continue
        u=N0.replace(s,k,y)
        for z in (w-1,w+1):
            if z<0:continue
            v=N0.replace(t,k,z)
            if not N0.valid(u,v,q):continue
            weight=C.I(I.Fr((y+1)*(z+1),(x+1)*(w+1))).sqrt()
            L=[I.axis(P.local(v,0),l,I.leg(z,w,i)) for i in range(2)]
            R=[I.axis(ls,l,I.leg(y,x,j).T) for j in range(2)]
            on=c in ns;fix=None
            if on:
                lc=P.N[c].index(0);lc_s=P.local(s,c);lc_v=P.local(v,c)
                bc_in=basis(c,lc_s);bc_out=basis(c,P.local(t,c))
                RL=[bc_out.T@I.axis(lc_v,lc,I.leg(z,w,i)) for i in range(2)]
                RR=[I.axis(lc_s,lc,I.leg(y,x,i).T)@bc_in for i in range(2)]
                fix=(ns.index(c)-1,RL,RR)
            else:assert x==w and y==z
            W=sumterms(u,v,q,c if on else None,fix)
            for i,j in product(range(2),repeat=2):M[i][j]=M[i][j]-mm(mm(L[i],W),R[j]).mul(weight)
    return B0(np.concatenate([np.concatenate([g.c for g in row],axis=2) for row in M],axis=1),np.concatenate([np.concatenate([g.r for g in row],axis=2) for row in M],axis=1))
def raw(s,t,p,q):
    emb=basis(0,P.local(s,0));pr=basis(0,P.local(t,0)).T
    ds=emb.c.shape[1];dt=pr.c.shape[0]
    X=I.eye(2).kron(emb)
    cs={c:I.bmat(I.cv(P.local(s,0),P.N[0].index(c)))@X for c in P.N[0]}
    out=B0(np.zeros((64,dt,ds)))
    ids={r:patterns[:,[remote.index(v) for v in N0.nodes(r)[1:]]]@np.array([4,2,1]) for r in (p,q)}
    for i,(a,b,c) in enumerate(it.permutations(P.N[0],3)):
        D=B0(np.zeros(out.c.shape))
        for first,last in ((p,q),(q,p)):
            u=N0.midpoint(s,t,first,last)
            assert all(N0.gd(u,v)==2 for v in remote)
            # apply first to root input before expanding from 8 to 64 channels
            V1=mm(CK(s,u,first,b),cs[c]);V2=mm(CK(u,t,last,a)[ids[last]],V1[ids[first]])
            n=V2.c.shape[1]//2
            D=D+mm(pr,V2[:,:n,:ds]+V2[:,n:,ds:])
        out=out+D.mul(-P.signs(a,b,c))
        print('raw term',i,'radius',float(np.max(out.r)),flush=True)
    return out
def save(path,M):
    Path(path).write_text(json.dumps([list(M.c.shape),pack(M)],separators=(',',':'))+'\n')
def run(n,tag):
    a,b=cases[n];s,t=state(*a),state(*b)
    if tag=='b':s,t=t,s
    [(p,q)]=list(pair(s,t))
    M=raw(s,t,p,q)
    from checkchannel import pack_c
    F,R=pack_c(n,tag);err=abs(M.c[0]-F.astype(float)/2**50)
    assert np.all(err<=M.r[0]+R.astype(float)/2**50),(n,tag,err,M.r[0])
    save(f'all98/raw{n}{tag}.json',M)
    print('complete',n,tag, M.c.shape,'zero-channel discrepancy',err.max(),flush=True)
if __name__=='__main__':run(int(sys.argv[3]),sys.argv[4])
