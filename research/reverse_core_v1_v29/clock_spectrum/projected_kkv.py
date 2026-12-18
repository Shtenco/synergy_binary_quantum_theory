"""V12 CK contraction without constructing the magnetically enlarged endpoint matrix.
Algebraically identical to interval_b.raw, no amplitude pruning.
Uses root projection before tensoring spectator factors.
"""
import sys,itertools as it,math,functools as ft,json,time
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,sys.argv[1])
import interval_b as I,parallel_B as N,numpy as np
P=I.P
def rootdim(s):return N.dim(s,0)
def gdim(s):return N.gd(s,0)
def rootbasis(s):return I.eye(2).kron(I.basis(0,P.local(s,0)))
@ft.lru_cache(None)
def cks(s,t,q,c,mode,cv_axis=-1):
    # mode in: R includes C_v, L identity; mode out: L is singlet projection, R identity.
    ns=N.nodes(q);ds,dt=rootdim(s),rootdim(t)
    if mode=='in':
        R=I.bmat(I.cv(P.local(s,0),cv_axis))@rootbasis(s);L=I.eye(2*dt)
    else:
        assert mode=='out';R=I.eye(2*ds);L=rootbasis(t).T
    LL=[L[:,i*dt:(i+1)*dt] for i in range(2)]
    RR=[R[i*ds:(i+1)*ds,:] for i in range(2)]
    l,r=L.c.shape[0],R.c.shape[1]
    A=I.zeros(l*math.prod(N.gd(t,v) for v in ns[1:]),r*math.prod(N.gd(s,v) for v in ns[1:]))
    for src,rem in I.term_K(s,t,q):
        a=LL[0]@src@RR[0]+LL[1]@src@RR[1]
        A=A+a.kron(I.kron(rem))
    k=P.edge(0,c);x=s[k];w=t[k];leg=P.N[0].index(c)
    for y in (x-1,x+1):
        if y<0:continue
        u=N.replace(s,k,y)
        for z in (w-1,w+1):
            if z<0:continue
            v=N.replace(t,k,z)
            if not N.valid(u,v,q):continue
            weight=I.C.I(F((y+1)*(z+1),(x+1)*(w+1))).sqrt()
            L0=[I.axis(P.local(v,0),leg,I.leg(z,w,i)) for i in range(2)]
            R0=[I.axis(P.local(s,0),leg,I.leg(y,x,i).T) for i in range(2)]
            # Factor sum over the fundamental indices exactly before tensor product.
            lp=LL[0]@L0[0]+LL[1]@L0[1];rp=R0[0]@RR[0]+R0[1]@RR[1]
            on=c in ns
            if on:
                lc=P.N[c].index(0);lc_s=P.local(s,c);lc_v=P.local(v,c)
                bc_in=I.basis(c,lc_s);bc_out=I.basis(c,P.local(t,c))
                RL=[bc_out.T@I.axis(lc_v,lc,I.leg(z,w,i)) for i in range(2)]
                RF=[I.axis(lc_s,lc,I.leg(y,x,i).T)@bc_in for i in range(2)]
            else:assert x==w and y==z
            for src,rem0 in I.term_K(u,v,q,free=c if on else None):
                rem=rem0.copy()
                if on:
                    ix=ns.index(c)-1;rem[ix]=RL[0]@rem[ix]@RF[0]+RL[1]@rem[ix]@RF[1]
                A=A-((lp@src@rp).kron(I.kron(rem))).mul(weight)
    return A
def apply(M,active,union,s,t,X,ds0,dt0):
    ds=(ds0,)+tuple(N.gd(s,v) for v in union[1:]);dt=(dt0,)+tuple(N.gd(t,v) for v in union[1:])
    ix=[union.index(v) for v in active];rest=[i for i in range(len(ds)) if i not in ix];order=ix+rest
    assert all(ds[i]==dt[i] for i in rest)
    n=X.c.shape[1];XX=X.reshape(ds+(n,)).transpose(order+[len(ds)]).reshape(math.prod(ds[i] for i in ix),-1)
    YY=M@XX
    return YY.reshape(tuple(dt[i] for i in order)+(n,)).transpose(list(np.argsort(order))+[len(ds)]).reshape(math.prod(dt),n)
def raw(s,t,q1,q2,union):
    ds=math.prod(N.gd(s,v) for v in union);dt=math.prod(N.gd(t,v) for v in union)
    X=I.eye(2*ds);out=I.zeros(dt,ds)
    for i,(a,b,c) in enumerate(it.permutations(P.N[0],3)):
        D=I.zeros(dt,ds)
        for first,last in ((q1,q2),(q2,q1)):
            u=N.midpoint(s,t,first,last)
            if not all(N.gd(u,v) for v in union[1:]):continue
            v1=apply(cks(s,u,first,b,'in',P.N[0].index(c)),N.nodes(first),union,s,u,X,2*gdim(s),2*rootdim(u))
            v2=apply(cks(u,t,last,a,'out'),N.nodes(last),union,u,t,v1,2*rootdim(u),2*gdim(t))
            D=D+v2[:dt,:ds]+v2[dt:,ds:]
        out=out+D.mul(-P.signs(a,b,c))
        print('term',i,'radius',float(np.max(out.r)),flush=True)
    return out
def run(i,kind='private'):
    if kind=='second':
        data=json.loads(Path('second_private.json').read_text());row,t,s,(j,k),a,b=data[i]
    else:
        data=json.loads(Path('private_kkv.json').read_text());row,s,t,(j,k),a,b=data[i]
    fn=f'projected_{kind}_{i}.json' if kind=='second' else f'projected_{i}.json'
    s,t=tuple(map(int,s)),tuple(map(int,t));qs=list(it.combinations((1,2,4,8),2));q1,q2=qs[j],qs[k]
    union=tuple(sorted(set(N.nodes(q1))|set(N.nodes(q2))))
    print('candidate',i,'row',row,'shape',b,a,flush=True)
    L=raw(s,t,q1,q2,union);R=raw(t,s,q1,q2,union);A=(L-R.T).mul(F(8 if j==k else 16,9))
    assert A.c.shape==(b,a)
    out=dict(index=i,row=row,source=''.join(map(str,s)),target=''.join(map(str,t)),squares=[q1,q2],shape=[b,a],center=A.c.tolist(),radius=A.r.tolist())
    Path(fn).write_text(json.dumps(out,separators=(',',':'))+'\n')
    if b<=a:
        Y=I.B(np.linalg.pinv(A.c));E=I.eye(b)-A@Y
        n2=lambda z:F(z.normbound())*F(z.T.normbound())
        print('numeric minimum',np.linalg.svd(A.c,compute_uv=False)[-1],'defect squared',float(n2(E)),flush=True)
        for low in map(F,('1/16','1/100','1/1000','1/1000000')):
            if n2(E)<F(1,10**8) and low**2*n2(Y)<F(9999,10000)**2:
                out.update(sigma_lower=str(low),right_inverse=Y.c.tolist(),defect_squared_upper=str(n2(E)))
                Path(fn).write_text(json.dumps(out,separators=(',',':'))+'\n')
                print('CERTIFIED',low,flush=True);break
if __name__=='__main__':run(int(sys.argv[2]),sys.argv[3] if len(sys.argv)>3 else 'private')
