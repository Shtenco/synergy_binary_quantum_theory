"""V12 interval reconstruction of V11 intersecting-square B/i.
Exact 112-bit dyadic input intervals; IEEE-754 binary64 midpoint-radius
arithmetic with outward bounds. Matmul uses the conservative dot-product
error bound for binary64 operations (including FMA), no fast-math or FTZ.
No numerical small-term deletion. K/i and L (with minus from i*i) real.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import itertools as it, functools as ft, math, time,json
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
import certify_unique as C
import parallel_B as N
P=N.P; H=Path(__file__).parent
U=2.**-53; TINY=np.finfo(float).tiny

def up(x):return np.nextafter(x,np.inf)
def gamma(n):
    # strictly larger than gamma_{2n+4}; allows all sums/products and underflow.
    return 8*(n+2)*U

def boundprod(a,b):
    z=a@b; n=a.shape[1]; return up(up(z*(1+gamma(n)))+(n+2)*TINY)
class B:
    def __init__(self,c,r=0):
        self.c=np.asarray(c,dtype=float);self.r=np.broadcast_to(np.asarray(r,dtype=float),self.c.shape).copy()
        assert np.all(np.isfinite(self.c)) and np.all(np.isfinite(self.r)) and np.all(self.r>=0)
    def __add__(a,b):
        c=a.c+b.c;r=up(up(a.r+b.r)+up(U*(abs(a.c)+abs(b.c))*(1+8*U)+TINY));return B(c,r)
    def __neg__(a):return B(-a.c,a.r)
    def __sub__(a,b):return a+-b
    def __matmul__(a,b):
        n=a.c.shape[1];c=a.c@b.c;ac,bc=abs(a.c),abs(b.c)
        r=up(up(boundprod(ac,b.r)+boundprod(a.r,bc))+boundprod(a.r,b.r))
        r=up(r+up(gamma(n)*boundprod(ac,bc)+(n+2)*TINY));return B(c,r)
    def mul(a,b):
        if not isinstance(b,B):b=scalar(b)
        c=a.c*b.c;err=up(up(abs(a.c)*b.r)+up(a.r*abs(b.c)))
        err=up(err+up(a.r*b.r));err=up(err+up(abs(c)*(4*U)+TINY));return B(c,err)
    def kron(a,b):
        c=np.kron(a.c,b.c);r=up(up(np.kron(abs(a.c),b.r))+up(np.kron(a.r,abs(b.c))))
        r=up(r+up(np.kron(a.r,b.r)));r=up(r+up(abs(c)*(4*U)+TINY));return B(c,r)
    @property
    def T(a):return B(a.c.T,a.r.T)
    def reshape(a,*sh):return B(a.c.reshape(*sh),a.r.reshape(*sh))
    def transpose(a,order):return B(a.c.transpose(order),a.r.transpose(order))
    def __getitem__(a,k):return B(a.c[k],a.r[k])
    def normbound(a):return float(up(np.max(up(np.sum(up(abs(a.c)+a.r),axis=1)*(1+gamma(a.c.shape[1]))))))
def zeros(a,b):return B(np.zeros((a,b)))
def eye(n):return B(np.eye(n))
def scalar(x):
    if not isinstance(x,C.I):x=C.I(x)
    # Exact conversion via Fraction, then expand by one representable value.
    lo=np.nextafter(float(Fr(x.l,C.SCALE)),-np.inf);hi=np.nextafter(float(Fr(x.h,C.SCALE)),np.inf)
    mid=float(Fr(x.l+x.h,2*C.SCALE));r=up(max(up(mid-lo),up(hi-mid)));return B(mid,r)
def fromI(M):
    c=np.empty(M.shape);r=np.empty(M.shape)
    for ix in np.ndindex(M.shape):
        a=scalar(M[ix]);c[ix]=a.c;r[ix]=a.r
    return B(c,r)
def bmat(A):return B(np.block([[x.c for x in r] for r in A]),np.block([[x.r for x in r] for r in A]))
def kron(xs):
    z=eye(1)
    for a in xs:z=z.kron(a)
    return z
@ft.lru_cache(None)
def basis(v,s,J=0,M=0):
    cols=C.basis(v,s,J,M);ix=list(it.product(*[range(x,-x-1,-2) for x in s]));return fromI(np.array([[c.get(k,C.Z0) for c in cols] for k in ix],dtype=object))
@ft.lru_cache(None)
def vol(s):
    d=math.prod(x+1 for x in s);z=zeros(d,d)
    # scalar SU(2) volume commutes with total angular momentum; same matrix
    # in each magnetic component of the fixed coupled basis.
    for J in range(sum(s)%2,sum(s)+1,2):
        if not C.labs(s,J):continue
        V=fromI(C.volume(s,J,J))
        for M in range(-J,J+1,2):
            U=basis(0,s,J,M);z=z+U@V@U.T
    err=np.linalg.norm(z.c-N.vol(s).real);assert err<1e-8,(s,err)
    return z
@ft.lru_cache(None)
def leg(s,t,i):
    return fromI(np.array([[C.cgI(s,1,t,m,1-2*i,n) for m in range(s,-s-1,-2)] for n in range(t,-t-1,-2)],dtype=object))
def axis(s,l,A):return kron([A if i==l else eye(x+1) for i,x in enumerate(s)])
@ft.lru_cache(None)
def cv(s,l):
    V=vol(s);d=V.c.shape[0];out=[[V if i==j else zeros(d,d) for j in range(2)] for i in range(2)];x=s[l]
    for y in (x-1,x+1):
        if y<0:continue
        t=list(s);t[l]=y;t=tuple(t);L=[axis(t,l,leg(y,x,i)) for i in range(2)];W=vol(t)
        for i,j in it.product(range(2),repeat=2):out[i][j]=out[i][j]-(L[i]@W@L[j].T).mul(Fr(y+1,x+1))
    return out
@ft.lru_cache(None)
def localmat(v,s,ops):
    z=[eye(x+1) for x in s];ss=list(s)
    for x,y,si,so,i,j in ops:
        l=P.N[v].index(y if x==v else x);assert ss[l]==si
        z[l]=(leg(si,so,i if v==x else j) if x<y else leg(so,si,j if v==y else i).T)@z[l];ss[l]=so
    return kron(z)
@ft.lru_cache(None)
def term_K(s,t,q,free=None):
    ns=N.nodes(q);ls={v:P.local(s,v) for v in ns};lt={v:P.local(t,v) for v in ns};vs,vt=vol(ls[0]),vol(lt[0]);ci=[[zeros(vs.c.shape[0],vs.c.shape[0]) for j in range(2)] for i in range(2)];co=[[zeros(vt.c.shape[0],vt.c.shape[0]) for j in range(2)] for i in range(2)]
    for c in P.N[0]:
        if c not in q:
            sg=P.signs(*q,c);l=P.N[0].index(c);a,b=cv(ls[0],l),cv(lt[0],l)
            for i,j in it.product(range(2),repeat=2):ci[i][j]=ci[i][j]+a[i][j].mul(sg);co[i][j]=co[i][j]+b[i][j].mul(sg)
    result=[]
    for sg,path in [(1,(0,q[0],q[0]^q[1],q[1],0)),(-1,(0,q[1],q[0]^q[1],q[0],0))]:
        ed=list(zip(path,path[1:]));a=Fr(1)
        for x,y in ed:
            k=P.edge(x,y);a*=Fr(s[k]+1,t[k]+1) if x<y else Fr(t[k]+1,s[k]+1)
        weight=C.I(a).sqrt()*C.I(Fr(-sg,2))
        for idx in it.product(range(2),repeat=5):
            ops={v:[] for v in ns}
            for (x,y),i,j in zip(ed,idx[:-1],idx[1:]):
                k=P.edge(x,y);o=(x,y,s[k],t[k],i,j);ops[x].append(o);ops[y].append(o)
            l0=localmat(0,ls[0],tuple(ops[0]));i,j=idx[0],idx[-1];src=l0@ci[j][i]+co[j][i]@l0;src=(vt@src-src@vs).mul(weight)
            rem=[]
            for v in ns[1:]:
                R=localmat(v,ls[v],tuple(ops[v]));R=basis(v,lt[v]).T@R@basis(v,ls[v]) if v!=free else R;rem.append(R)
            result.append((src,rem))
    return result
@ft.lru_cache(None)
def K(s,t,q):
    ns=N.nodes(q);z=zeros(math.prod(N.dim(t,v) for v in ns),math.prod(N.dim(s,v) for v in ns))
    for src,rem in term_K(s,t,q):z=z+src.kron(kron(rem))
    return z
@ft.lru_cache(None)
def CK(s,t,q,c):
    assert N.valid(s,t,q);ns=N.nodes(q);k=P.edge(0,c);x=s[k];w=t[k];l=P.N[0].index(c);ls=P.local(s,0);D=K(s,t,q);A=[[D if i==j else zeros(*D.c.shape) for j in range(2)] for i in range(2)]
    for y in (x-1,x+1):
        if y<0:continue
        u=N.replace(s,k,y)
        for z in (w-1,w+1):
            if z<0:continue
            v=N.replace(t,k,z)
            if not N.valid(u,v,q):continue
            weight=C.I(Fr((y+1)*(z+1),(x+1)*(w+1))).sqrt();L=[axis(P.local(v,0),l,leg(z,w,i)) for i in range(2)];R=[axis(ls,l,leg(y,x,j).T) for j in range(2)];on=c in ns
            if on:
                lc=P.N[c].index(0);lc_s=P.local(s,c);lc_v=P.local(v,c);bc_in=basis(c,lc_s);bc_out=basis(c,P.local(t,c));RL=[bc_out.T@axis(lc_v,lc,leg(z,w,i)) for i in range(2)];RR=[axis(lc_s,lc,leg(y,x,i).T)@bc_in for i in range(2)]
            else:assert x==w and y==z
            for src,rem0 in term_K(u,v,q,free=c if on else None):
                rem=rem0.copy()
                if on:
                    ix=ns.index(c)-1;rem[ix]=RL[0]@rem[ix]@RR[0]+RL[1]@rem[ix]@RR[1]
                Rprod=kron(rem)
                for i,j in it.product(range(2),repeat=2):A[i][j]=A[i][j]-(L[i]@src@R[j]).kron(Rprod).mul(weight)
    out=bmat(A);return out

def apply(M,active,union,s,t,X):
    ds=(2,)+tuple(N.dim(s,v) for v in union);dt=(2,)+tuple(N.dim(t,v) for v in union);ix=[0]+[1+union.index(v) for v in active];rest=[i for i in range(len(ds)) if i not in ix];order=ix+rest;assert all(ds[i]==dt[i] for i in rest);n=X.c.shape[1]
    XX=X.reshape(ds+(n,)).transpose(order+[len(ds)]).reshape(math.prod(ds[i] for i in ix),-1);YY=M@XX
    return YY.reshape(tuple(dt[i] for i in order)+(n,)).transpose(list(np.argsort(order))+[len(ds)]).reshape(math.prod(dt),n)
def raw(s,t,q1,q2,union):
    ds=math.prod(N.gd(s,v) for v in union);dt=math.prod(N.gd(t,v) for v in union);emb=basis(0,P.local(s,0)).kron(eye(math.prod(N.gd(s,v) for v in union[1:])));pr=basis(0,P.local(t,0)).T.kron(eye(math.prod(N.gd(t,v) for v in union[1:])));X=eye(2).kron(emb);cs={};out=zeros(dt,ds)
    for c in P.N[0]:cs[c]=apply(bmat(cv(P.local(s,0),P.N[0].index(c))),(0,),union,s,s,X)
    for i,(a,b,c) in enumerate(it.permutations(P.N[0],3)):
        D=zeros(dt,ds)
        for first,last in ((q1,q2),(q2,q1)):
            u=N.midpoint(s,t,first,last)
            if not all(N.gd(u,v) for v in union[1:]):continue
            v1=apply(CK(s,u,first,b),N.nodes(first),union,s,u,cs[c]);v2=apply(CK(u,t,last,a),N.nodes(last),union,u,t,v1);n=v2.c.shape[0]//2;D=D+pr@(v2[:n,:ds]+v2[n:,ds:])
        out=out+D.mul(-P.signs(a,b,c)) # K/i twice gives i*i=-1
        print('raw term',i,'radius',float(np.max(out.r)),flush=True)
    return out

def main():
    start=time.monotonic();j=json.loads((H/'parallel_B_results.json').read_text());s,t=tuple(j['s']),tuple(j['t']);q1,q2=tuple(j['q1']),tuple(j['q2']);union=tuple(j['active']);L=raw(s,t,q1,q2,union);print('forward done',time.monotonic()-start,flush=True);R=raw(t,s,q1,q2,union);A=(L-R.T).mul(Fr(16,9));old=np.load(H/'parallel_B_block.npz')['B'].imag;reg=float(np.linalg.norm(A.c-old));print('reg',reg,'rad',float(np.max(A.r)),flush=True);assert reg<1e-9
    Y=B(np.linalg.inv(A.c));D=eye(64)-Y@A;err=D.normbound();yn=Y.normbound();lower=float(np.nextafter((1-err)/yn,-np.inf));assert err<1 and lower>0,(err,lower)
    np.savez_compressed(H/'kkv_interval_matrix.npz',center=A.c,radius=A.r,left_inverse=Y.c,defect_center=D.c,defect_radius=D.r)
    out=dict(scope=__doc__,shape=list(A.c.shape),rank=64,defect_upper=err,infinity_lower=lower,entry_radius_max=float(np.max(A.r)),numeric_regression_fro=reg,seconds=time.monotonic()-start,assumptions='IEEE-754 nearest binary64 elementary arithmetic and ordinary dot-product rounding (no unsafe fast-math/flush-to-zero); conditional on V11 fixed-Q4 candidate, not physical HDA.')
    (H/'kkv_interval_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':main()
