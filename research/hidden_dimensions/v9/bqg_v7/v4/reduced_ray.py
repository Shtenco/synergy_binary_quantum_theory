"""Reduced J=0,1/2 calculation of the frozen square-spur E block.
Independent numerical recoupling using fixed-M tridiagonal pair Casimirs.
All magnetic components retained in the required total-J subspaces.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys, math, itertools as it, functools as ft, json, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh_tridiagonal
H=Path(__file__).resolve().parent
D=H.parent/'bqg_hd_v3'
if not D.exists(): D=H/'deps'/'bqg_hd_v3'
sys.path.insert(0,str(D/'deps/bqg_work59/bqg_v55'))
import factor_open as F
P=F.P
@ft.lru_cache(None)
def pairvec(a,b,k,p):
    # descending m1, one-dimensional fixed total-magnetic slice
    x=np.arange(a,-a-1,-2); y=p-x; mask=(abs(y)<=b)&((b-y)%2==0); x=x[mask];y=y[mask]
    if len(x)==0 or abs(p)>k or k<abs(a-b) or k>a+b or (a+b-k)%2: return np.zeros((a+1,b+1))
    A,B=a/2,b/2; X,Y=x/2,y/2
    diag=A*(A+1)+B*(B+1)+2*X*Y
    off=np.sqrt((A+X[:-1])*(A-X[:-1]+1)*(B-Y[:-1])*(B+Y[:-1]+1))
    first=max(abs(a-b),abs(p)); idx=(k-first)//2
    if len(x)==1: v=np.ones(1)
    else: _, vv=eigh_tridiagonal(diag,off,select='i',select_range=(idx,idx));v=vv[:,0]
    if v[0]<0:v=-v
    z=np.zeros((a+1,b+1));z[(a-x)//2,(b-y)//2]=v
    return z
@ft.lru_cache(None)
def coupled(s,J,M):
    a,b,c,d=s; out=[]
    for l in range(abs(c-d),c+d+1,2):
        for k in range(max(abs(a-b),abs(l-J)),min(a+b,l+J)+1):
            if (a+b-k)%2 or (k+l-J)%2 or abs(k-l)>J or k+l<J:continue
            z=np.zeros(tuple(x+1 for x in s))
            for p in range(-k,k+1,2):
                q=M-p
                if abs(q)>l or (l-q)%2:continue
                z+=P.cg(k,l,J,p,q,M)*np.einsum('ij,kl->ijkl',pairvec(a,b,k,p),pairvec(c,d,l,q))
            out.append((k,l,z))
    out.sort(key=lambda x:(x[0],x[1]));return np.stack([x[2] for x in out],axis=-1)
def axis(z,l,a):
    x=np.moveaxis(z,l,0);v=a@x.reshape(x.shape[0],-1);return np.moveaxis(v.reshape((a.shape[0],)+x.shape[1:]),0,l)
@ft.lru_cache(None)
def sing(v,s):
    z=coupled(s,0,0).astype(complex)
    for l,w in enumerate(P.N[v]):
        if w<v:z=axis(z,l,sp.csr_matrix(P.ep(s[l])))
    return z
@ft.lru_cache(None)
def sm(s):return tuple(sp.csr_matrix(a) for a in P.sm(s))
def qapply(s,z):
    out=np.zeros(z.shape,complex)
    for r in range(4):
        tri=[i for i in range(4) if i!=r]
        for p in it.permutations(range(3)):
            x=z
            for i,l in enumerate(tri):x=axis(x,l,sm(s[l])[p[i]])
            out+=(-1)**(r+1+sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)))*x/4
    return out
@ft.lru_cache(None)
def volume_reduced(s,J,M):
    C=coupled(s,J,M); c=C.reshape(-1,C.shape[-1]); Q=c.T@qapply(s,C).reshape(c.shape); Q=(Q+Q.conj().T)/2
    ev,u=np.linalg.eigh(Q);tol=1000*np.finfo(float).eps*max(1,np.max(abs(ev)))*math.prod(x+1 for x in s)
    V=(u*np.where(abs(ev)>tol,np.sqrt(abs(ev)),0))@u.conj().T
    return c,V
@ft.lru_cache(None)
def leg(s,t,i):
    # Exact spin-1/2 CG formula (Condon-Shortley).
    m=np.arange(s,-s-1,-2);n=m+1-2*i; valid=abs(n)<=t
    z=np.zeros((t+1,s+1));
    if t==s+1: val=np.sqrt((s+ (1-2*i)*m+2)/(2*(s+1)))
    elif t==s-1: val=(-1 if i==0 else 1)*np.sqrt((s-(1-2*i)*m)/(2*(s+1)))
    else:raise ValueError((s,t))
    z[(t-n[valid])//2,np.arange(s+1)[valid]]=val[valid]
    return sp.csr_matrix(z)
@ft.lru_cache(None)
def cvsing(s,l):
    z=sing(0,s);d=z.shape[-1];out=np.zeros((2,2)+z.shape,complex)
    c,V=volume_reduced(s,0,0); vv=(c@V).reshape(z.shape)
    for i in range(2):out[i,i]=vv
    x=s[l]
    for y in (x-1,x+1):
        if y<0:continue
        t=list(s);t[l]=y;t=tuple(t)
        for j in range(2):
            z1=axis(z,l,leg(y,x,j).T);c,V=volume_reduced(t,1,2*j-1); z2=z1.reshape(-1,d);coeff=c.T@z2
            assert np.linalg.norm(z2-c@coeff)<1e-9, (s,l,j,np.linalg.norm(z2-c@coeff))
            vz=(c@(V@coeff)).reshape(z1.shape)
            for i in range(2):out[i,j]-=(y+1)/(x+1)*axis(vz,l,leg(y,x,i))
    return out

def move(v,z,s,ops):
    ss=list(s)
    for x,y,si,so,i,j in ops:
        l=P.N[v].index(y if x==v else x);assert ss[l]==si
        a=leg(si,so,i if v==x else j) if x<y else leg(so,si,j if v==y else i).T
        z=axis(z,l,a);ss[l]=so
    return z

def project(b,z):return b.reshape(-1,b.shape[-1]).conj().T@z.reshape(-1,z.shape[-1])
def block(s,t,a,b):
    nodes=tuple(sorted((0,a,b,a^b)));ls={v:P.local(s,v) for v in nodes};lt={v:P.local(t,v) for v in nodes};bi={v:sing(v,ls[v]) for v in nodes};bo={v:sing(v,lt[v]) for v in nodes}
    ci=sum(F.signs(a,b,c)*cvsing(ls[0],P.N[0].index(c)) for c in P.N[0] if c not in (a,b));co=sum(F.signs(a,b,c)*cvsing(lt[0],P.N[0].index(c)) for c in P.N[0] if c not in (a,b));out=np.zeros((math.prod(x.shape[-1] for x in bo.values()),math.prod(x.shape[-1] for x in bi.values())),complex)
    for orient,path in [(1,(0,a,a^b,b,0)),(-1,(0,b,a^b,a,0))]:
        ed=list(zip(path,path[1:]));amp=math.prod(math.sqrt((s[P.edge(x,y)]+1)/(t[P.edge(x,y)]+1) if x<y else (t[P.edge(x,y)]+1)/(s[P.edge(x,y)]+1)) for x,y in ed)
        for idx in it.product(range(2),repeat=5):
            ops={v:[] for v in nodes}
            for (x,y),i,j in zip(ed,idx[:-1],idx[1:]):
                k=P.edge(x,y);o=(x,y,s[k],t[k],i,j);ops[x].append(o);ops[y].append(o)
            i,j=idx[0],idx[-1];src=project(bo[0],move(0,ci[j,i],ls[0],ops[0]))+project(co[i,j],move(0,bi[0],ls[0],ops[0]));z=src
            for v in nodes[1:]:z=np.kron(z,project(bo[v],move(v,bi[v],ls[v],ops[v])))
            out+=-.5j*orient*amp*z
    return -2*out/3
Q=(1,2);edges=[P.edge(x,y) for x,y in [(0,1),(1,3),(3,2),(2,0)]]
def spin(m):
    return tuple(m if e in edges else 1 for e in range(32))
def clear():
    for f in [pairvec,coupled,sing,sm,volume_reduced,cvsing,leg,P.cg]:f.cache_clear()
def main():
    start=time.time();old=np.load(D/'spin_ray_matrices.npz'); tests=[]
    for m in (2,4,6,8,10):
        lo=block(spin(m-1),spin(m),*Q); hi=block(spin(m+1),spin(m),*Q)
        err=max(np.linalg.norm(lo-old['lo'+str(m)]),np.linalg.norm(hi-old['hi'+str(m)]));print('regression',m,err,flush=True);assert err<1e-8
        tests.append({'m':m,'max_fro_error':float(err)});clear()
    # Reuse old amplitudes and only calculate new shells.
    ms=list(range(2,11,2)); matrices={k:old[k] for k in old.files}; rows=[]
    for m in list(range(12,42,2))+[48,64,96,128]:
        lo=block(spin(m-1),spin(m),*Q);hi=block(spin(m+1),spin(m),*Q);M=-np.linalg.solve(hi,lo); off=np.linalg.norm(M-np.diag(np.diag(M)));d=np.diag(M).real
        row={'m':m,'min_upper_sv':float(np.linalg.svd(hi,compute_uv=False)[-1]),'offdiag':float(off),'transfer_diagonal':d.tolist(),'residual':float(np.linalg.norm(hi@M+lo)),'elapsed':time.time()-start};rows.append(row);matrices.update({'lo'+str(m):lo,'hi'+str(m):hi,'M'+str(m):M});print(json.dumps(row),flush=True);clear()
        (H/'ray_reduced_results.json').write_text(json.dumps({'regression':tests,'rows':rows},indent=2)+'\n');np.savez_compressed(H/'ray_reduced_matrices.npz',**matrices)
if __name__=='__main__':main()
