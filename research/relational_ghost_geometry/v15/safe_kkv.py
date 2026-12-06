#!/usr/bin/env python3
"""Reachability-based K5 E, K, C(K), C(V), with open output and safe wall.
Local V6 transcription and V14 basis routines, not production equivalence proof.
"""
import sys,math,time,itertools as it,functools as ft,json
from pathlib import Path
import numpy as np
from scipy import sparse as sp
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'bqg_v14'))
import finite_kkv as F
P=F.P; G=('G',)*5; V=0; WALL=7

def modes(w=None):
    m=list(G);m[V]='free'
    if w is not None:m[w]='half'
    return tuple(m)
def dim(s,m):return math.prod(F.localbasis(v,P.local_spins(s,v),m[v]).shape[1] for v in P.VERT)
def add(dst,key,a):
    if key in dst:dst[key]+=a
    else:dst[key]=a.copy()
def lin(a,b,fac=1):
    out={k:x.copy() for k,x in a.items()}
    for k,x in b.items():add(out,k,fac*x)
    return out
def norm(s):return math.sqrt(sum(float(np.vdot(a,a).real) for a in s.values()))
def inner(a,b):return sum(np.vdot(a[k],b[k]) for k in a.keys()&b.keys())
@ft.lru_cache(None)
def B(v,s,mode):return F.localbasis(v,P.local_spins(s,v),mode)
@ft.lru_cache(None)
def vv(v,s,mode):
    x=P.local_spins(s,v);return F.block_local(v,x,x,mode,mode,(('V',v),))
@ft.lru_cache(maxsize=64)
def volmat(s,m):return F.kron([vv(V,s,m[V]) if v==V else sp.eye(B(v,s,m[v]).shape[1]) for v in P.VERT])
def volume(s,m):
    out={}
    for k,x in s.items():
        dims=tuple(B(v,k,m[v]).shape[1] for v in P.VERT)
        out[k]=(vv(V,k,m[V])@x.reshape(dims[0],-1)).reshape(x.shape)
    return out

def pack_aux(blocks,ni,no):
    Z=sp.csr_matrix((no,ni),dtype=complex)
    return sp.bmat([[blocks.get((i,j),Z) for j in range(2)] for i in range(2)],format='csr')
@ft.lru_cache(maxsize=64)
def hits(s,mi,mo,x,y):
    ni=dim(s,mi);edge=P.EIDX[tuple(sorted((x,y)))];si=s[edge];out={}
    for so in (si-1,si+1):
        if so<0:continue
        if so>WALL:raise RuntimeError(('unsafe wall',s,edge,so))
        t=list(s);t[edge]=so;t=tuple(t);no=dim(t,mo)
        if not no:continue
        blocks={}
        for i,j in it.product(range(2),repeat=2):
            L,R,r=P.hit_mats(si,so,x,y,i,j);ops=('H',x,y,si,so,i,j)
            ls=[F.block_local(v,P.local_spins(s,v),P.local_spins(t,v),mi[v],mo[v],(ops,) if v in (x,y) else ()) for v in P.VERT]
            if all(a.nnz for a in ls):blocks[i,j]=r*F.kron(ls)
        if blocks:out[t]=pack_aux(blocks,ni,no)
    return out
@ft.lru_cache(maxsize=48)
def cv(s,m,c):
    # exact delta form, valid because every intermediate hit is included.
    out={s:sp.kron(sp.eye(2),volmat(s,m),format='csr')}
    mid=list(m);mid[c]='half' if m[c]=='G' else 'free';mid=tuple(mid)
    for t,A in hits(s,m,mid,c,V).items():
        vol=sp.kron(sp.eye(2),volmat(t,mid),format='csr')
        for u,H in hits(t,mid,m,V,c).items():
            z=-(H@vol@A)
            if u in out:out[u]=out[u]+z
            else:out[u]=z
    return out
@ft.lru_cache(maxsize=48)
def loop(s,m,a,b):
    ni=dim(s,m);out={};edges=[(V,a),(a,b),(b,V)];ei=[P.EIDX[tuple(sorted(e))] for e in edges]
    for so in it.product(*[(s[k]-1,s[k]+1) for k in ei]):
        if min(so)<0:continue
        if max(so)>WALL:raise RuntimeError('unsafe wall')
        t=list(s)
        for k,z in zip(ei,so):t[k]=z
        t=tuple(t);no=dim(t,m)
        if not no:continue
        blocks={};amp=math.prod(math.sqrt((s[k]+1)/(z+1)) if x<y else math.sqrt((z+1)/(s[k]+1)) for (x,y),k,z in zip(edges,ei,so))
        for i,j in it.product(range(2),repeat=2):
            X=None
            for p,q in it.product(range(2),repeat=2):
                ops=[[] for _ in P.VERT]
                for (x,y),k,z,h,g in zip(edges,ei,so,(i,p,q),(p,q,j)):
                    op=('H',x,y,s[k],z,h,g);ops[x].append(op);ops[y].append(op)
                ls=[F.block_local(v,P.local_spins(s,v),P.local_spins(t,v),m[v],m[v],tuple(ops[v])) for v in P.VERT]
                if not all(x.nnz for x in ls):continue
                Y=amp*F.kron(ls);X=Y if X is None else X+Y
            if X is not None:blocks[i,j]=X
        if blocks:out[t]=pack_aux(blocks,ni,no)
    return out
@ft.lru_cache(maxsize=24)
def yloop(s,m,a,b):
    A=loop(s,m,a,b);BB=loop(s,m,b,a);out={k:x.copy() for k,x in A.items()}
    for k,x in BB.items():out[k]=out[k]-x if k in out else -x
    return out

def apply(fn,x,wanted=None):
    out={}
    for s,a in x.items():
        for t,M in fn(s).items():
            if wanted is not None and t not in wanted:continue
            if M.nnz:add(out,t,M@a)
    return {k:a for k,a in out.items() if np.any(a)}

def trlift(x):
    out={}
    for k,a in x.items():
        d,n=a.shape;z=np.zeros((2*d,2*n),complex);z[:d,:n]=a;z[d:,n:]=a;out[k]=z
    return out

def untrace(x):
    out={}
    for k,a in x.items():
        d,n=np.array(a.shape)//2;out[k]=a[:d,:n]+a[d:,n:]
    return out

def E(x,m,wanted=None):
    X=trlift(x);out={};cvs={};ys={}
    for sg,(_,a,b,c) in P.oriented_specs(V):
        ab=tuple(sorted((a,b)));ysign=1 if (a,b)==ab else -1
        if c not in cvs:cvs[c]=apply(lambda s:cv(s,m,c),X)
        if ab not in ys:ys[ab]=apply(lambda s:yloop(s,m,*ab),X)
        z=apply(lambda s:yloop(s,m,*ab),cvs[c],wanted)
        z2=apply(lambda s:cv(s,m,c),ys[ab],wanted)
        for k,v in untrace(lin(z,z2)).items():add(out,k,-.5j*sg*ysign*v)
    return out

def K(x,m,wanted=None):
    VX=volume(x,m);combined={s:np.concatenate((a,VX[s]),axis=1) for s,a in x.items()}
    z=E(combined,m,wanted);out={}
    for k,a in z.items():
        n=a.shape[1]//2;out[k]=volume({k:a[:,:n]},m)[k]-a[:,n:]
    return out

def CK(x,m,c,wanted=None,K0=None):
    assert m[c]=='G';mid=modes(c)
    def tobatch(x):return {s:np.concatenate(np.split(a,2,axis=0),axis=1) for s,a in x.items()}
    def toaux(x):return {s:np.concatenate(np.split(a,2,axis=1),axis=0) for s,a in x.items()}
    a=toaux(K(tobatch(x),m,wanted)) if K0 is None else K0
    hx=apply(lambda s:hits(s,m,mid,c,V),x)
    kw=None
    if wanted is not None:
        ei=P.EIDX[tuple(sorted((V,c)))];kw=set()
        for s in wanted:
            for j in (s[ei]-1,s[ei]+1):
                if j>=0:t=list(s);t[ei]=j;kw.add(tuple(t))
    kh=toaux(K(tobatch(hx),mid,kw));b=apply(lambda s:hits(s,mid,m,V,c),kh,wanted)
    return lin(a,b,-1)

def seed(s,kind):
    cs=[]
    for v in P.VERT:
        z=P.local_spins(s,v);ks=P.allowed_k2_t(*z)
        c=np.array([1,1j])/math.sqrt(2) if kind=='walsh' else np.eye(len(ks))[:,0]
        cs.append(F.localbasis(v,z,'G')@c if v==V else c)
    v=cs[0]
    for c in cs[1:]:v=np.kron(v,c)
    assert abs(np.linalg.norm(v)-1)<1e-12
    return {s:v.reshape(-1,1)}

def identity(x,m,c):
    mid=modes(c);h=apply(lambda s:hits(s,m,mid,c,V),x);y=apply(lambda s:hits(s,mid,m,V,c),h);return norm(lin(y,x,-1))

def go(kind='walsh',only=0):
    start=time.monotonic();m=modes();s=(1,)*10;x=seed(s,kind);X=trlift(x)
    es=E(x,m);print('E done',len(es),norm(es),time.monotonic()-start,flush=True)
    err=0.
    for t,a in es.items():
        b=F.localbasis(V,P.local_spins(t,V),'G');d0=B(V,t,'free').shape[1];z=a.reshape(d0,-1);err+=float(np.linalg.norm(z-b@(b.conj().T@z))**2)
    print('E gauss leakage',math.sqrt(err),flush=True);assert math.sqrt(err)<1e-10
    kk=K(x,m);print('K done',len(kk),norm(kk),time.monotonic()-start,flush=True)
    c=np.array([1,1j])/math.sqrt(2) if kind=='walsh' else np.array([1,0]);u=c
    for _ in range(4):u=np.kron(u,c)
    ref={};fn=HERE.parent/'bqg_v12'/f'node{V}_K_amplitudes.npz'
    with np.load(fn) as z:
        for i,t in enumerate(z['keys']):
            t=tuple(map(int,t));a=z[f'b{i}'][:,108:140]@u
            if np.any(a):
                b=F.localbasis(V,P.local_spins(t,V),'G');ref[t]=(b@a.reshape(b.shape[1],-1)).reshape(-1,1)
    kerr=norm(lin(kk,ref,-1));print('K reference error',kerr,flush=True);assert kerr<1e-9
    ids={};CV={};CKs={};report=dict(scope='Safe first legs; full KKV not yet evaluated',seed=kind,wall2=WALL,source=V,gauss_K_reference_error=kerr,E_gauss_leakage=math.sqrt(err),E_norm=norm(es),K_norm=norm(kk),legs=[])
    def save(): (HERE/f'{kind}_report.json').write_text(json.dumps(report,indent=2)+'\n')
    save()
    terms_all=[]
    for r in range(4):
        tri=tuple(c for i,c in enumerate(P.NEIG[V]) if i!=r)
        for a,b,c in it.permutations(tri):
            sg=(-1)**(r+sum(p>q for i,p in enumerate((a,b,c)) for q in (a,b,c)[i+1:]))
            terms_all.append((sg,a,b,c))
    terms_eval=terms_all[:only] if only else terms_all
    needed_A={a for sg,a,b,c in terms_eval};needed_C={c for sg,a,b,c in terms_eval}
    for c in sorted(needed_A|needed_C):
        ids[c]=identity(X,m,c);assert ids[c]<1e-10
        CV[c]=apply(lambda s:cv(s,m,c),X)
        if c in needed_A:CKs[c]=CK(X,m,c,K0=trlift(kk))
        row=dict(edge=c,identity_error=ids[c],CV_norm=norm(CV[c]),CK_norm=norm(CKs[c]) if c in CKs else None,CV_blocks=len(CV[c]),CK_blocks=len(CKs[c]) if c in CKs else None)
        print('leg',row,'seconds',time.monotonic()-start,flush=True)
        report['legs'].append(row);save()
    rows=[];raw=0j
    for sg,a,b,c in terms_eval:
        print('start term',a,b,c,flush=True)
        y=CK(CV[c],m,b,set(CKs[a]));z=-inner(CKs[a],y);raw+=sg*z;rows.append(dict(edges=[a,b,c],sign=sg,re=z.real,im=z.imag));report.update(terms=rows,partial_raw=[raw.real,raw.imag],scope='Safe selected KKV diagonal elements, not full open output or physical kernel');save();print('term',a,b,c,z,'elapsed',time.monotonic()-start,flush=True)
    if only:return
    report.update(scope='Safe single-seed diagonal KKV matrix element, all 24 terms; not open output or physical kernel',raw=[raw.real,raw.imag],S_expectation=raw.imag,H_expectation=-2/3*inner(x,es).real-32/9*raw.imag);save()
if __name__=='__main__':
    import argparse;p=argparse.ArgumentParser();p.add_argument('--kind',default='walsh',choices=['walsh','k0']);p.add_argument('--only',type=int,default=0);p.add_argument('--wall2',type=int,default=7);a=p.parse_args();WALL=a.wall2;go(a.kind,a.only)
