#!/usr/bin/env python3
"""Open-output charged C(K) leg; K5, one source edge, 32 fixed j=1/2 inputs.
Uses the V6 local transcription, optionally checks V12 Gauss amplitudes; not production CI.
"""
import functools as F,itertools as I,math,json,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
sys.path.insert(0,str(ROOT/('bqg_v6' if (ROOT/'bqg_v6').is_dir() else 'v6')))
import pw_core as P
from mixed_spin import expanded_steps
@F.lru_cache(None)
def labels(s,J):
    return [(a,b) for a in range(abs(s[0]-s[1]),s[0]+s[1]+1,2) for b in range(abs(s[2]-s[3]),s[2]+s[3]+1,2) if abs(a-b)<=J<=a+b and (a+b-J)%2==0]
@F.lru_cache(None)
def basis(v,s,J,M):
    cols=[]; ds=tuple(x+1 for x in s)
    for a,b in labels(s,J):
        if J==0:T=P.oriented_intertwiner(v,s,a)
        else:
            T=np.zeros(ds,complex);ms=[P.m2vals_t(x) for x in s]
            for idx in I.product(*map(range,ds)):
                r=[ms[k][idx[k]] for k in range(4)];u=r[0]+r[1];w=r[2]+r[3]
                if u+w==M and abs(u)<=a and abs(w)<=b:
                    T[idx]=P.cg2(s[0],s[1],a,r[0],r[1],u)*P.cg2(s[2],s[3],b,r[2],r[3],w)*P.cg2(a,b,J,u,w,M)
            for l,w in enumerate(P.NEIG[v]):
                if w<v:T=P.apply_axis_np(T,l,P.epsilon_j(s[l]))
        cols.append(T.ravel())
    B=np.stack(cols,axis=1) if cols else np.zeros((math.prod(ds),0),complex)
    assert np.linalg.norm(B.conj().T@B-np.eye(len(cols)))<1e-10
    return B
@F.lru_cache(None)
def vol(v,s,q):
    B=basis(v,s,*q);ds=tuple(x+1 for x in s)
    VB=np.stack([P.apply_volume_tensor_oriented(x.reshape(ds),s,v).ravel() for x in B.T],axis=1) if B.shape[1] else B
    V=B.conj().T@VB;assert np.linalg.norm(VB-B@V)<1e-10
    return V
def kron(xs):return np.einsum('ai,bj,ck,dl,em->abcdeijklm',*xs,optimize=False).reshape(math.prod(x.shape[0] for x in xs),math.prod(x.shape[1] for x in xs))
def vk(s,q,v):return kron([vol(u,P.local_spins(s,u),q[u]) if u==v else np.eye(len(labels(P.local_spins(s,u),q[u][0]))) for u in P.VERT])
@F.lru_cache(None)
def proj(v,s,qi,qo,ops):
    B=basis(v,s,*qi);cols=[];ls=list(s)
    for col in B.T:
        T=col.reshape(tuple(x+1 for x in s));ls=list(s)
        for op in ops:
            if op[0]=='V':T=P.apply_volume_tensor_oriented(T,tuple(ls),v)
            else:
                _,x,y,si,so,i,j=op;other=y if v==x else x;l=P.LEGIDX[v,other];assert ls[l]==si
                L,R,_=P.hit_mats(si,so,x,y,i,j);T=P.apply_axis_np(T,l,L if v==min(x,y) else R);ls[l]=so
        cols.append(T.ravel())
    C=basis(v,tuple(ls),*qo)
    return C.conj().T@np.stack(cols,axis=1) if cols else np.zeros((C.shape[1],0),complex)
def add(d,k,a):
    if k in d:d[k]+=a
    else:d[k]=a.copy()
def norm2(d):return sum(float(np.vdot(a,a).real) for a in d.values())
def diff(a,b):return math.sqrt(sum(float(np.vdot(a.get(k,0)-b.get(k,0),a.get(k,0)-b.get(k,0)).real) for k in a.keys()|b.keys()))
def E(s0,q,v,c):
    out={};paths=0;ins=[P.local_spins(s0,u) for u in P.VERT]
    for sign,spec in P.oriented_specs(v):
        for coef,seq0 in P.T_sequences(*spec):
            for seq,pref in [(seq0,-.5j*sign*coef),(P.adjoint_sequence(seq0),.5j*sign*coef)]:
                for steps in expanded_steps(seq):
                    ops=[[] for _ in P.VERT];s=list(s0)
                    def rec(n,amp):
                        nonlocal paths
                        if n==len(steps):
                            vv=[proj(u,ins[u],q[u],q[u],tuple(ops[u])) for u in P.VERT]
                            if any(not a.size or not np.any(a) for a in vv):return
                            add(out,tuple(s),amp*kron(vv));paths+=1;return
                        op=steps[n]
                        if op[0]=='V':u=op[1];ops[u].append(('V',));rec(n+1,amp);ops[u].pop();return
                        _,x,y,i,j=op;edge=P.EIDX[tuple(sorted((x,y)))];si=s[edge]
                        for so in (si-1,si+1):
                            if not 0<=so<=c:continue
                            s[edge]=so;loc=('H',x,y,si,so,i,j);ops[x].append(loc);ops[y].append(loc)
                            r=math.sqrt((si+1)/(so+1)) if x<y else math.sqrt((so+1)/(si+1))
                            rec(n+1,amp*r);ops[x].pop();ops[y].pop();s[edge]=si
                    rec(0,pref)
    return out,paths
@F.lru_cache(None)
def hit(s,q,x,y,i,j,f,c):
    edge=P.EIDX[tuple(sorted((x,y)))];si=s[edge];out={}
    for so in (si-1,si+1):
        if not 0<=so<=c:continue
        t=list(s);t[edge]=so;t=tuple(t);L,R,r=P.hit_mats(si,so,x,y,i,j);vv=[]
        for v in P.VERT:
            a=P.local_spins(s,v);b=P.local_spins(t,v);B=basis(v,a,*q[v]);C=basis(v,b,*f[v])
            if not B.shape[1] or not C.shape[1]:break
            if v in (x,y):
                l=P.LEGIDX[v,y if v==x else x];H=L if v==min(x,y) else R
                HB=np.stack([P.apply_axis_np(z.reshape(tuple(k+1 for k in a)),l,H).ravel() for z in B.T],axis=1)
            else:HB=B
            vv.append(C.conj().T@HB)
        if len(vv)==5 and all(np.any(a) for a in vv):out[t]=r*kron(vv)
    return out
def charge(v,w=None,m=1,n=1,J=1):
    q=[(0,0)]*5;q[v]=(J,m)
    if w is not None:q[w]=(1,n)
    return tuple(q)
def run(v=0,w=1,c=5):
    s=(1,)*10;g=((0,0),)*5;D=32;start=time.monotonic();edge=P.EIDX[tuple(sorted((v,w)))];out={};ident={};checks=[];maps={};paths=0
    assert c>=5, 'cutoff must contain every primitive path of the declared input'
    ee,n=E(s,g,v,c);paths+=n;V=vk(s,g,v);KG={k:vk(k,g,v)@a-a@V for k,a in ee.items()}
    archive=ROOT/'bqg_v12'/f'node{v}_K_amplitudes.npz'
    if archive.exists():
        with np.load(archive) as z:
            ref={tuple(map(int,k)):z[f'b{i}'][:,108:140] for i,k in enumerate(z['keys']) if np.any(z[f'b{i}'][:,108:140])}
        gauss_error=diff(KG,ref);assert gauss_error<1e-10,gauss_error
    else:gauss_error=None
    print('Gauss reconstruction',gauss_error,flush=True)
    for so in (0,2):
        t=list(s);t[edge]=so;t=tuple(t);q=charge(v,w)
        ee,n=E(t,q,v,c);paths+=n;V=vk(t,q,v);kk={k:vk(k,q,v)@a-a@V for k,a in ee.items()};maps[t]=kk
        errors=[]
        for m,n in [(1,-1),(-1,1),(-1,-1)]:
            q2=charge(v,w,m,n);e2,p=E(t,q2,v,c);paths+=p;k2={k:vk(k,q2,v)@a-a@vk(t,q2,v) for k,a in e2.items()};errors.append([diff(ee,e2),diff(kk,k2)])
        err=np.max(errors,axis=0);assert max(err)<1e-10,err
        checks.append(dict(spin2=so,dim=V.shape[0],blocks=len(ee),E_m_error=float(err[0]),K_m_error=float(err[1]),K_norm2=norm2(kk)));print(checks[-1],time.monotonic()-start,flush=True)
    for i,j in I.product(range(2),repeat=2):
        for J,M in [(0,0),(2,2),(2,0),(2,-2)]:
            f=charge(v,m=M,J=J);pr=(i,j,J,M)
            if i==j and J==0:
                for k,a in KG.items():add(out,pr+(k,),a)
            for k,m,n in I.product(range(2),(1,-1),(1,-1)):
                q=charge(v,w,m,n)
                for t,b in hit(s,g,w,v,k,j,q,c).items():
                    for u,a in hit(t,q,v,w,i,k,f,c).items():add(ident,pr+(u,),a@b)
                    for z,A in maps[t].items():
                        X=A@b
                        if not np.any(X):continue
                        for u,a in hit(z,q,v,w,i,k,f,c).items():add(out,pr+(u,),-a@X)
        print('component',i,j,'elapsed',time.monotonic()-start,flush=True)
    ie=diff(ident,{(i,i,0,0,s):np.eye(D) for i in range(2)});assert ie<1e-10,ie
    wrong=sum(float(np.vdot(a,a).real) for (i,j,J,M,z),a in out.items() if (J==0 and i!=j) or (J==2 and ((i==j and M!=0) or (i!=j and M==0))));assert wrong<1e-18,wrong
    comp=np.block([[out.get((i,j,0,0,s),np.zeros((D,D),complex)) for j in range(2)] for i in range(2)]);anti=float(np.linalg.norm(comp+comp.conj().T));assert anti<1e-10,anti
    G=sum((a.conj().T@a for a in out.values()),np.zeros((D,D),complex));e=np.linalg.eigvalsh(G);co=np.array([1,1j])/np.sqrt(2);probe=np.ones(1,complex)
    for _ in range(5):probe=np.kron(probe,co)
    ks=sorted(out);np.savez_compressed(HERE/f'node{v}_edge{w}_CK.npz',keys=np.array([(*k[:4],*k[4]) for k in ks]),**{f'b{i}':out[k] for i,k in enumerate(ks)},gram=G)
    r=dict(scope='One edge, all 32 all-jhalf K5 inputs; exact SU2 charge selection used; independent magnetic blocks compared; local transcription, no full KKV or physical constraint',node=v,edge=w,cutoff2=c,input_dim=D,gauss_archive_difference=gauss_error,charged_checks=checks,identity_error=ie,wrong_M_weight=wrong,compressed_antihermiticity=anti,output_blocks=len(out),paths=paths,CK_frobenius2=float(np.trace(G).real),CK_K0_norm2=float(G[0,0].real),CK_Walsh_norm2=float(np.vdot(probe,G@probe).real),charge_weights={str(J):sum(float(np.vdot(a,a).real) for k,a in out.items() if k[2]==J) for J in (0,2)},spectrum=e.tolist(),seconds=time.monotonic()-start)
    (HERE/'charged_leg_results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
