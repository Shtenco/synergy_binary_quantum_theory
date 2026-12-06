#!/usr/bin/env python3
"""Open-output E on complete j=0,1/2 Gauss input on fixed K5.
V5 local transcription, no intermediate magnitude pruning. Not full BQG.
"""
import concurrent.futures as cf
import functools as ft, itertools as it, json, math, os, time
from pathlib import Path
import numpy as np
import pw_core as PW
HERE=Path(__file__).resolve().parent

def local_labels(spins,v): return PW.allowed_k2_t(*PW.local_spins(spins,v))
def sectors():
    out=[]; offset=0
    for spins in it.product(range(2),repeat=10):
        labels=[local_labels(spins,v) for v in PW.VERT]
        if any(not a for a in labels): continue
        dim=math.prod(map(len,labels))
        out.append((spins,labels,offset,dim)); offset+=dim
    assert len(out)==64 and offset==140
    return out,offset

@ft.lru_cache(None)
def projected(v,spins_local,ops):
    cols=[]
    for K in PW.allowed_k2_t(*spins_local):
        T=PW.oriented_intertwiner(v,spins_local,K); spins=list(spins_local)
        for op in ops:
            if op[0]=='V': T=PW.apply_volume_tensor_oriented(T,tuple(spins),v)
            else:
                _,x,y,si,so,i,j=op; other=y if v==x else x; leg=PW.LEGIDX[v,other]
                assert spins[leg]==si
                L,R,_=PW.hit_mats(si,so,x,y,i,j)
                T=PW.apply_axis_np(T,leg,L if v==min(x,y) else R); spins[leg]=so
        ks=PW.allowed_k2_t(*spins)
        cols.append([np.vdot(PW.oriented_intertwiner(v,tuple(spins),k),T) for k in ks])
    return np.array(cols).T

@ft.lru_cache(None)
def expanded_steps(seq):
    alternatives=[]
    for op in seq:
        if op[0]=='V': alternatives.append([(op,)])
        else:
            _,path,io,ii=op; paths=[]
            for mid in it.product(range(2),repeat=len(path)-2):
                col=(io,)+mid+(ii,)
                paths.append(tuple(('H',x,y,col[r],col[r+1]) for r,(x,y) in enumerate(zip(path[:-1],path[1:]))))
            alternatives.append(paths)
    return tuple(sum(c,()) for c in it.product(*alternatives))

def calc(spins0,node,cutoff=3):
    ins=[PW.local_spins(spins0,v) for v in PW.VERT]
    dim=math.prod(len(PW.allowed_k2_t(*s)) for s in ins)
    out={}; count=0
    def execute(seq,pref):
        nonlocal count
        for steps in expanded_steps(seq):
            ops=[[] for _ in PW.VERT];spins=list(spins0)
            def branch(n,amp):
                nonlocal count
                if n==len(steps):
                    key=tuple(spins); vv=[]
                    for v in PW.VERT:
                        a=projected(v,ins[v],tuple(ops[v]))
                        if not a.size or not np.any(a):return
                        vv.append(a)
                    arr=amp*np.einsum('ai,bj,ck,dl,em->abcdeijklm',*vv,optimize=False).reshape(-1,dim)
                    if key in out:out[key]+=arr
                    else:out[key]=arr
                    count+=1;return
                op=steps[n]
                if op[0]=='V':
                    v=op[1];ops[v].append(('V',));branch(n+1,amp);ops[v].pop();return
                _,x,y,i,j=op;edge=PW.EIDX[tuple(sorted((x,y)))];si=spins[edge]
                for so in (si-1,si+1):
                    if so<0 or so>cutoff:continue
                    spins[edge]=so;local=('H',x,y,si,so,i,j);ops[x].append(local);ops[y].append(local)
                    r=math.sqrt((si+1)/(so+1)) if x<y else math.sqrt((so+1)/(si+1))
                    branch(n+1,amp*r);ops[x].pop();ops[y].pop();spins[edge]=si
            branch(0,pref)
    for sign,spec in PW.oriented_specs(node):
        for coef,seq in PW.T_sequences(*spec):
            execute(seq,-.5j*sign*coef)
            execute(PW.adjoint_sequence(seq),+.5j*sign*coef)
    return out,count

def job(node):
    ss,N=sectors();blocks={};started=time.monotonic();steps=0;parity_error=0.
    for index,(s,labels,offset,dim) in enumerate(ss):
        out,n=calc(s,node);steps+=n
        for key,a in out.items():
            changed=[PW.EDGES[i] for i in range(10) if (s[i]-key[i])%2]
            verts=set(it.chain.from_iterable(changed))
            if len(changed)!=3 or len(verts)!=3 or node not in verts:
                parity_error=max(parity_error,float(np.linalg.norm(a)))
            if key not in blocks: blocks[key]=np.zeros((a.shape[0],N),complex)
            blocks[key][:,offset:offset+dim]+=a
        if (index+1)%8==0:print(f'node={node} sectors={index+1}/64 elapsed={time.monotonic()-started:.1f}',flush=True)
    G=sum((a.conj().T@a for a in blocks.values()),np.zeros((N,N),complex))
    keys=sorted(blocks); data={f'b{i}':blocks[k] for i,k in enumerate(keys)}
    data['keys']=np.array(keys,int);data['gram']=G
    np.savez_compressed(HERE/f'node{node}_amplitudes.npz',**data)
    print(f'node={node} DONE blocks={len(keys)} elapsed={time.monotonic()-started:.1f}',flush=True)
    return node,G,{'node':node,'blocks':len(keys),'primitive_nonzero_paths':steps,'parity_violation_norm':parity_error,'seconds':time.monotonic()-started}

def main():
    ss,N=sectors();allj=ss[-1];assert allj[0]==(1,)*10 and allj[3]==32
    with cf.ProcessPoolExecutor(max_workers=min(5,os.cpu_count() or 1)) as pool:
        rows=list(pool.map(job,range(5)))
    G=sum(x[1] for x in rows);e,U=np.linalg.eigh(G)
    np.save(HERE/'mixed_gram.npy',G)
    idx=allj[2];old=json.loads((HERE.parent/'bqg_v5/full_results.json').read_text());V5=np.array(old['gram_real'])+1j*np.array(old['gram_imag'])
    err=float(np.max(abs(G[idx:,idx:]-V5)));assert err<1e-9,err
    p=np.concatenate([np.full(n,sum(s)%2) for s,l,o,n in ss]);odd=np.flatnonzero(p==1);even=np.flatnonzero(p==0)
    assert np.max(abs(G[np.ix_(even,odd)]))<1e-10
    A=G[idx:,idx:];B=G[idx:,:idx];D=G[:idx,:idx];de,du=np.linalg.eigh(D);keep=de>1e-10
    Dplus=(du[:,keep]/de[keep])@du[:,keep].conj().T
    S=(A-B@Dplus@B.conj().T);S=(S+S.conj().T)/2;se=np.linalg.eigvalsh(S)
    tol=1e-9;zero=e<tol;P0=U[:,zero]@U[:,zero].conj().T
    schur_null=int(np.sum(se<tol));null_in_D=int(np.sum(~keep));assert int(sum(zero))==schur_null+null_in_D
    info={'scope':'Complete fixed K5 j=0,1/2 Gauss input; unpruned finite Euclidean maps from local transcription of frozen primitives, all output spin labels through doubled spin 3; no Lorentzian or full graph-changing physical constraints','dimensions':{'sectors':len(ss),'states':N,'even':len(even),'odd':len(odd),'all_jhalf':32,'complement':idx},'sectors':[{'spins2':s,'local_K2':l,'offset':o,'dimension':n} for s,l,o,n in ss],'nodes':[x[2] for x in rows],'max_v5_gram_difference':err,'eigenvalues':e.tolist(),'rank':int(sum(~zero)),'nullity':int(sum(zero)),'vacuum_residual_norm2':float(G[0,0].real),'positive_minimum':float(e[~zero][0]) if np.any(~zero) else None,'even_spectrum':np.linalg.eigvalsh(G[np.ix_(even,even)]).tolist(),'odd_spectrum':np.linalg.eigvalsh(G[np.ix_(odd,odd)]).tolist(),'cross_spin_frobenius':float(np.linalg.norm(B)),'cross_spin_operator_norm':float(np.linalg.norm(B,2)),'complement_nullity':null_in_D,'complement_positive_min':float(de[keep][0]) if np.any(keep) else None,'schur_spectrum':se.tolist(),'schur_nullity':schur_null,'all_jhalf_kernel_max_projection':float(np.linalg.eigvalsh(P0[idx:,idx:])[-1]),'max_eigenpair_residual':float(np.linalg.norm(G@U-U*e,2)),'max_parity_cross_gram':float(np.max(abs(G[np.ix_(even,odd)]))),'gram_real':G.real.tolist(),'gram_imag':G.imag.tolist()}
    (HERE/'mixed_results.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps({k:v for k,v in info.items() if k not in ('gram_real','gram_imag','sectors','eigenvalues','even_spectrum','odd_spectrum','schur_spectrum')},indent=2),flush=True)
if __name__=='__main__':main()
