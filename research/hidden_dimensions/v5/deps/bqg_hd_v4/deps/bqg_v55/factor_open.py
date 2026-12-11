#!/usr/bin/env python3
"""V55: fixed-Q4 square-spur E and K, open outputs with exact spectator factorization.
V50 recoupling/volume conventions. Numerical amplitudes; no full B claim.
"""
import sys,itertools as it,functools as ft,math,json,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'bqg_v50'))
import reconstruct_open_E as P

def onaxis(s,l,a):
    z=np.eye(1,dtype=complex)
    for i,x in enumerate(s):z=np.kron(z,a if i==l else np.eye(x+1))
    return z
@ft.lru_cache(None)
def cv(s,l):
    """C(V) source-only aux blocks, both intermediate spins, remote contracted."""
    d=math.prod(x+1 for x in s);V=P.vol(s)
    out=np.zeros((2,2,d,d),complex);ident=np.zeros_like(out)
    for i in range(2):out[i,i]=V
    x=s[l]
    for y in (x-1,x+1):
        if y<0:continue
        t=list(s);t[l]=y;t=tuple(t);w=(y+1)/(x+1)
        L=[onaxis(t,l,P.leg(y,x,i)) for i in range(2)]
        for i,j in it.product(range(2),repeat=2):
            out[i,j]-=w*(L[i]@P.vol(t)@L[j].conj().T)
            ident[i,j]+=w*(L[i]@L[j].conj().T)
    target=np.zeros_like(ident);target[0,0]=target[1,1]=np.eye(d)
    err=float(np.linalg.norm(ident-target));assert err<2e-11, (s,l,err)
    return out,err
@ft.lru_cache(None)
def localmat(v,s,ops):
    z=np.eye(math.prod(k+1 for k in s),dtype=complex);ss=list(s)
    for x,y,si,so,i,j in ops:
        l=P.N[v].index(y if x==v else x);assert ss[l]==si
        a=P.leg(si,so,i if v==x else j) if x<y else P.leg(so,si,j if v==y else i).T
        z=onaxis(tuple(ss),l,a)@z;ss[l]=so
    return z

def signs(a,b,c):
    r=next(i for i,w in enumerate(P.N[0]) if w not in (a,b,c))
    return (-1)**(r+sum(x>y for i,x in enumerate((a,b,c)) for y in (a,b,c)[i+1:]))

def square_block(s,t,a,b):
    """All two-spur contributions at fixed square/output; Gauss endpoint maps."""
    nodes=tuple(sorted((0,a,b,a^b)));ls={v:P.local(s,v) for v in nodes};lt={v:P.local(t,v) for v in nodes}
    bi={v:P.basis(v,ls[v]) for v in nodes};bo={v:P.basis(v,lt[v]) for v in nodes}
    di=tuple(x.shape[1] for x in bi.values());do=tuple(x.shape[1] for x in bo.values())
    if not all(di) or not all(do):return None
    ci=np.zeros((2,2,bi[0].shape[0],bi[0].shape[0]),complex);co=np.zeros((2,2,bo[0].shape[0],bo[0].shape[0]),complex)
    for c in P.N[0]:
        if c not in (a,b):
            sg=signs(a,b,c);l=P.N[0].index(c)
            ci+=sg*cv(ls[0],l)[0];co+=sg*cv(lt[0],l)[0]
    raw=np.zeros((bo[0].shape[0]*math.prod(do[1:]),math.prod(di)),complex)
    for orientation,path in [(1,(0,a,a^b,b,0)),(-1,(0,b,a^b,a,0))]:
        ed=list(zip(path,path[1:]));amp=math.prod(math.sqrt((s[P.edge(x,y)]+1)/(t[P.edge(x,y)]+1) if x<y else (t[P.edge(x,y)]+1)/(s[P.edge(x,y)]+1)) for x,y in ed)
        for idx in it.product(range(2),repeat=5):
            ops={v:[] for v in nodes}
            for (x,y),i,j in zip(ed,idx[:-1],idx[1:]):
                k=P.edge(x,y);op=(x,y,s[k],t[k],i,j);ops[x].append(op);ops[y].append(op)
            l0=localmat(0,ls[0],tuple(ops[0]));i,j=idx[0],idx[-1]
            src=(l0@ci[j,i]+co[j,i]@l0)@bi[0]
            z=src
            for v in nodes[1:]:z=np.kron(z,bo[v].conj().T@localmat(v,ls[v],tuple(ops[v]))@bi[v])
            raw+=-.5j*orientation*amp*z
    x=raw.reshape(bo[0].shape[0],-1);leak=np.linalg.norm(x-bo[0]@(bo[0].conj().T@x));out=(bo[0].conj().T@x).reshape(math.prod(do),math.prod(di))
    vi=bi[0].conj().T@P.vol(ls[0])@bi[0];vo=bo[0].conj().T@P.vol(lt[0])@bo[0]
    K=np.kron(vo,np.eye(math.prod(do[1:])))@out-out@np.kron(vi,np.eye(math.prod(di[1:])))
    return nodes,di,do,out,K,float(leak)

def maps(s):
    for a,b in it.combinations(P.N[0],2):
        edges=[P.edge(x,y) for x,y in [(0,a),(a,a^b),(a^b,b),(b,0)]]
        for vals in it.product(*[(s[k]-1,s[k]+1) for k in edges]):
            if min(vals)<0:continue
            t=list(s)
            for k,x in zip(edges,vals):t[k]=x
            t=tuple(t);ans=square_block(s,t,a,b)
            if ans is not None:yield (a,b),t,ans

def main():
    R=json.loads((HERE.parent/'bqg_v54/mixed_parity_results.json').read_text());reps=[x['representative'] for x in R['orbits']]
    entries=[];allrows=[];arrays={};start=time.monotonic()
    # Independent implementation regression against saved column, not old route replay.
    z=np.load(HERE.parent/'bqg_v50/open_E_columns.npz');s=tuple(z['input_spins'][1]);out={t:A for _,t,(_,_,_,A,_,_) in maps(s)};err=0.;ref=0.
    for i,t0 in enumerate(z['keys']):
        t=tuple(t0);b=P.basis(0,P.local(t,0));raw=z['b'+str(i)][:,1].reshape(b.shape[0],-1);y=(b.conj().T@raw).ravel();a=out.get(t,np.zeros((len(y),1))).ravel();assert a.shape==y.shape
        err+=np.linalg.norm(y-a)**2;ref+=np.linalg.norm(y)**2
    err=math.sqrt(err);print('archived E comparison',err,math.sqrt(ref),flush=True);assert err<1e-10
    for p in reps:
        s=tuple(1 if p>>i&1 else 2 for i in range(32));D=math.prod(len(P.ks(P.local(s,v))) for v in P.V);rows=[]
        for ab,t,(nodes,di,do,A,K,leak) in maps(s):
            n=len(entries);arrays[f'E{n}']=A;arrays[f'K{n}']=K;spec=np.linalg.svd(A,compute_uv=False);spectator=D//math.prod(di)
            row=dict(block=n,representative=p,square=list(ab),spins_in=list(s),spins_out=list(t),nodes=list(nodes),input_dims=list(di),output_dims=list(do),spectator_dimension=spectator,full_shape=[math.prod(do)*spectator,D],E_fro=float(np.linalg.norm(A)),K_fro=float(np.linalg.norm(K)),E_rank=int(sum(spec>1e-10)),K_rank=int(np.linalg.matrix_rank(K,tol=1e-10)),gauss_leak=leak)
            entries.append(row);rows.append(row)
        summary=dict(representative=p,input_dimension=D,blocks=len(rows),active_entries=sum(math.prod(x['input_dims'])*math.prod(x['output_dims']) for x in rows),full_dense_entries=sum(math.prod(x['full_shape']) for x in rows),E_fro2=sum(x['E_fro']**2*x['spectator_dimension'] for x in rows),K_fro2=sum(x['K_fro']**2*x['spectator_dimension'] for x in rows),max_gauss_leak=max(x['gauss_leak'] for x in rows),max_active_block=max(math.prod(x['input_dims'])*math.prod(x['output_dims']) for x in rows),seconds=time.monotonic()-start)
        allrows.append(summary);print(summary,flush=True)
    np.savez_compressed(HERE/'factor_open_EK.npz',**arrays)
    (HERE/'factor_open_metadata.json').write_text(json.dumps(entries,indent=2)+'\n')
    report=dict(scope='Full open E0 and K0 blocks on four minimal mixed-spin representatives, source Gauss and remote Gauss, spectator identity; no full B',archived_E_comparison_error=err,archived_E_norm=math.sqrt(ref),max_CV_hh_identity_error=max(cv(s,l)[1] for s in set(P.local(tuple(1 if p>>i&1 else 2 for i in range(32)),0) for p in reps) for l in range(4)),orbits=allrows,total_blocks=len(entries),elapsed=time.monotonic()-start)
    (HERE/'factor_open_results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
if __name__=='__main__':main()
