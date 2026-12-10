#!/usr/bin/env python3
"""New B-only output witnesses outside E(odd) parity. Exact support, numeric matrix ranks."""
import itertools as it,math,json,time
import numpy as np
import contract_last as X
C,M,F,P,HERE=X.C,X.M,X.F,X.P,X.HERE

def block(s,t,q1,q2):
    union=tuple(sorted(set(M.nodes(q1))|set(M.nodes(q2))));gi,go=M.gd(s,0),M.gd(t,0);bi=P.basis(0,P.local(s,0));bo=P.basis(0,P.local(t,0));I=np.kron(np.eye(2),bi);O=np.kron(np.eye(2),bo.conj().T);ds=math.prod(M.gd(s,v) for v in union);dt=math.prod(M.gd(t,v) for v in union);L=np.zeros((dt,ds),complex);Adj=np.zeros_like(L)
    def cv(x,c):
        b=F.cv(P.local(x,0),P.N[0].index(c))[0];return np.block([[b[i,j] for j in range(2)] for i in range(2)])
    ci={c:cv(s,c)@I for c in P.N[0]};co={c:O@cv(t,c) for c in P.N[0]}
    for first,last in ((q1,q2),(q2,q1)):
        u=tuple(t[i] if i in M.ed(first) else s[i] for i in range(32))
        if not all(M.gd(u,v) for v in union[1:]):continue
        a1=M.nodes(first)[1:];a2=M.nodes(last)[1:];order=(0,)+a1+a2;ax=[order.index(v) for v in union];n=len(order);rd1=tuple(M.gd(t,v) for v in a1);rd2=tuple(M.gd(t,v) for v in a2);cd1=tuple(M.gd(s,v) for v in a1);cd2=tuple(M.gd(s,v) for v in a2);do=(go,)+rd1+rd2;di=(gi,)+cd1+cd2
        ck1={c:M.CK(s,u,first,c) for c in P.N[0]};ck2={c:M.CK(u,t,last,c) for c in P.N[0]}
        def convert(z):return z.reshape(do+di).transpose(ax+[n+j for j in ax]).reshape(dt,ds)
        for a,b,c in it.permutations(P.N[0],3):
            sg=F.signs(a,b,c);L+=sg*convert(X.contract(ck1[b],ck2[a],ci[c],O,rd1,rd2,cd1,cd2,gi,go));Adj-=sg*convert(X.contract(ck1[b],ck2[a],I,co[c],rd1,rd2,cd1,cd2,gi,go))
        M.CK.cache_clear();M.K.cache_clear()
    return 16j/9*(L-Adj),L,Adj

def main():
    start=time.monotonic();s,odd=C.s,C.odd;pm=lambda q:sum(1<<e for e in M.ed(q));par=lambda x:sum((j%2)<<e for e,j in enumerate(x));sq=list(it.combinations(P.N[0],2));Eout={par(odd)^pm(q) for q in sq};results=[];arrays={}
    for q1,q2 in [((1,2),(4,8)),((1,8),(2,4))]:
        p=par(s)^pm(q1)^pm(q2);assert p not in Eout;assert [(a,b) for a,b in it.combinations(sq,2) if pm(a)^pm(b)==pm(q1)^pm(q2)]==[(q1,q2)]
        union=tuple(sorted(set(M.nodes(q1))|set(M.nodes(q2))));ei=sorted(set(M.ed(q1))|set(M.ed(q2)));n=math.prod(M.gd(s,v) for v in union);candidates=[]
        for d in it.product((-1,1),repeat=len(ei)):
            tt=list(s)
            for k,z in zip(ei,d):tt[k]+=z
            if min(tt)<0:continue
            t=tuple(tt)
            if not all(M.gd(t,v) for v in P.V):continue
            m=math.prod(M.gd(t,v) for v in union)
            if m<n:continue
            u=[tuple(t[i] if i in M.ed(q) else s[i] for i in range(32)) for q in (q1,q2)];cost=sum(math.prod(M.dim(a,v) for v in M.nodes(q))*math.prod(M.dim(b,v) for v in M.nodes(q)) for x,y in [(q1,q2),(q2,q1)] for a,b,q in [(s,u[(q1,q2).index(x)],x),(u[(q1,q2).index(x)],t,y)])
            candidates.append((cost,t))
        for k,(cost,t) in enumerate(sorted(candidates)[:1]):
            B,L,Adj=block(s,t,q1,q2);sv=np.linalg.svd(B,compute_uv=False);rank=int(sum(sv>1e-10));rec=dict(pair=[list(q1),list(q2)],union=list(union),input_spins=list(s),output_spins=list(t),output_parity=p,not_in_E_odd=True,shape=list(B.shape),rank=rank,min_singular=float(sv[-1]),max_singular=float(sv[0]),sv=sv.tolist(),seconds=time.monotonic()-start);i=len(results);results.append(rec);arrays[f'B{i}']=B;arrays[f'L{i}']=L;arrays[f'Adj{i}']=Adj;print({k:v for k,v in rec.items() if k not in ('sv','input_spins','output_spins')},flush=True)
            np.savez_compressed(HERE/'extra_leakage.npz',**arrays);(HERE/'extra_leakage_results.json').write_text(json.dumps(dict(scope='B only, selected two-sector ansatz at root0; exact parity absence of E, numerical ranks',witnesses=results),indent=2)+'\n')
        if rank==n:break
if __name__=='__main__':main()
