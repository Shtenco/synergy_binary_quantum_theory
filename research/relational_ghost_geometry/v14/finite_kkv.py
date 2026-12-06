#!/usr/bin/env python3
"""Complete finite cutoff j<=1/2 K5 KKV diagnostic, one node.
Uses original V6 primitives. Severe regulator: NOT an open-output physical test.
"""
import sys,itertools as it,functools as ft,math,time,json
from pathlib import Path
import numpy as np
from scipy import sparse as sp
HERE=Path(__file__).resolve().parent
for p in (HERE.parent/'bqg_v6',HERE.parent/'v6'):
    if p.exists():sys.path.insert(0,str(p));break
import pw_core as P
@ft.lru_cache(None)
def localbasis(v,s,mode):
    d=math.prod(k+1 for k in s)
    if mode=='free':return sp.eye(d,format='csr')
    if mode=='G':cols=[P.oriented_intertwiner(v,s,k).ravel() for k in P.allowed_k2_t(*s)]
    else:
        cols=[];ms=[P.m2vals_t(k) for k in s]
        for a in range(abs(s[0]-s[1]),s[0]+s[1]+1,2):
            for b in range(abs(s[2]-s[3]),s[2]+s[3]+1,2):
                if not (abs(a-b)<=1<=a+b and (a+b-1)%2==0):continue
                for M in [1,-1]:
                    T=np.zeros(tuple(k+1 for k in s),complex)
                    for idx in it.product(*[range(k+1) for k in s]):
                        m=[ms[i][idx[i]] for i in range(4)];u=m[0]+m[1];w=m[2]+m[3]
                        if u+w==M and abs(u)<=a and abs(w)<=b:T[idx]=P.cg2(s[0],s[1],a,m[0],m[1],u)*P.cg2(s[2],s[3],b,m[2],m[3],w)*P.cg2(a,b,1,u,w,M)
                    for l,w in enumerate(P.NEIG[v]):
                        if w<v:T=P.apply_axis_np(T,l,P.epsilon_j(s[l]))
                    cols.append(T.ravel())
    B=sp.csr_matrix(np.stack(cols,axis=1) if cols else np.zeros((d,0)))
    assert np.linalg.norm((B.conj().T@B).toarray()-np.eye(B.shape[1]))<1e-12
    return B
class Space:
    def __init__(self,modes):
        self.modes=tuple(modes);self.blocks={};n=0
        for s in it.product(range(2),repeat=10):
            ds=[localbasis(v,P.local_spins(s,v),self.modes[v]).shape[1] for v in P.VERT];d=math.prod(ds)
            if d:self.blocks[s]=(n,d);n+=d
        self.n=n

def kron(xs):
    a=sp.csr_matrix([[1.]])
    for b in xs:a=sp.kron(a,b,format='csr')
    return a
@ft.lru_cache(None)
def mag_local(v,s,ops):
    ds=tuple(x+1 for x in s);M=np.eye(math.prod(ds),dtype=complex);ls=list(s)
    for op in ops:
        if op[0]=='V':M=np.column_stack([P.apply_volume_tensor_oriented(z.reshape(tuple(k+1 for k in ls)),tuple(ls),v).ravel() for z in M.T])
        else:
            _,x,y,si,so,i,j=op;l=P.LEGIDX[v,y if v==x else x];assert ls[l]==si
            L,R,_=P.hit_mats(si,so,x,y,i,j);H=L if v==min(x,y) else R
            M=np.column_stack([P.apply_axis_np(z.reshape(tuple(k+1 for k in ls)),l,H).ravel() for z in M.T]);ls[l]=so
    return sp.csr_matrix(M)
def route(s,steps):
    ops=[[] for _ in P.VERT];t=list(s);amp=1.
    for op in steps:
        if op[0]=='V':ops[op[1]].append(op);continue
        _,x,y,i,j=op;k=P.EIDX[tuple(sorted((x,y)))];si=t[k];so=1-si;t[k]=so
        loc=('H',x,y,si,so,i,j);ops[x].append(loc);ops[y].append(loc)
        amp*=math.sqrt((si+1)/(so+1)) if x<y else math.sqrt((so+1)/(si+1))
    return tuple(t),tuple(tuple(x) for x in ops),amp
@ft.lru_cache(None)
def block_local(v,s,t,mi,mo,ops):
    A=localbasis(v,s,mi);B=localbasis(v,t,mo)
    return (B.conj().T@mag_local(v,s,ops)@A).tocsr()
def assemble(A,B,terms):
    rows=[];cols=[];vals=[]
    for s,(o,d) in A.blocks.items():
        blocks={}
        for coef,steps in terms:
            t,ops,amp=route(s,steps)
            if t not in B.blocks:continue
            ls=[block_local(v,P.local_spins(s,v),P.local_spins(t,v),A.modes[v],B.modes[v],ops[v]) for v in P.VERT]
            if any(x.nnz==0 for x in ls):continue
            M=coef*amp*kron(ls)
            if t in blocks:blocks[t]+=M
            else:blocks[t]=M
        for t,M in blocks.items():
            p,_=B.blocks[t];m=M.tocoo();rows.extend(m.row+p);cols.extend(m.col+o);vals.extend(m.data)
    return sp.coo_matrix((vals,(rows,cols)),shape=(B.n,A.n),dtype=complex).tocsr()
def hit(A,B,x,y,i,j):return assemble(A,B,[(1,(('H',x,y,i,j),))])
def volume(A,v):return assemble(A,A,[(1,(('V',v),))])
def matrix4(fn):return [[fn(i,j) for j in range(2)] for i in range(2)]
def trace(X):return X[0][0]+X[1][1]
def mul(A,B):return [[A[i][0]@B[0][j]+A[i][1]@B[1][j] for j in range(2)] for i in range(2)]
def minus(A,B):return [[A[i][j]-B[i][j] for j in range(2)] for i in range(2)]
def diag(X):return [[X if i==j else sp.csr_matrix(X.shape,dtype=complex) for j in range(2)] for i in range(2)]
def snorm(A):return float(np.linalg.norm(A.data))
def auxnorm(A):return math.sqrt(sum(snorm(x)**2 for row in A for x in row))
def auxadj(A):return [[A[j][i].conj().T for j in range(2)] for i in range(2)]
def loop(A,v,a,b):
    return matrix4(lambda i,j:assemble(A,A,[(1,(('H',v,a,i,m),('H',a,b,m,n),('H',b,v,n,j))) for m,n in it.product(range(2),repeat=2)]))
def cv_direct(A,v,c):
    return matrix4(lambda i,j:assemble(A,A,[(sgn,steps) for k in range(2) for sgn,steps in [(1,(('V',v),('H',c,v,k,j),('H',v,c,i,k))),(-1,(('H',c,v,k,j),('V',v),('H',v,c,i,k))) ]]))
def E(A,v):
    T=sp.csr_matrix((A.n,A.n),dtype=complex)
    cv={c:cv_direct(A,v,c) for c in P.NEIG[v]}
    loops={(a,b):loop(A,v,a,b) for a,b in it.permutations(P.NEIG[v],2)}
    for sign,(_,a,b,c) in P.oriented_specs(v):T+=sign*trace(mul(minus(loops[a,b],loops[b,a]),cv[c]))
    return (T-T.conj().T)*(-.5j)
def inclusion(A,G):return assemble(G,A,[(1,())])
def main():
    import argparse;p=argparse.ArgumentParser();p.add_argument('--node',type=int,default=0);a=p.parse_args();v=a.node;start=time.monotonic();m=['G']*5;m[v]='free';A=Space(m);G=Space(['G']*5);I=inclusion(A,G)
    print('dimensions',A.n,G.n,flush=True);EA=E(A,v);VA=volume(A,v);KA=VA@EA-EA@VA;print('base E K',EA.nnz,KA.nnz,snorm(EA),snorm(KA),time.monotonic()-start,flush=True)
    Cks={};Cvs={};literalK={};literalV={};checks=[]
    for w in P.NEIG[v]:
        modes=m.copy();modes[w]='half';B=Space(modes);EB=E(B,v);VB=volume(B,v);KB=VB@EB-EB@VB
        h=matrix4(lambda i,j:hit(B,A,v,w,i,j));hi=matrix4(lambda i,j:hit(A,B,w,v,i,j));hh=mul(h,hi)
        iderr=auxnorm(minus(hh,diag(sp.eye(A.n,format='csr'))));adjerr=auxnorm(minus(h,auxadj(hi)))
        hKh=mul(mul(h,diag(KB)),hi);hVh=mul(mul(h,diag(VB)),hi)
        ck=minus(diag(KA),hKh);cv=minus(diag(VA),hVh);Cks[w]=ck;Cvs[w]=cv
        literalK[w]=minus(mul(hh,diag(KA)),hKh);literalV[w]=minus(mul(hh,diag(VA)),hVh)
        exact_cv=cv_direct(A,v,w);row={'edge':w,'charged_dimension':B.n,'E_charged_nnz':EB.nnz,'hh_inv_minus_I_frobenius':iderr,'h_adjoint_error':adjerr,'CK_antihermiticity':auxnorm([[ck[i][j]+ck[j][i].conj().T for j in range(2)] for i in range(2)]),'CV_hermiticity':auxnorm(minus(cv,auxadj(cv))),'delta_vs_literal_CV':auxnorm(minus(cv,exact_cv)),'literal_CV_direct_error':auxnorm(minus(literalV[w],exact_cv)),'CK_on_gauss_frobenius':auxnorm([[x@I for x in r] for r in ck]),'CV_on_gauss_frobenius':auxnorm([[x@I for x in r] for r in cv])};checks.append(row);print(row,time.monotonic()-start,flush=True)
    def raw(ks,vs):
        L=sp.csr_matrix((G.n,G.n),dtype=complex);terms=[];neigh=P.NEIG[v]
        for r in range(4):
            tri=tuple(x for i,x in enumerate(neigh) if i!=r)
            for perm in it.permutations(tri):
                a,b,c=perm;sgn=(-1)**(r+sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3)))
                t=I.conj().T@trace(mul(mul(ks[a],ks[b]),vs[c]))@I;L+=sgn*t;terms.append({'edges':perm,'sign':sgn,'norm':snorm(t)})
        return L,terms
    L,terms=raw(Cks,Cvs);Lliteral,terms_literal=raw(literalK,literalV)
    Eg=I.conj().T@EA@I;S=(-.5j)*(L-L.conj().T);H=(-2/3)*Eg-(32/9)*S
    Gm=(H.conj().T@H).toarray();e=np.linalg.eigvalsh(Gm);geo=np.arange(G.blocks[(1,)*10][0],G.n)
    par=np.concatenate([np.full(d,sum(s)%2) for s,(o,d) in G.blocks.items()]);even=np.flatnonzero(par==0);odd=np.flatnonzero(par==1)
    def block(A,a,b):return snorm(A[a,:][:,b])
    out={'scope':'Severe fixed cutoff j<=1/2; all input and output within cutoff; delta-form C with projected hits, NOT open-output physical result; one node','node':v,'dimensions':{'Gauss':G.n,'source_free':A.n},'checks':checks,'terms':terms,'literal_terms':terms_literal,'E_norm':snorm(Eg),'L_raw_norm':snorm(L),'L_literal_norm':snorm(Lliteral),'L_delta_literal_difference':snorm(L-Lliteral),'L_raw_antihermiticity_defect':snorm(L+L.conj().T),'S_norm':snorm(S),'S_hermiticity_error':snorm(S-S.conj().T),'H_norm':snorm(H),'H_hermiticity_error':snorm(H-H.conj().T),'E_wrong_parity':block(Eg,even,even)+block(Eg,odd,odd),'S_wrong_parity':block(S,even,odd)+block(S,odd,even),'single_node_H_master_spectrum':e.tolist(),'single_node_H_master_nullity':int(np.sum(e<1e-9)),'geo_E_norm':snorm(Eg[:,geo]),'geo_S_norm':snorm(S[:,geo]),'seconds':time.monotonic()-start}
    np.savez_compressed(HERE/f'node{v}_finite_matrices.npz',E=Eg.toarray(),L=L.toarray(),Lliteral=Lliteral.toarray(),S=S.toarray(),H=H.toarray(),parity=par);(HERE/f'node{v}_finite_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k not in ('terms','literal_terms','single_node_H_master_spectrum')},indent=2),flush=True)
if __name__=='__main__':main()
