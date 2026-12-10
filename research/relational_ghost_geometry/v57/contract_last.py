#!/usr/bin/env python3
"""V57 central-index contraction for edge-disjoint squares. Uses stored CK factors."""
import itertools as it,math,json,time,sys
import numpy as np
import last_block as D
C,M,F,P,HERE=D.C,D.M,D.F,D.P,D.HERE

def contract(A,B,I,O,rd1,rd2,cd1,cd2,gi,go):
    # A: first CK, B: second CK; source+aux indices fused.
    mi,mm,mo=I.shape[0],A.shape[0]//math.prod(rd1),O.shape[1];r1,r2,c1,c2=map(math.prod,(rd1,rd2,cd1,cd2))
    A=A.reshape(mm,r1,mi,c1);B=B.reshape(mo,r2,mm,c2)
    X=(A.transpose(0,1,3,2)@I).transpose(0,1,3,2).reshape(mm,-1)
    Y=(O@B.reshape(mo,-1)).reshape(2*go,r2,mm,c2).transpose(0,1,3,2).reshape(-1,mm)
    Z=(Y@X).reshape(2*go,r2,c2,r1,2*gi,c1).transpose(0,3,1,4,5,2).reshape(2,go*r1*r2,2,gi*c1*c2)
    return Z[0,:,0,:]+Z[1,:,1,:]

def regression():
    rng=np.random.default_rng(57);r=lambda shape:rng.normal(size=shape)+1j*rng.normal(size=shape)
    mi,mm,mo,gi,go=6,8,10,2,3;r1,r2,c1,c2=2,3,2,2
    A=r((mm*r1,mi*c1));B=r((mo*r2,mm*c2));I=r((mi,2*gi));O=r((2*go,mo))
    actual=contract(A,B,I,O,(r1,),(r2,),(c1,),(c2,),gi,go)
    aa=A.reshape(mm,r1,mi,c1);bb=B.reshape(mo,r2,mm,c2)
    ref=np.einsum('vo,ornd,nsic,iu->vsrudc',O,bb,aa,I,optimize=True).transpose(0,1,2,3,5,4).reshape(2,go*r1*r2,2,gi*c1*c2)
    # Explicit direct full tensor contractions in physical order, independent of matmul grouping.
    err=np.linalg.norm(actual-(ref[0,:,0,:]+ref[1,:,1,:]))/np.linalg.norm(actual)
    assert err<1e-12,err
    return float(err)

def main():
    start=time.monotonic();s,t=D.s,D.t;union=D.union;gi,go=M.gd(s,0),M.gd(t,0);bi=P.basis(0,P.local(s,0));bo=P.basis(0,P.local(t,0));I=np.kron(np.eye(2),bi);O=np.kron(np.eye(2),bo.conj().T)
    def cv(x,c):
        b=F.cv(P.local(x,0),P.N[0].index(c))[0];return np.block([[b[i,j] for j in range(2)] for i in range(2)])
    ci={c:cv(s,c)@I for c in P.N[0]};co={c:O@cv(t,c) for c in P.N[0]};ds=math.prod(M.gd(s,v) for v in union);dt=math.prod(M.gd(t,v) for v in union);L=np.zeros((dt,ds),complex);Adj=np.zeros_like(L);terms=[]
    err=regression();print('random tensor contraction regression',err,flush=True)
    for oi,((x,u,first),(u2,y,last)) in enumerate(D.orders):
        assert x==s and y==t and u==u2
        a1=M.nodes(first)[1:];a2=M.nodes(last)[1:];order=(0,)+a1+a2;ax=[order.index(v) for v in union];n=len(order);rd1=tuple(M.gd(t,v) for v in a1);rd2=tuple(M.gd(t,v) for v in a2);cd1=tuple(M.gd(s,v) for v in a1);cd2=tuple(M.gd(s,v) for v in a2);do=(go,)+rd1+rd2;di=(gi,)+cd1+cd2
        ck1={c:np.load(D.root/f'ck_{oi*8+i:02}.npy',mmap_mode='r') for i,c in enumerate(P.N[0])};ck2={c:np.load(D.root/f'ck_{oi*8+4+i:02}.npy',mmap_mode='r') for i,c in enumerate(P.N[0])}
        def convert(z):return z.reshape(do+di).transpose(ax+[n+j for j in ax]).reshape(dt,ds)
        for a,b,c in it.permutations(P.N[0],3):
            sg=F.signs(a,b,c);l=convert(contract(ck1[b],ck2[a],ci[c],O,rd1,rd2,cd1,cd2,gi,go));r=-convert(contract(ck1[b],ck2[a],I,co[c],rd1,rd2,cd1,cd2,gi,go));L+=sg*l;Adj+=sg*r;terms.append(dict(order=oi,legs=[a,b,c],sign=sg,L_norm=float(np.linalg.norm(l)),adj_norm=float(np.linalg.norm(r))))
        print('order',oi,'seconds',time.monotonic()-start,flush=True)
    B=16j/9*(L-Adj);row=C.rows[-1];k=row['block']
    with np.load(M.BASE/'rooted_open_EK.npz') as z:E=z[f'E{k}']
    spect=C.spect;Dspec=math.prod(M.gd(t,v) for v in spect);A=np.kron(2*E/3,np.eye(Dspec));do=tuple(M.gd(t,v) for v in C.order);di=tuple(M.gd(C.odd,v) for v in C.order);A=A.reshape(do+di).transpose(C.ax+[C.n+j for j in C.ax]).reshape(math.prod(do),math.prod(di));assert A.shape==B.shape
    info=dict(index=15,block=k,output_spins=list(t),shape=list(B.shape),B_rank=int(np.linalg.matrix_rank(B,tol=1e-10)),B_fro=float(np.linalg.norm(B)),A_rank=int(np.linalg.matrix_rank(A,tol=1e-10)),A_fro=float(np.linalg.norm(A)),terms=terms,method='Central contraction, L adjoint from CK anti-Hermitian algebra; reverse L not separately recomputed',tensor_regression_error=err,seconds=time.monotonic()-start)
    np.savez_compressed(HERE/'block_15.npz',B=B,A=A,L=L,Lr=Adj.conj().T,info=json.dumps(info));print('last block',{k:v for k,v in info.items() if k!='terms'},flush=True);C.assemble()
if __name__=='__main__':main()
