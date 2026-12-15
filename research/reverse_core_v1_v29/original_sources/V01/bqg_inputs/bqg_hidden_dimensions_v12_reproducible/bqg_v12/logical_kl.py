"""V12 selected-row logical KL audit and sector-balanced repair.
Keeps the V11 full active isometry, and optimizes its kernel orthogonal
freedom. Scalar compressions are checked on the ORIGINAL V46 code.
Not a proof of common H kernel or all products of error operators.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np, itertools as it, json, math
from pathlib import Path
from scipy.linalg import null_space,expm
from scipy.optimize import least_squares
H=Path(__file__).parent

def W46():
    O=[]
    for s in (1782,6030,1020):
        o=set()
        for p in it.permutations(range(4)):
            odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
            for t in range(16):
                q=[t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in range(16)];o.add(sum(1<<q[i] for i in range(16) if s>>i&1)^(65535*odd))
        O.append(sorted(o))
    assert [len(x) for x in O]==[96]*3 and len(set(sum(O,[])))==288
    W=np.zeros((2,)*16+(3,))
    # tensor vertex 0 is first, while integer bit 0 is least significant.
    for k,o in enumerate(O):
        for s in o:W[tuple((s>>i)&1 for i in range(16))+(k,)]=1/np.sqrt(96)
    return W

def main():
    z=np.load(H/'isometric_repair_matrices.npz');A=z['A'].imag;B=z['B'].imag;active=json.loads((H/'parallel_B_results.json').read_text())['active'];rest=[i for i in range(16) if i not in active]
    W=W46().transpose(active+rest+[16]).reshape(64,1024,3)
    D=np.einsum('api,bpj->ijab',W,W,optimize=True);comp=lambda G:np.einsum('ijab,ab->ij',D,G,optimize=True)
    assert np.linalg.norm(comp(np.eye(64))-np.eye(3))<1e-14
    Xold=z['X'];Gs=[comp((x.conj().T@x).real) for x in (Xold[:64],Xold[64:])];old=[float(np.linalg.norm(g-np.trace(g)/3*np.eye(3),2)) for g in Gs]
    X0=-np.linalg.pinv(A)@B;N=null_space(A);g=X0.T@X0;print('old defects',old,'cost max',np.linalg.eigvalsh(g)[-1],flush=True)
    assert np.linalg.norm(A@X0+B)<1e-10 and np.linalg.norm(A@N)<1e-10 and N.shape==(128,64)
    # Use fixed c=0.18; orthogonal freedom from Cayley rotations of 64d.
    c=0.18;d,Q=np.linalg.eigh(c*np.eye(64)-g);assert min(d)>0;S=(Q*np.sqrt(d))@Q.T
    # Compress to five independent traceless symmetric components.
    def traceless(M):return np.array([M[0,0]-M[2,2],M[1,1]-M[2,2],M[0,1],M[0,2],M[1,2]])
    def calc(U):
        X=X0+N@U@S;return X,traceless(comp(X[:64].T@X[:64]))
    rng=np.random.default_rng(20261212);basis=[]
    for j in range(64):
        for k in range(j):
            M=np.zeros((64,64));M[j,k]=1;M[k,j]=-1;basis.append(M)
    U=np.eye(64);history=[]
    # Analytic Jacobian in the tangent space: choose a minimal-norm correction.
    # Instead of numerical 2016-dimensional differentiation, compute all derivatives
    # from the compressed quadratic form using 5 gradient matrices.
    C5=np.stack([D[0,0]-D[2,2],D[1,1]-D[2,2],D[0,1],D[0,2],D[1,2]])
    C5=(C5+C5.transpose(0,2,1))/2
    def tangents(U,X):
        Y=N[:64]@U;X1=X[:64];G=np.stack([2*Y.T@X1@C@S.T for C in C5]);G=(G-G.transpose(0,2,1));return G
    def fval(U):return calc(U)[1]
    for i in range(25):
        X,r=calc(U);nr=np.linalg.norm(r);history.append(float(nr));print('step',i,nr,flush=True)
        if nr<1e-13:break
        G=tangents(U,X);inds=np.tril_indices(64,-1);J=G[:,inds[0],inds[1]];delta=-np.linalg.pinv(J)@r;K=np.zeros((64,64));K[inds]=delta;K=K-K.T
        for p in range(15):
            V=U@expm(K/(2**p));nn=np.linalg.norm(fval(V))
            if nn<nr:U=V;break
        else:break
    X,r=calc(U);G1=comp(X[:64].T@X[:64]);G2=comp(X[64:].T@X[64:]);J=tangents(U,X)[:,np.tril_indices(64,-1)[0],np.tril_indices(64,-1)[1]]
    normres=float(np.linalg.norm(X.T@X-c*np.eye(64)));rowres=float(np.linalg.norm(A@X+B));new=[float(np.linalg.norm(g-np.trace(g)/3*np.eye(3),2)) for g in (G1,G2)]
    out=dict(scope=__doc__,active=active,old_logical_label_defects=old,new_logical_label_defects=new,logical_branch_grams=[G1.tolist(),G2.tolist()],c=c,anchor_weight=1/(1+c),row_residual=rowres,active_isometry_residual=normres,orthogonal_defect=float(np.linalg.norm(U.T@U-np.eye(64))),iterations=len(history)-1,residual_history=history,tangent_jacobian_singular=np.linalg.svd(J,compute_uv=False).tolist(),logical_kl_test_pass=bool(max(new)<1e-10 and rowres<1e-10 and normres<1e-10))
    np.savez_compressed(H/'logical_kl_candidate.npz',A=A,B=B,X0=X0,N=N,S=S,U=U,X=X,W_active=W,C5=C5,logical_gram1=G1,logical_gram2=G2)
    (H/'logical_kl_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
