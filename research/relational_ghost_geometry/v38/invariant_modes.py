#!/usr/bin/env python3
"""V38: exact integer audit of signed S5 invariant K5 sector, measured Euclidean spectrum.
No physical Hamiltonian, time generator or particle identification is assumed.
"""
import itertools as it, json, hashlib, sys
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent

def parity(p):return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
def kron(xs):
    a=np.ones((1,1),dtype=xs[0].dtype)
    for b in xs:a=np.kron(a,b)
    return a

def exact_group():
    # Local unnormalized columns have squared norms 4,12. All calculations
    # use integer coordinates; recouplings scaled by 2 and global action by 32.
    sing=np.array([0,1,-1,0],dtype=np.int64);trip=np.array([0,1,1,0],dtype=np.int64)
    pp=np.array([1,0,0,0],dtype=np.int64);mm=np.array([0,0,0,1],dtype=np.int64)
    B=np.column_stack([np.kron(sing,sing),2*np.kron(pp,mm)+2*np.kron(mm,pp)-np.kron(trip,trip)])
    assert np.array_equal(B.T@B,np.diag([4,12]))
    rec={}
    for p in it.permutations(range(4)):
        F=np.stack([b.reshape(2,2,2,2).transpose(p).ravel() for b in B.T],axis=1)
        n=2*(B.T@F);d=np.array([4,12])[:,None]
        assert not np.any(n%d);rec[p]=n//d
        assert np.array_equal(B@rec[p],2*F)
    ns=[tuple(w for w in range(5) if w!=v) for v in range(5)]
    I=np.eye(32,dtype=np.int64);U={}
    for g in it.permutations(range(5)):
        ig=np.argsort(g);perm=I.reshape([2]*5+[32]).transpose(tuple(ig)+(5,)).reshape(32,32);loc=[None]*5
        for v in range(5):loc[g[v]]=rec[tuple(ns[v].index(int(ig[w])) for w in ns[g[v]])]
        U[g]=parity(g)*kron(loc)@perm
    # All products with transposition generators (1200 exact checks).
    gen=[g for g in U if sum(x!=i for i,x in enumerate(g))==2]
    for g,u in U.items():
        for h in gen:assert np.array_equal(u@U[h],32*U[tuple(g[i] for i in h)])
    Q=sum(U.values());d=32*120
    assert np.array_equal(Q@Q,d*Q) and np.trace(Q)==2*d
    D=kron([np.diag([1,3]).astype(np.int64)]*5)
    assert np.array_equal(D@Q,Q.T@D)
    return Q,d,D,U

def exact_audit(Q,d,D):
    # X and Y are scaled by sqrt(3); Y additionally divided by i. The
    # scaling does not affect zero, scalar or rank tests. Coordinates are
    # related to the orthonormal basis by diag(1,sqrt(3)) at each node.
    pa={'I':np.eye(2,dtype=np.int64),'X':np.array([[0,3],[1,0]],dtype=np.int64),
        'Y':np.array([[0,-3],[1,0]],dtype=np.int64),'Z':np.diag([1,-1]).astype(np.int64)}
    rows=[]
    for w in map(''.join,it.product('IXYZ',repeat=5)):
        if sum(c!='I' for c in w)>3:continue
        A=Q@kron([pa[c] for c in w])@Q
        scalar=np.array_equal(2*A,np.trace(A)//d*Q) if np.trace(A)%d==0 else False
        rows.append((w,A,scalar))
        if sum(c!='I' for c in w)==1:assert not np.any(A)
        if sum(c!='I' for c in w)<=2 and w.count('Y')%2:assert not np.any(A)
    A=next(a for w,a,s in rows if w=='YXZII')
    # scaled operator = (sqrt(3)Y/i)*(sqrt(3)X)*Z = -3i Y X Z.
    # P OI P has squared eigenvalue 1/10; A= -3i*d^2 * P OI P.
    # Use exact rational traces via Python big integers to avoid overflow.
    tr2=sum(int(A[i,j])*int(A[j,i]) for i in range(32) for j in range(32))
    assert 5*tr2==-9*d**4 and np.trace(A)==0
    # A^2=-9*d^4/10 P (check every entry, Python integer).
    for i in range(32):
        for j in range(32):
            assert 10*sum(int(A[i,k])*int(A[k,j]) for k in range(32))==-9*d**3*int(Q[i,j])
    # Exact rank of traceless compression on the code; use a 2x2 minor of
    # independent columns to get rational coordinates for every operator.
    import sympy as sp
    C=sp.Matrix(Q.tolist());cols=C.columnspace();assert len(cols)==2
    V=sp.Matrix.hstack(*cols);i,j=next((i,j) for i,j in it.combinations(range(32),2) if V[[i,j],:].det()!=0)
    L=V[[i,j],:].inv(); vv=np.array(V.tolist(),dtype=np.int64)
    def traceless_vector(A):
        K=L*sp.Matrix((A@vv)[[i,j],:].tolist());return sp.Matrix([K[0,0]-K[1,1],K[0,1],K[1,0]])
    rank={};counts={}
    for k in range(1,4):
        rr=[(w,a,s) for w,a,s in rows if sum(c!='I' for c in w)==k]
        counts[str(k)]=sum(not s for w,a,s in rr)
        for lab,pred in [('all',lambda w:True),('metric',lambda w:'Y' not in w)]:
            vectors=[traceless_vector(a) for w,a,s in rr if pred(w) and not s]
            rank[f'{lab}_{k}']=sp.Matrix.hstack(*vectors).rank() if vectors else 0
    assert rank=={'all_1':0,'metric_1':0,'all_2':2,'metric_2':1,'all_3':3,'metric_3':2}
    return {'representation_products':1200,'projector_rank':2,'one_site_nonidentity_exact_zero':15,'two_site_odd_Y_exact_zero':40,'non_scalar_compressions_by_weight':counts,'traceless_ranks_exact':rank,'OI_word':'YXZII','OI_compressed_eigenvalues_exact':['-1/sqrt(10)','+1/sqrt(10)']}

def numeric_audit(Q,d,D):
    pa={'I':np.eye(2,dtype=complex),'X':np.array([[0,1],[1,0]],complex),'Y':np.array([[0,-1j],[1j,0]],complex),'Z':np.diag([1,-1]).astype(complex)}
    def word(w):return kron([pa[c] for c in w])
    norms=np.sqrt(np.diag(D));P=(norms[:,None]*(Q/d))/norms[None,:]
    e,V=np.linalg.eigh(P);W=V[:,e>.5];assert W.shape==(32,2)
    O=W.T@word('YXZII')@W
    O=O/np.sqrt(np.trace(O@O).real/2)
    e,U=np.linalg.eigh(O);states=W@U
    contrast=np.outer(states[:,1],states[:,1].conj())-np.outer(states[:,0],states[:,0].conj())
    low=[]
    for w in map(''.join,it.product('IXYZ',repeat=5)):
        if sum(c!='I' for c in w)<=2:low.append(abs(np.trace(word(w)@contrast)))
    out={'two_state_max_difference_all_weight_le_2':float(max(low)),'normalized_information_expectations':np.linalg.eigvalsh(O).tolist(),'archives':{}}
    for lab,path in [('original',ROOT/'bqg_v20'/'return_grams.npz'),('symmetric',ROOT/'bqg_v22'/'symmetric_return_grams.npz')]:
        with np.load(path) as z:R=z['E']
        M=sum(R[k,k] for k in range(5));K=W.T@M@W;ev,S=np.linalg.eigh(K)
        # M_E is NOT a physical generator; only conditional two-level spectral diagnostic.
        assert np.linalg.norm(K.imag)<1e-10;S=S.real
        m=[(abs((S.T@(W.T@word(w)@W)@S)[1,0]),w) for w in map(''.join,it.product('IXZ',repeat=5)) if sum(c!='I' for c in w)==2]
        _,mw=max(m);G=W.T@word(mw)@W
        a=np.array([(S.T@G@S)[0,1],(S.T@O@S)[0,1]]);res=np.outer(a,a.conj())
        out['archives'][lab]={'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'invariant_master_eigenvalues':ev.tolist(),'master_gap':float(ev[1]-ev[0]),'invariant_leakage':float(np.linalg.norm((np.eye(32)-P)@M@W)), 'even_H_residual_lower':float(2/3*np.sqrt(ev[0])), 'best_two_site_metric_word':mw, 'metric_transition_abs':float(abs(a[0])), 'normalized_information_transition_abs':float(abs(a[1])), 'single_transition_residue_eigenvalues':np.linalg.eigvalsh(res).tolist(),'single_transition_residue_rank':int(np.linalg.matrix_rank(res,tol=1e-10)), 'opposite_information_spectral_probabilities_compressed':(abs(S.T@U)**2).tolist()}
    return out

if __name__=='__main__':
    Q,d,D,U=exact_group();r={'scope':'Exact finite signed S5 projection; numerical archived open E forms. Not physical kernel or particle spectrum.','exact':exact_audit(Q,d,D),'numeric':numeric_audit(Q,d,D)}
    p=HERE/'invariant_modes_results.json';p.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
