"""Exact small-matrix tests of the support compression theorem. No physical spectrum supplied."""
import sympy as s
from itertools import product

def inertia(A):
    # Real rational symmetric elimination including indefinite off-diagonal pairs.
    A=s.Matrix(A)
    assert A==A.T and all(x.is_Rational for x in A)
    pos=neg=0
    while A.rows:
        k=next((i for i,x in enumerate(A.diagonal()) if x),None)
        if k is None:
            edge=next(((i,j) for i in range(A.rows) for j in range(i) if A[i,j]),None)
            if edge is None:break
            i,j=edge
            A[i,:]+=A[j,:];A[:,i]+=A[:,j];k=i
        A.row_swap(0,k);A.col_swap(0,k)
        if A[0,0]>0:pos+=1
        else:neg+=1
        A=A[1:,1:]-A[1:,:1]*A[:1,1:]/A[0,0]
    return pos,neg,A.rows

def compress(G,J):
    # Input G must be the LIMIT Gram, or just a diagnostic at finite cutoff.
    assert inertia(G)[1]==0
    return inertia(G*J*G)

def test():
    I=s.eye(2);Z=s.zeros(2)
    J=Z.row_join(I).col_join(I.row_join(Z))
    W=s.eye(6)[:,:4]
    count=0
    for mask in product([0,1],repeat=6):
        U=s.eye(6)
        for i,j in [(0,2),(1,4),(3,5)]:
            U[i,i]=U[j,j]=s.Rational(3,5)
            U[i,j]=s.Rational(4,5);U[j,i]=-U[i,j]
        P=U*s.diag(*mask)*U.T
        G=W.T*P*W
        r=G.rank()
        direct=inertia(P*W*J*W.T*P)
        reduced=compress(G,J)
        assert direct[:2]==reduced[:2]
        assert min(direct[:2])>=r-2
        count+=1
    # Anchor survives but the compressed operator vanishes.
    G=s.diag(1,1,0,0)
    assert compress(G,J)==(0,0,4)
    for t in [1,10,100,10**6]:
        R=s.diag(1,1,s.Rational(1,t+1),s.Rational(1,t+1))
        assert compress(R,J)==(2,2,0)
    # First-layer trial form with arbitrary upper block and full mixed rank.
    for h in [s.diag(0,0),s.diag(-4,7),s.Matrix([[3,4],[4,5]])]:
        C=s.Matrix([[2,1],[1,3]])
        assert inertia(h.row_join(C.T).col_join(C.row_join(Z)))==(2,2,0)
    print(count,'orthogonal projections; 3 saddle forms; 4 regularizations and singular limit PASS')
if __name__=='__main__':test()
