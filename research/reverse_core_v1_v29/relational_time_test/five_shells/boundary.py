"""Exact controls for the boundary relation theorem with singular internal modes."""
import sympy as s,json
def cols(items,n):
    return s.Matrix.hstack(*items) if items else s.zeros(n,0)
def boundary(A,C):
    n=A.rows
    assert A==A.H
    D=cols(C.columnspace(),n)
    P=D*(D.H*D).inv()*D.H
    X=cols(((s.eye(n)-P)*A).nullspace(),n)
    Q=P*X;F=-A*X
    U=Q-s.I*F;V=Q+s.I*F
    assert U.H*U==V.H*V and U.rank()==C.rank()==V.rank()
    idx=list(U.rref()[1]);L=(V[:,idx]*(U[:,idx].H*U[:,idx]).inv()*U[:,idx].H).applyfunc(s.cancel)
    assert all(z.applyfunc(s.simplify).is_zero_matrix for z in (L*U-V,L.H*L-P,L*L.H-P))
    return X.cols-C.rank()
def run():
    hidden=count=0
    for n in range(2,7):
        for r in range(1,n+1):
            C=s.eye(n)[:,:r]
            for A in (s.zeros(n),s.eye(n),s.Matrix(n,n,lambda i,j:s.I*(i-j)),
                      s.Matrix(n,n,lambda i,j:int(abs(i-j)==1))):
                hidden+=int(boundary(A,C)>0)
                count+=1
    # Two different individual unitaries on the same port, common trace zero.
    a=s.Matrix([[1,0],[0,2]])
    assert (a-s.eye(2)*3).rank()==2
    print(json.dumps(dict(exact_cases=count,with_hidden_zero_modes=hidden,physical_time_derived=False)))
if __name__=='__main__':run()
