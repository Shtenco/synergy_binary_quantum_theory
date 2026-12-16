"""Exact cost splitting and four-shell reduction on rational controls."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'recomputed'))
import sympy as s
import json
from four_shell import cost,reverse

def split(B,F,J):
    K=B*B.T
    R=J.T*K*J
    assert R.is_positive_definite
    T=J*R.inv()*J.T
    assert T*K*T==T
    G=F.T*T*F
    H=K-K*T*K
    L=F-K*T*F
    assert L[8:,:].is_zero_matrix and (J.T*L).is_zero_matrix
    assert H==B*(s.eye(B.cols)-B.T*T*B)*B.T
    S=reverse(H,8)
    a=cost(S,L[:8,:])
    b=cost(K,F)
    if a is None:
        assert b is None
        return 0
    assert G+a==b
    return 1

def run():
    counts=[0,0]
    for n in (8,12,16,20):
        for p in (1,2):
            A=s.zeros(n)
            for i in range(n):
                A[i,i]=s.Rational(1,i+1)
                if i>=2:A[i,i-2]=s.Rational(-p,i+1)
                if i+2<n:A[i,i+2]=s.Rational(1,3*(i+1))
            J=s.eye(n)[:,2:4]*s.Matrix([[1,2],[0,3]])
            for B in (A,A[:,1:]):
                for F in (s.eye(n)[:,0:2],A[:,2:4],A[:,1:3]):
                    counts[split(B,F,J)]+=1
    assert all(counts)
    print(json.dumps(dict(incompatible=counts[0],compatible=counts[1],physical_tail_evaluated=False)))
if __name__=='__main__':run()
