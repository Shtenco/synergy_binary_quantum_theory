"""Exact control of the reverse four-shell Schur criterion. Small rational systems."""
import sympy as s
from pathlib import Path
import json

def cost(G,F):
    U=G.pinv()
    if G*U*F!=F:return None
    return F.T*U*F

def reverse(G,head):
    assert G==G.T and G.rows>=head and (G.rows-head)%4==0
    for n in range(head+4,G.rows,4):
        assert G[n:, :n-4].is_zero_matrix
    while G.rows>head:
        A=G[:-4,:-4];E=G[:-4,-4:];D=G[-4:,-4:]
        U=D.pinv()
        assert E*U*D==E
        G=A-E*U*E.T
    return G

def test():
    count=0
    for p in (0,1,2):
        for n in (6,10,14,18,22):
            B=s.zeros(n)
            for j in range(n):
                B[j,j]=s.Rational(1,j+1)
                if j:B[j,j-1]=-s.Rational(j,j+1)**p/(j+1)
            G=B*B.T;F=s.eye(n)[:,0]
            S=reverse(G,6)
            c=cost(S,F[:6,:])
            assert c==cost(G,F)==s.Matrix([[sum(s.Rational(1,j)**(2*p) for j in range(1,n+1))]])
            count+=1
    for n in [10,14,18]:
        B=s.eye(n)
        B[2,:]=B[1,:]
        for j in range(6,n,4):
            B[j,j-1]=1
            B[j+1,:]=2*B[j,:]
        G=B*B.T
        S=reverse(G,6)
        for F in [s.eye(n)[:,1],B[:,:2]]:
            assert cost(S,F[:6,:])==cost(G,F)
            count+=1
    print(json.dumps(dict(exact_schur_cases=count,physical_Q4_tail_evaluated=False)))
if __name__=='__main__':test()
