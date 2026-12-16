"""Exact finite row gate. B is restricted to free inputs in an orthonormal basis."""
import sympy as s
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from compression import inertia

def step(P,X,B,F):
    # P = orthogonal projector onto remaining free directions, X current minimum correction
    D=B*P
    E=F+B*X
    Y=-D.pinv()*E
    if D*Y+E!=s.zeros(*E.shape):raise ValueError("incompatible residual")
    assert P*Y==Y and X.T*Y==s.zeros(X.cols)
    Q=P-D.pinv()*D
    assert Q.T==Q and Q*Q==Q
    return Q,X+Y,Y.T*Y

def gate(n,delta):
    assert len(delta)>=5 and n>=5
    rho=(1/s.Integer(n)**2)/sum(1/s.Integer(n-i)**2 for i in range(1,5))
    prev=sum(delta[-5:-1],s.zeros(delta[-1].rows))
    return inertia(rho*prev-delta[-1])[1]==0

def test():
    # Compact bidiagonal family: Y_n has length n^-p for unit input.
    for p in (0,1,2):
        d=16; P=s.eye(d);X=s.zeros(d,1);D=[]
        for n in range(1,d+1):
            b=s.zeros(1,d);b[0,n-1]=s.Rational(1,n)
            if n>1:b[0,n-2]=-s.Rational(n-1,n)**p/n
            f=s.Matrix([int(n==1)])
            P,X,inc=step(P,X,b,f);D.append(inc)
            assert inc[0]==s.Rational(1,n)**(2*p)
            if n>=5:assert gate(n,D)==(p>=1)
    P=s.eye(3); X=s.zeros(3,2)
    P,X,_=step(P,X,s.Matrix([[1,1,0],[2,2,0]]),s.Matrix([[1,0],[2,0]]))
    P,X,_=step(P,X,s.Matrix([[1,0,1]]),s.Matrix([[0,1]]))
    try:step(P,X,s.Matrix([[1,0,1]]),s.Matrix([[1,1]]))
    except ValueError:pass
    else:raise AssertionError
    print('48 exact increments, 36 ratio tests, 2 coupled steps and incompatible row PASS')
if __name__=='__main__':test()
