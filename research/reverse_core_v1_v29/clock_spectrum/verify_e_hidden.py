"""Independently verify the saved interval inverse certificates using exact rationals."""
from fractions import Fraction as F
from pathlib import Path
import json
def mat(x):return [[F(v) for v in r] for r in x]
def n2_upper(x):
    return max(sum(map(abs,r)) for r in x)*max(sum(map(abs,c)) for c in zip(*x))
def cert(c,r,y,lower):
    C,R,Y=map(mat,(c,r,y))
    assert all(x>=0 for a in R for x in a)
    n=len(Y);m=len(C)
    assert len(Y[0])==m and all(len(a)==n for a in C+R)
    D=[]
    for i in range(n):
        d=[]
        for j in range(n):
            a=abs(F(i==j)-sum(Y[i][k]*C[k][j] for k in range(m)))
            b=sum(abs(Y[i][k])*R[k][j] for k in range(m))
            d.append(a+b)
        D.append(d)
    e=n2_upper(D)
    assert e<F(1,10**8)
    assert lower**2*n2_upper(Y)<F(9999,10000)**2
    return e
R=json.loads(Path('e_hidden_rank.json').read_text())
for x in R:cert(x['matrix_center'],x['matrix_radius'],x['left_inverse'],F(x['sigma_local_lower']))
J=json.loads(Path('e_hidden_full_joint.json').read_text())
for x in J:cert(x['center'],x['radius'],x['left_inverse'],F(x['sigma_unweighted_lower']))
print('exact rational checks',len(R)+len(J),'/',len(R)+len(J))
