"""Clock-branch audit. Exact arithmetic, re-running both Q4 character calculations."""
from pathlib import Path
import sys,subprocess,json
from fractions import Fraction as F
import sympy as s
src=Path(sys.argv[1])
def run(path):
    return json.loads(subprocess.check_output([sys.executable,str(path)]))
o=run(src/'orientation.py')
r=run(src/'all_roots/roots.py')
a=o['orientation_rank']
n=r['paired']
e=n-a
assert (a,e,n)==(171,2126,2297)
half=s.Rational(1,2)
g=s.Rational(23,16)
# Even and odd coordinates, with opposite phases on the odd factor.
L=s.eye(2).col_join(s.eye(2))/s.sqrt(2)
R=s.eye(2).col_join(-s.eye(2))/s.sqrt(2)
flux=s.diag(1,g,g,g)
assert L.T*R==s.zeros(2)
for E in (L,R):
    assert E.T*flux*E==s.diag(s.Rational(39,32),g)
    assert E.T*s.diag(32,40,40,40)*E==s.diag(36,40)
# Positive joint Gram permits any two readings. Singular graph Gram can
# determine the second amplitude, while an unequal norm need not be unitary.
def predict(C,D):
    p=C*C.T
    cross=D*C.T
    U=cross*p.pinv()
    B=D-U*C
    S=D*D.T-cross*p.pinv()*cross.T
    assert S==B*B.T
    assert C.col_join(D).rank()==C.rank()+S.rank()
    return U,S
controls=0
for m in range(1,6):
    I=s.eye(m)
    V=I[:,list(reversed(range(m)))]
    for t in (-3,-1,0,1,2):
        A=I.row_join(s.zeros(m))
        B=V.row_join(t*I)
        U,S=predict(A,B)
        assert U==V and S==t*t*I
        if t:
            G=A.col_join(B)
            for J in (I,V,-I):
                h=G.inv()*I.col_join(J)
                assert A*h==I and B*h==J
        else:
            assert U.T*U==I and A.T*A==B.T*B
        controls+=1
    U,S=predict(I,2*I)
    assert S==s.zeros(m) and U.T*U!=I
    controls+=1
    U,S=predict(I[:,:-1],V[:,:-1])
    assert S==s.zeros(m) and U.rank()==m-1
    controls+=1
# 171 two-dimensional blocks give the maximum possible rank of flux change.
J=s.Matrix([[0,1],[1,0]])
h=L.T*flux*L
change=J.T*h*J-h
assert change==s.diag(s.Rational(7,32),-s.Rational(7,32))
# A global unitary prediction does not imply a change of this flux.
assert s.diag(1,-1)*h*s.diag(1,-1)==h
k=F(179,10000)**2/3
gamma=k*F(131,200)
d2=3**13
first=gamma/(gamma+d2*16*10**18*19**15+k)
assert first>F(180644,10**54)
print(json.dumps(dict(branch_dimension=n,homogeneous=a,other=e,
    scalar_flux={'39/32':a,'23/16':e},total_spin={'36':a,'40':e},
    flux_change_norm_max='7/32',flux_change_rank_max=2*a,
    first_layer_predictor_residual_gram_lower=str(first),
    first_layer_unscaled_spin_readout_lower=str(first/d2),
    exact_prediction_controls=controls,full_kernel_evaluated=False),indent=2))
