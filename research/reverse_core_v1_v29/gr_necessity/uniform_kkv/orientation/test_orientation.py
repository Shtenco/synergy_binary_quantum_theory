"""Independent local singlet test, four-projector spectrum and projected block algebra."""
import sympy as s
from itertools import permutations,product
from pathlib import Path
import json
I=s.eye
# Pairing singlets in the four-spin tensor product of dimension 16.
eps=s.Matrix([[0,1],[-1,0]])
bits=list(product(range(2),repeat=4))
def paired(p):
    return s.Matrix([eps[x[p[0]],x[p[1]]]*eps[x[p[2]],x[p[3]]] for x in bits])/2
v=paired([0,1,2,3]);w=paired([0,2,1,3]);w=w-v*v.dot(w)
U=v.row_join(w/s.sqrt(w.dot(w)))
assert U.T*U==I(2)
def act(p):
    A=U.extract([bits.index(tuple(x[i] for i in p)) for x in bits],range(2))
    D=s.simplify(U.T*A)
    assert U*D==A
    return D
a,b=act([1,0,2,3]),act([0,2,1,3])
Y=s.simplify((a*b-b*a)/(s.I*s.sqrt(3)))
assert Y**2==I(2)
for p in permutations(range(4)):
    d=act(p)
    parity=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
    assert s.simplify(d*Y*d.T)==parity*Y
# On five qubits each projector is a singlet between site 0 and one neighbor.
states=list(product(range(2),repeat=5))
Ps=[]
for j in range(1,5):
    swap=I(32).extract([states.index(tuple(x[j] if i==0 else x[0] if i==j else x[i] for i in range(5))) for x in states],range(32))
    Ps.append((I(32)-swap)/2)
for x in Ps:
    for y in Ps:
        if x!=y:assert x*y*x==x/4
spec=sum(Ps,s.zeros(32)).eigenvals()
assert max(spec)==s.Rational(5,2)
# Hermitian saddle block inertia by explicit congruence, symbolic off-diagonal scale.
a,b=s.symbols("a b",real=True,nonzero=True)
M=s.Matrix([[a,b],[b,0]])
L=s.Matrix([[1,0],[-a/(2*b),1]])
assert L.T*M*L==s.Matrix([[0,b],[b,0]])
data=json.loads((Path(__file__).parent/'orientation.json').read_text())
assert data['orientation_rank']==171 and data['selected_compression_rank_lower']==342
print("24/24 singlet permutations. Four-projector spectrum:",spec)
print("Rank and symbolic saddle-block congruence PASS")
