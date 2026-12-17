import json
from fractions import Fraction as F
import sympy as s
from pathlib import Path
p=Path(__file__).parent
b=json.loads((p/'branches.json').read_text())
r=json.loads((p/'prediction.json').read_text())[1]
n=b['branch_dimension']; m=b['other']
assert n==2297 and m==2126 and r['mode']=='weighted'
t=1-F(32041,300000000)/44
d=2*t/(1+t)
assert d==F(r['delta_lower'])
a=F(b['first_layer_predictor_residual_gram_lower'])
assert 0<a<d<1
print('trace loss >=',m*d+(n-m)*a,'>',float(m*d)-1e-9)
print('HS norm loss >=',float(m*d*d)**0.5)
def test(B,k):
 G=B*B.H; J=s.diag(*([1]*k+[-1]*k)); A=G[:k,:k]
 if A.det()==0:return False
 U=G[k:,:k]*A.inv()
 return (G*J*G).is_zero_matrix, B[k:,:]==U*B[:k,:] and U.H*U==s.eye(k)
count=0
for k in range(1,9):
 I=s.eye(k);Z=s.zeros(k)
 for j in range(1,6):
  V=s.Matrix([j+i for i in range(k)])
  U=s.I*(I-2*V*V.H/(V.H*V)[0])
  X=I+V*V.H
  for Y,L,w in [(U*X,Z,True),(2*U*X,Z,False),(U*X,V*V.H,False),(Z,I,False)]:
   B=X.row_join(Z).col_join(Y.row_join(L))
   assert test(B,k)==(w,w)
   count+=1
print('exact graph controls',count)
