"""Exact Q(sqrt(3),i) rank certificate for the declared four-root Q4 port assignment.
Uses exact tensor coefficients emitted by bqg_reverse_core.py.
"""
import json,itertools as it
from pathlib import Path
import sympy as s
R=Path(__file__).parent
j=json.loads((R/'bqg_reverse_core_results.json').read_text())
Z=[s.sympify(x) for x in j['exact_tensor']];V=s.Matrix(2,16,Z).T*6/s.sqrt(7)
Y=s.Matrix([[1,-s.I],[1,s.I]])/s.sqrt(2)
M=(s.kronecker_product(Y,Y,Y,Y)*V*28/s.sqrt(7)).applyfunc(s.simplify)
r=s.sqrt(3)
def coeff(z):
 re,im=s.expand(z).as_real_imag();a,b,c,d=[s.expand(x) for x in [re.coeff(r,0),re.coeff(r,1),im.coeff(r,0),im.coeff(r,1)]]
 assert all(x.is_Integer for x in [a,b,c,d]);assert s.simplify(z-a-b*r-s.I*(c+d*r))==0
 return tuple(map(int,(a,b,c,d)))
def mul(x,y):
 a,b,c,d=x;e,f,g,h=y
 return (a*e+3*b*f-c*g-3*d*h,a*f+b*e-c*h-d*g,a*g+3*b*h+c*e+3*d*f,a*h+b*g+c*f+d*e)
def conj(x):return x[0],x[1],-x[2],-x[3]
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def expr(x):return x[0]+x[1]*r+s.I*(x[2]+x[3]*r)
mi=[[conj(coeff(M[a,b])) for b in range(2)] for a in range(16)]
O=[]
for seed in (1782,6030,1020):
 o=set()
 for p in it.permutations(range(4)):
  odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
  for t in range(16):
   u=[t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in range(16)]
   o.add(sum(1<<u[i] for i in range(16) if seed>>i&1)^(65535*odd))
 O.append(sorted(o))
A=[]
for bits in it.product(range(2),repeat=4):
 row=[]
 for o in O:
  acc=(0,0,0,0)
  for n in o:
   z=(1,0,0,0)
   for k,b in enumerate(bits):
    idx=sum(((n>>(4*k+h))&1)<<(3-h) for h in range(4));z=mul(z,mi[idx][b])
   acc=add(acc,z)
  row.append(expr(acc))
 A.append(row)
A=s.Matrix(A);G=(A.conjugate().T*A/(12544**2*96)).applyfunc(s.simplify)
assert G.is_hermitian
minors=[s.simplify(G[:k,:k].det()) for k in (1,2,3)]
assert all(m.is_positive for m in minors)
# compare to recorded numerical eigenvalues
import numpy as np
vals=np.linalg.eigvalsh(np.array(G.evalf(),dtype=complex))
assert np.max(np.abs(vals-np.array(j['q4_v46_comparison']['V46_Y_eigenlabels_to_real_coupling']['four_roots_depth1']['gram_eigenvalues'])))<1e-14
j['exact_four_root_overlap']={'gram':[[str(x) for x in row] for row in G.tolist()],'leading_principal_minors':[str(x) for x in minors],'determinant':str(minors[-1]),'positive_definite':True,'eigenvalues_numerical':vals.tolist(),'rank':3,'port_assignment':'four groups of four consecutive vertices; local Y eigenbasis matched to real recoupling; not a proven dynamical intertwiner'}
(R/'bqg_reverse_core_results.json').write_text(json.dumps(j,indent=2)+'\n')
print('Gram',G);print('minors',minors);print('rank 3 exact',vals)
