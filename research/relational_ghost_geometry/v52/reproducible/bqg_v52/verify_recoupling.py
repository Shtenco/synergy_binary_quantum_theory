#!/usr/bin/env python3
"""Independent exact Casimir and holonomy normalization checks for V52."""
import itertools as it,json
from pathlib import Path
import sympy as s
from verify_wilson_overlap import C,gi,eps
I=s.eye(2);e=s.Matrix(eps);c=[s.Matrix(x.reshape(8,2)) for x in C]
P=sum((s.Rational(int(gi[a,b]),3)*c[a]*c[b].T for a,b in it.product(range(2),repeat=2)),s.zeros(8))
def swap(a,b):
 M=s.zeros(8)
 for j in range(8):
  v=list(map(int,f'{j:03b}'));v[a],v[b]=v[b],v[a];M[int(''.join(map(str,v)),2),j]=1
 return M
assert P==(3*s.eye(8)-sum((swap(a,b) for a,b in it.combinations(range(3),2)),s.zeros(8)))/3
assert P*P==P and P.trace()==4
# Four exact SU(2) matrices with rational complex entries.
def u(a,b,c,d):
 n=s.sqrt(a*a+b*b+c*c+d*d)
 return s.Matrix([[a+b*s.I,c+d*s.I],[-c+d*s.I,a-b*s.I]])/n
U=[u(1,2,2,0),u(2,1,0,2),u(0,1,2,2),u(2,0,2,1)]
for h in U:
 F=h*e;F3=s.kronecker_product(F,F,F)
 assert (F3*P-sum((s.Rational(int(gi[a,b]),3)*c[a]*F*c[b].T for a,b in it.product(range(2),repeat=2)),s.zeros(8))).applyfunc(s.simplify)==s.zeros(8)
 assert h.det().simplify()==1 and (h*h.H).applyfunc(s.simplify)==I
# Plaquette orientation in Q4: ascending, ascending, descending, descending.
F=[h*e for h in U]
trace=(U[0]*U[1]*U[2].inv()*U[3].inv()).trace().simplify()
# Each vertex pairs incoming and outgoing endpoint using epsilon. Two forward minus signs cancel.
Z=0
for a,b,c,d,p,q,r,t in it.product(range(2),repeat=8):
 Z+=F[0][a,b]*F[1][c,d]*F[2][p,q]*F[3][r,t]*e[r,a]*e[b,c]*e[d,q]*e[p,t]
# F3 stores lower vertex endpoint first, hence check actual directed assignment explicitly.
assert s.simplify(Z-trace)==0,(Z,trace)
result={'scope':'Exact local SU2 checks; no physical Hamiltonian','spin_half_isotypic_rank':P.rank(),'casimir_projector_identity':True,'fundamental_recoupling_tests':len(U),'plaquette_trace_identity':True,'trace_example':str(trace)}
Path(__file__).with_name('recoupling_results.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
