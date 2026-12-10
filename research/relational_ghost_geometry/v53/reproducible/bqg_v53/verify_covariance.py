#!/usr/bin/env python3
"""Independent degree-12 orbit transformations, and five-hit Casimir projector check."""
import itertools as it,json
from pathlib import Path
import numpy as np
import sympy as s
import verify_degree12 as d
H=Path(__file__).resolve().parent
r=json.loads((H/'degree12_columns.json').read_text())
# Different representative from each orbit. Singleton would not test covariance.
for k,o in enumerate(r['orbits']):
 p=tuple(o['representative']);orbit=sorted({tuple(sorted(q[i] for i in p)) for q in d.pg});assert len(orbit)==o['orbit_size']
 alt=orbit[-1];assert alt!=p
 v,_=d.coeff(alt);assert all(s.expand(a-s.sympify(b))==0 for a,b in zip(v,o['coefficients'])),(k,alt)
# Casimir of five spin halves: J^2=3/4,15/4,35/4; select 3/4.
n=5;X=s.Matrix([[0,1],[1,0]]);Y=s.Matrix([[0,-s.I],[s.I,0]]);Z=s.diag(1,-1)
J=[]
for P in (X,Y,Z):J.append(sum((s.kronecker_product(*[P if i==j else s.eye(2) for i in range(n)]) for j in range(n)),s.zeros(2**n))/2)
Q=sum((j*j for j in J),s.zeros(2**n));I=s.eye(2**n);P=(Q-s.Rational(15,4)*I)*(Q-s.Rational(35,4)*I)/24
C=d.C[5].reshape(5,-1,2);F=s.Matrix(C.transpose(1,0,2).reshape(32,-1));G=F.T*F;P2=F*G.inv()*F.T
assert P==P2 and P.trace()==10 and P*P==P
out={'degree12_orbit_covariance_checks':len(r['orbits']),'all_checks_pass':True,'five_hit_projector_rank':P.rank(),'five_hit_casimir_projector_exact_match':True}
(H/'covariance_results.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
