#!/usr/bin/env python3
"""Exact local spin-half metric and necessary graded HDA bound from V22 returns."""
import itertools as it,json,math
from pathlib import Path
import sympy as s
import numpy as np
HERE=Path(__file__).resolve().parent
I=s.eye(2); X=s.Matrix([[0,1],[1,0]]); Y=s.Matrix([[0,-s.I],[s.I,0]]); Z=s.diag(1,-1)
J=[[s.kronecker_product(*[p/2 if a==v else I for a in range(4)]) for p in (X,Y,Z)] for v in range(4)]
S=s.Matrix([0,1,-1,0])/s.sqrt(2); T=s.Matrix([0,1,1,0])/s.sqrt(2); pp=s.Matrix([1,0,0,0]); mm=s.Matrix([0,0,0,1]);B=s.Matrix.hstack(s.kronecker_product(S,S),(s.kronecker_product(pp,mm)+s.kronecker_product(mm,pp)-s.kronecker_product(T,T))/s.sqrt(3))
assert s.simplify(B.H*B)==I
Q=[[s.simplify(B.H*sum((J[a][k]*J[b][k] for k in range(3)),s.zeros(16))*B) for b in range(3)] for a in range(3)]
G=s.BlockMatrix(Q).as_explicit(); assert G==G.H
sp=G.eigenvals();assert all(x>=0 for x in sp)
# normalized volume orientation states in this CG basis
states=[]
for sign in (1,-1):
 c=s.Matrix([1,sign*s.I])/s.sqrt(2);q=s.Matrix(3,3,lambda a,b:s.simplify((c.H*Q[a][b]*c)[0]));g=s.simplify(2*s.sqrt(q.det())*q.inv());states.append({'sign':sign,'mean_flux_gram':str(q),'mean_gram_det':str(q.det()),'effective_metric':str(g)})
# full finite form: E and normalized Lorentzian B have opposite parity; target single-loop D times flux metric is odd.
R=np.load(HERE/'symmetric_return_grams.npz')['E']; rows=[]
for v,w in it.combinations(range(5),2):
 C=(R[v,w]-R[w,v])/1j;n=float(np.linalg.norm(C,2));rows.append({'pair':[v,w],'E_commutator_norm':n,'necessary_B_column_norm_product':2*n/9,'necessary_max_of_two_B_column_norms':math.sqrt(2*n/9)})
r={'scope':'Exact kinematical metric and conditional necessary grading test, not a physical D or Lorentzian computation','block_metric_spectrum':{str(x):n for x,n in sp.items()},'block_metric_rank':G.rank(),'block_metric_dimension':6,'block_metric_determinant':str(G.det()),'orientation_states':states,'HDA_even_cancellation_bounds':rows}
(HERE/'metric_and_grading_results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
