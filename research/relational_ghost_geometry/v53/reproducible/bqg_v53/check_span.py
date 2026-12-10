#!/usr/bin/env python3
"""Fast exact rank/Gram and numerical generalized spectrum. No old columns recomputed."""
import json,sys,itertools as it
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
import numpy as np
from scipy.linalg import eigvalsh
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE.parent/'bqg_v52'))
import verify_wilson_overlap as w
K=s.QQ.algebraic_field(s.I*s.sqrt(3))
def dm(A):return DomainMatrix.from_Matrix(A).convert_to(K).to_dense()
def mat(A):return A.to_Matrix()
def numer(A):return np.array(mat(A),dtype=complex)
def conjT(A):return dm(mat(A).H)
old=json.loads((HERE.parent/'bqg_v52'/'balanced_span_results.json').read_text());new=json.loads((HERE/'degree12_columns.json').read_text());a=new['anchor_indices'];sizes=new['orbit_sizes'];n=len(sizes)
R=[];rem={x for x in range(65536) if x.bit_count()==8}
while rem:
 o=w.orbit(min(rem));rem.difference_update(o);R.append(o)
assert sizes==list(map(len,R))==old['orbit_sizes']; owner={x:i for i,o in enumerate(R) for x in o}
C=dm(s.Matrix.hstack(*[s.Matrix([s.sympify(v) for v in r['coefficients']]) for r in old['product_orbits']+new['orbits']]));piv=C.rref()[1];F=C.extract(range(n),list(piv));D=dm(s.diag(*[s.Rational(1,x) for x in sizes]));FH=conjT(F);G=FH*D*F;Gi=G.inv();A=F.extract(a,range(F.shape[1]));AH=conjT(A);J=A*Gi*AH* K.convert(s.Rational(1,96)); jn=numer(J); je=np.linalg.eigvalsh(jn)
other=[i for i in range(n) if i not in a];inter=F.shape[1]-F.extract(other,range(F.shape[1])).rank();r12=C.extract(range(n),range(len(old['product_orbits']),C.shape[1])).rank();print('rank',r12,F.shape[1],'intersection',inter,'anchor spectrum',je,flush=True)
T=s.zeros(n)
for i,o in enumerate(R):
 x=o[0]
 for u,v in w.E:
  mask=(1<<u)|(1<<v)
  if (x&mask).bit_count()==1:T[i,owner[x^mask]]+=1
assert T.T*s.diag(*sizes)==s.diag(*sizes)*T
T=dm(T.T);TF=T*F;rankT=TF.rank();assert rankT==F.shape[1]; print('T injective',rankT,flush=True)
# Diagnostic Schur over original 3 anchor coefficients, minimizing norm of T on all L with fixed anchor.
# A gives unnormalized orbit sums; normalized anchor is A/sqrt(96).
Q=conjT(TF)*D*TF; Qinv=Q.inv(); S=(A*Qinv*AH).inv()*K.convert(96);Sn=numer(S);se=np.linalg.eigvalsh(Sn);print('T fixed-anchor Schur',se,flush=True)
# Minimum-norm projected code is a 3D image of the anchor. Its Gram J.
# Local compression using generalized eigenspectrum Qloc against J, exact nonproportional test.
P=F*Gi*AH; Jraw=A*Gi*AH;PH=conjT(P);local=[];Fnum=numer(F);Gn=numer(G)
for j in [1,3,7,15]:
 vals=[s.Rational(sum((-1)**((x&((1<<0)|(1<<j))).bit_count()%2) for x in o),len(o)) for o in R]; Z=dm(s.diag(*vals)); Qloc=PH*D*Z*P
 H=mat(Qloc); JJ=mat(Jraw);test=Qloc* K.convert(JJ[0,0])-Jraw*K.convert(H[0,0]);nonscalar=not test.is_zero_matrix
 ev=eigvalsh(numer(Qloc),numer(Jraw));evL=eigvalsh(Fnum.conj().T@np.diag(np.array(vals,dtype=float)/np.array(sizes))@Fnum,Gn);local.append(dict(pair=[0,j],projected_code_eigenvalues=ev.tolist(),nonscalar_exact=nonscalar,span_scalar_interval=[float(evL[2]),float(evL[-3])]))
 print('ZZ',j,'projected code',ev,'nonscalar',nonscalar,flush=True)
# Historical shape diagnostic and V40 lower bound applied, not rerun.
shape=48-1.5*eigvalsh(Fnum.conj().T@np.diag(1/np.array(sizes))@numer(TF),Gn)
lam=2.455792722865183; bound=(4/9)*lam/je; print('shape range',min(shape),max(shape),'conditional H fixed-anchor residual lower',np.sqrt(min(bound)),flush=True)
out=dict(scope='Exact degree-12 balanced invariant all-half projection, original T diagnostic; V40 lower bound applied conditionally, no full H or mixed spin calculation.',degree12_count=2096,orbit_count=26,degree12_rank=r12,cumulative_rank=F.shape[1],pivot_columns=list(piv),code_intersection_dim=inter,anchor_overlap_eigenvalues=je.tolist(),mean_anchor_weight=float(np.mean(je)),anchor_overlap_gram=[[str(x) for x in row] for row in mat(J).tolist()],minimum_fixed_anchor_norm_squared_eigenvalues=np.linalg.eigvalsh(np.linalg.inv(jn)).tolist(),exchange_rank=rankT,exchange_joint_kernel_dim=0,diagnostic_fixed_anchor_schur_rank=S.rank(),diagnostic_fixed_anchor_schur_eigenvalues=se.tolist(),diagnostic_fixed_anchor_schur_matrix=[[str(x) for x in row] for row in mat(S).tolist()],projected_code_local_tests=local,shape_range=[float(min(shape)),float(max(shape))],archived_V40_lambda=lam,conditional_H_schur_lower_eigenvalues=sorted(bound.tolist()),conditional_H_unit_anchor_residual_lower=float(np.sqrt(min(bound))))
(HERE/'span_results.json').write_text(json.dumps(out,indent=2)+'\n')
