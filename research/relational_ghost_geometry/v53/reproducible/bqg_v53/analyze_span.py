#!/usr/bin/env python3
"""Rank, code containment, shape/collective exchange and geometric-anchor Schur tests.
Exact algebra over Q(sqrt(-3)); archived V52 columns not recomputed.
"""
import json,sys
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
import numpy as np
from scipy.linalg import eigvalsh
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'bqg_v52'))
import verify_wilson_overlap as w
K=s.QQ.algebraic_field(s.sqrt(3)*s.I)
def dm(A):return DomainMatrix.from_Matrix(A).convert_to(K)
def rank(A):return dm(A).rank()
def inv(A):return dm(A).inv().to_Matrix()
def mm(A,B):return (dm(A)*dm(B)).to_Matrix()
old=json.loads((HERE.parent/'bqg_v52'/'balanced_span_results.json').read_text());new=json.loads((HERE/'degree12_columns.json').read_text());n=len(new['orbit_sizes']);a=new['anchor_indices'];sizes=new['orbit_sizes'];assert a==old['anchor_indices'] and sizes==old['orbit_sizes']
R=[];rem={x for x in range(65536) if x.bit_count()==8}
while rem:
 o=w.orbit(min(rem));rem.difference_update(o);R.append(o)
assert sizes==list(map(len,R));owner={x:i for i,o in enumerate(R) for x in o}
rows=old['product_orbits']+new['orbits'];cols=[s.Matrix([s.sympify(v) for v in r['coefficients']]) for r in rows];C=s.Matrix.hstack(*cols);piv=dm(C).rref()[1];F=C[:,list(piv)];D=s.diag(*[s.Rational(1,x) for x in sizes]);G=mm(mm(F.H,D),F);A=F[a,:];J=mm(mm(A,inv(G)),A.H)/96
other=[i for i in range(n) if i not in a];inter=F.cols-rank(F[other,:]);print('rank12 alone',rank(C[:,len(old['product_orbits']):]),'cumulative',F.cols,'intersection',inter,'anchor eigenvalues',np.linalg.eigvalsh(np.array(J,dtype=complex)),flush=True)
# Exact Schur projection onto carrier (kinematic anchor, not physical H)
Q0=s.eye(n)[:,a];S0=s.eye(3)-J;print('anchor missing rank',rank(S0),'mean weight',float(s.re(s.trace(J))/3),flush=True)
# Orthogonal-pair and all-site constraints in orbit sum coordinates.
# A physical constraint is NOT inferred from these diagnostic observables.
# Exchange T from V45/V46 in unnormalized orbit-sum coordinates.
T=s.zeros(n)
for i,o in enumerate(R):
 x=o[0]
 for u,v in w.E:
  mask=(1<<u)|(1<<v)
  if (x&mask).bit_count()==1:T[i,owner[x^mask]]+=1
# T acts on constant amplitudes; T.T on orbit sums.
assert T.T*s.diag(*sizes)==s.diag(*sizes)*T
T=T.T
M=T*F
ker=dm(M).nullspace().to_Matrix().T
print('T restricted rank',rank(M),'kernel',ker.cols,flush=True)
# Shape = 48I-3T/2 (V49); Rayleigh spectrum on new span.
TG=mm(mm(F.H,D),M);ev=eigvalsh(np.array(TG,dtype=complex),np.array(G,dtype=complex));shape=48-1.5*ev
# V48 inferred star projectors, diagonal zero/nonzero
star=[sum(1<<(v^(1<<k)) for k in range(4)) for v in range(16)]
selected=[]
for i,o in enumerate(R):
 good=[all((x&m) not in (0,m) for m in star) for x in o];assert len(set(good))==1
 if good[0]:selected.append(i)
Cstar=F[[i for i in range(n) if i not in selected],:];stack=M.col_join(Cstar);kr=dm(stack).nullspace().to_Matrix().T;print('star + T kernel',kr.cols,flush=True)
# Exact Schur for projection of anchors onto L, and restrictions: test existence of any lifted anchor correction
# within L (not H). If no T kernel, no anchor survives this diagnostic.
def projected(B):
 if B.cols==0:return s.zeros(3),0
 gg=mm(mm(B.H,D),B);aa=B[a,:];j=mm(mm(aa,inv(gg)),aa.H)/96;return j,rank(j)
JT,rt=projected(mm(F,ker));JK,rk=projected(mm(F,kr));print('T and joint anchor ranks',rt,rk,flush=True)
# Hermitian local observables: use actual Pauli compressions for the code anchor,
# and interlacing as necessary no-go for dimension 3 in L.
local=[]
for j in [1,3,7,15]:
 Z=s.diag(*[s.Rational(sum((-1)**((x&((1<<0)|(1<<j))).bit_count()%2) for x in o),len(o)) for o in R]);Q=mm(mm(F.H,D*Z),F);ee=eigvalsh(np.array(Q,dtype=complex),np.array(G,dtype=complex));lo,hi=ee[2],ee[-3];local.append(dict(pair=[0,j],eigenvalues=ee.tolist(),allowed_scalar_interval=[float(lo),float(hi)],interlacing_excludes_dim3=bool(lo>hi+1e-10)))
 print('ZZ',j,'interval',lo,hi,flush=True)
# Direct Schur elimination for original anchor coefficients if anchor projection spans them all.
# Solve T/F kernel exact, and characterize residual for fixed anchors (normalized W coefficient).
# In orbit-sum coords A=F[a,:]/sqrt(96); common factor drops for rank.
# null(A) is a free correction carrier; minimum residual for each anchor under the declared diagnostic T.
NA=dm(A).nullspace().to_Matrix().T;Ap=mm(A.H,inv(mm(A,A.H)));B=mm(M,NA);AA=mm(M,Ap)
if B.cols:
 ids=dm(B).rref()[1];B=B[:,list(ids)]; gram=mm(mm(B.H,D),B);P=mm(mm(B,inv(gram)),B.H*D);res=AA-mm(P,AA)
else:res=AA
Sch=96*mm(mm(res.H,D),res);print('diagnostic Schur rank',rank(Sch),'eigenvalues',np.linalg.eigvalsh(np.array(Sch,dtype=complex)),flush=True)
# New exact independent rank certificate and data
out=dict(scope='Exact kinematic projected balanced invariant all-half carrier; T and star constraints diagnostic only; no full H.',degree12_products=2096,degree12_orbits=26,degree12_rank=rank(C[:,len(old['product_orbits']):]),cumulative_rank=F.cols,pivot_columns=list(piv),intersection_dim=inter,anchor_projection_rank=rank(J),anchor_gram=[[str(x) for x in row] for row in J.tolist()],anchor_eigenvalues=np.linalg.eigvalsh(np.array(J,dtype=complex)).tolist(),mean_anchor_weight=float(s.re(s.trace(J))/3),anchor_missing_rank=rank(S0),minimum_fixed_anchor_norm_sq_eigenvalues=np.linalg.eigvalsh(np.array(inv(J),dtype=complex)).tolist(),exchange_rank=rank(M),exchange_kernel_dim=ker.cols,exchange_kernel_anchor_rank=rt,star_exchange_joint_kernel_dim=kr.cols,star_exchange_anchor_rank=rk,shape_range=[float(min(shape)),float(max(shape))],diagnostic_T_anchor_schur_rank=rank(Sch),diagnostic_T_anchor_schur=[[str(x) for x in row] for row in Sch.tolist()],diagnostic_T_anchor_schur_eigenvalues=np.linalg.eigvalsh(np.array(Sch,dtype=complex)).tolist(),local_tests=local)
(HERE/'span_results.json').write_text(json.dumps(out,indent=2)+'\n')
