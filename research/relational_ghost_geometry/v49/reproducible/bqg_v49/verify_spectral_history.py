#!/usr/bin/env python3
"""Reference relational transfer and spectral measure on historical Q4 exchange T.
This is NOT a physical time or a BQG graviton/infoton propagator.
"""
import contextlib,io,json,sys
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.linalg import eigh
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bqg_v48'))
with contextlib.redirect_stdout(io.StringIO()): import verify_kernel_qfi as q
V,R,T,D,L=q.V,q.R,q.T,q.D,q.L
# parity of population in even hypercube vertex class flips under nearest edge exchange.
mask=sum(1<<i for i in V if i.bit_count()%2==0)
sign=[]
for o in R:
    g={(-1)**((s&mask).bit_count()) for s in o};assert len(g)==1;sign.append(g.pop())
J=sp.diag(*sign);assert J*T*J==-T and J*L==L
# Construct cyclic T space from the three code columns, no approximate rank decisions.
B=L;W=L;ranks=[3]
while True:
    W=T*W; C=B.row_join(W); piv=C.rref()[1];ranks.append(len(piv))
    if len(piv)==B.cols:break
    B=C[:,list(piv)]
assert B.cols==43
_,pivrows=B.T.rref();B0=B[list(pivrows),:]; restricted=B0.inv()*(T*B)[list(pivrows),:]
assert T*B==B*restricted
p=restricted.charpoly();fact=sp.factor_list(p.as_expr());gcd=sp.gcd(p.as_poly(),p.as_poly().diff());assert gcd.degree()==2 and gcd.as_expr()==p.gen**2
# The T kernel projection restricted to the code, exact rational (T selfadjoint in D).
K=sp.Matrix.hstack(*T.nullspace());Q=K*(K.T*D*K).inv()*K.T*D
zero=L.T*D*Q*L/96;assert zero.is_positive_definite and (sp.eye(3)-zero).is_positive_definite
# Numerical spectral line groups and projected positive residues.
d=np.array(D.diagonal(),dtype=float).ravel();A=np.sqrt(d)[:,None]*np.array(T,dtype=float)/np.sqrt(d)[None,:];C=np.sqrt(d)[:,None]*np.array(L,dtype=float)/np.sqrt(96)
w,U=eigh(A);groups=[]
for i,e in enumerate(w):
    if not groups or abs(e-groups[-1][0])>1e-8:groups.append([float(e),[i]])
    else:groups[-1][1].append(i)
lines=[];total=np.zeros((3,3));m2=np.zeros((3,3))
for e,ix in groups:
    v=U[:,ix].T@C;res=v.T@v;trace=float(np.trace(res));total+=res;m2+=e*e*res
    if trace>1e-10:lines.append({'eigenvalue':e,'residue_trace':trace,'residue_rank':int(np.linalg.matrix_rank(res,tol=1e-9)),'positive':bool(np.linalg.eigvalsh(res).min()>=-1e-10)})
assert np.linalg.norm(total-np.eye(3))<1e-10;assert np.linalg.norm(m2-np.array(L.T*D*T**2*L/96,dtype=float))<1e-9
# Open-clock history (external clock positive control). Constraint C_k |Psi>=0
# on adjacent clock values: psi[k+1]=Ustep psi[k]. The zero-sector is an isometric copy
# of the whole system; no physical selection. Test norm and all adjacent residuals.
step=.1; Kclock=8; Wclock=[U@(np.exp(-1j*k*step*w)[:,None]*(U.T@C))/np.sqrt(Kclock) for k in range(Kclock)]
Ustep=(U*np.exp(-1j*step*w)[None,:])@U.T
res=max(np.linalg.norm(Wclock[k+1]-Ustep@Wclock[k]) for k in range(Kclock-1));iso=np.linalg.norm(sum(x.conj().T@x for x in Wclock)-np.eye(3))
assert res<1e-11 and iso<1e-11
result={'scope':'Historical exchange T, external open clock, not physical time or physical particle spectrum','cyclic_dimension':B.cols,'krylov_ranks':ranks,'exact_cyclic_characteristic_polynomial':str(sp.factor(p.as_expr())), 'exact_gcd_characteristic_derivative':str(gcd.as_expr()), 'exact_distinct_spectral_values':p.degree()-gcd.degree(),'zero_residue_gram':[[str(x) for x in row] for row in zero.tolist()],'zero_residue_trace':str(sp.trace(zero)),'nonzero_residue_trace':str(3-sp.trace(zero)),'zero_residue_eigenvalues_numeric':np.linalg.eigvalsh(np.array(zero,dtype=float)).tolist(),'sign_anticommutation_exact':True,'spectral_lines_numeric':lines,'active_spectral_line_count_numeric':len(lines),'positive_weight_lines_numeric':sum(e['eigenvalue']>1e-8 for e in lines),'spectral_sum_defect':float(np.linalg.norm(total-np.eye(3))),'second_moment_defect':float(np.linalg.norm(m2-np.array(L.T*D*T**2*L/96,dtype=float))),'open_clock':{'steps':Kclock,'step_size':step,'history_isometry_defect':float(iso),'adjacent_constraint_defect':float(res),'physical_clock_derived':False},'status':'PASS'}
Path(__file__).with_name('spectral_history_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='spectral_lines_numeric'},indent=2))
