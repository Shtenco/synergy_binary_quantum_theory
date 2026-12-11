"""Exact dyadic certificates for an omitted E output and isolated repair.
Uses the original V58 interval library and H_E=-2E/3; fixed Q4 only.
"""
import sys,itertools as it,json,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
H=Path(__file__).resolve().parent
p=H/'deps'
if not (p/'verify_v58.py').exists():p=H.parent/'bqg_v7/v4/deps/bqg_hd_v3/deps/bqg_v60'
sys.path.insert(0,str(p));import verify_v58 as C
P=C.P
def edges(a,b,v):
 x,y,z=v^(1<<a),v^(1<<b),v^(1<<a)^(1<<b)
 return tuple(P.edge(i,j) for i,j in [(v,x),(x,z),(z,y),(y,v)])
sq=json.loads((H/'square_scan_results.json').read_text())['best_by_size']['4']['squares']
selected=[(set(edges(*x['axes'],x['base'])),set(x['nodes'])) for x in sq]
assert all(not a[0]&b[0] for a,b in it.combinations(selected,2))
allQ=[(set(edges(a,b,v)),set((v,v^(1<<a),v^(1<<b),v^(1<<a)^(1<<b)))) for a,b in it.combinations(range(4),2) for v in range(16) if v&((1<<a)|(1<<b))==0]
qByEdges={frozenset(e):ns for e,ns in allQ}
cochain=[((v & ((v^w)-1)).bit_count()%2) for v,w in P.E]
def grade(s):return sum(x*y for x,y in zip(s,cochain))%2
for e,ns in allQ:assert sum(cochain[i] for i in e)%2==1
anchor=(1,)*32;assert grade(anchor)==0
q1=edges(0,1,0);target=list(anchor)
for k,v in zip(q1,(0,2,2,0)):target[k]=v
target=tuple(target);assert grade(target)==1
# Uniform odd inputs and E support on one square imply this row has only
# the all-half input among the ray ansatz. B excluded by grade.
assert any(target[k]==0 for k in q1) and any(target[k]==2 for k in q1)
A=C.eball(anchor,target,1,2);assert A.c.shape==(2,16)
col=A.c[:,15];row=int(np.argmax(abs(col)));lo=F(int(abs(col[row]))-A.r,C.SCALE);hi=F(int(abs(col[row]))+A.r,C.SCALE)
assert lo>F(11,100)
print('omitted all-triplet column',row,float(lo),float(hi),flush=True)
qprime=edges(0,2,0);maps=[];records=[];comparisons=0
for vals in it.product(*[(target[k]-1,target[k]+1) for k in qprime]):
 if min(vals)<0:continue
 s=list(target)
 for k,v in zip(qprime,vals):s[k]=v
 s=tuple(s)
 if not all(P.ks(P.local(s,v)) for v in range(16)):continue
 assert grade(s)==0
 for ed,ns in selected:
  for m in range(0,max(s)+2,2):
   t=tuple(m if k in ed else 1 for k in range(32));assert grade(t)==1
   df=frozenset(k for k,(x,y) in enumerate(zip(s,t)) if (x-y)%2)
   for root in ns:
    comparisons+=1
    assert not (df in qByEdges and root in qByEdges[df] and all(abs(x-y)==(k in df) for k,(x,y) in enumerate(zip(s,t)))),(vals,ed,m,root)
 M=C.eball(s,target,1,4);assert M.c.shape[0]==4
 maps.append(M);records.append({'square_spins':list(vals),'input_spins':list(s),'matrix_shape':list(M.c.shape),'entry_radius_units':M.r})
 print('repair map',vals,M.c.shape,M.r,flush=True)
assert len(maps)==8
R=C.Ball(np.column_stack([m.c for m in maps]),max(m.r for m in maps));assert R.c.shape==(4,21)
G=R@R.T;approx=G.to_float();eig=np.linalg.eigvalsh(approx);assert eig[0]>0.11
L=np.linalg.cholesky(approx-0.11*np.eye(4));D=C.Ball(np.array([int(F(float(x))*C.SCALE) for x in L.flat],dtype=object).reshape(4,4));delta=(G-C.eye(4).mul(F(11,100))-D@D.T).norminf_units();gap=F(11,100)-F(delta,C.SCALE);assert gap>F(109,1000)
upper2=sum(F(int(abs(x))+A.r,C.SCALE)**2 for x in col);ratio=upper2/gap
print('gram eigenvalues numerical',eig,'certified lower',float(gap),'relative correction squared norm bound',float(ratio),flush=True)
Y=C.Ball(np.array([int(F(float(x))*C.SCALE) for x in np.linalg.pinv(R.to_float()).flat],dtype=object).reshape(21,4));defect=F((C.eye(4)-R@Y).norminf_units(),C.SCALE);assert defect<1
res={'scope':__doc__,'omitted_output_pattern':[0,2,2,0],'omitted_output_spins':list(target),'omitted_matrix_shape':list(A.c.shape),'nonzero_all_triplet_entry_row':row,'abs_entry_interval':[str(lo),str(hi)],'abs_entry_interval_decimal':[float(lo),float(hi)],'repair_square_axes':[0,2],'repair_blocks':records,'support_comparisons':comparisons,'full_stack_shape':list(R.c.shape),'numerical_gram_eigenvalues':eig.tolist(),'certified_gram_min_lower':str(gap),'certified_gram_min_lower_decimal':float(gap),'right_inverse_defect_upper':str(defect),'right_inverse_defect_upper_decimal':float(defect),'correction_norm_squared_over_anchor_norm_squared_upper':str(ratio),'correction_norm_squared_over_anchor_norm_squared_upper_decimal':float(ratio),'spectral_polynomials':C.spectral,'all_selected_uniform_rows_unchanged_by_support':True}
(H/'repair_certificate.json').write_text(json.dumps(res,indent=2)+'\n')
