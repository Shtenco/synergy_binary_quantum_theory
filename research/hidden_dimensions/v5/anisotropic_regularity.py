"""Exact pair-commutator volume identity and numerical checks of V4 ray scaling.
The analytical growth/closure proof is in README.md; fits are NOT proofs.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import itertools as it,math,json,numpy as np,sympy as S
H=Path(__file__).resolve().parent;V4=H.parent/'bqg_hd_v4'
if not V4.exists():V4=H/'deps/bqg_hd_v4'

def sm(m):
 a=S.zeros(m+1);b=S.zeros(m+1)
 for k in range(1,m+1):a[k-1,k]=m-k+1;b[k,k-1]=k
 return [(a+b)/2,S.I*(b-a)/2,S.diag(*[S.Rational(m,2)-i for i in range(m+1)])]
def verify(s):
 # Nonorthonormal polynomial-spin representation: exact rational complex entries.
 J=[]
 for l,m in enumerate(s):J.append([S.kronecker_product(*[x if i==l else S.eye(n+1) for i,n in enumerate(s)]) for x in sm(m)])
 d=math.prod(m+1 for m in s);zero=S.zeros(d)
 def dot(x,y):return sum((a*b for a,b in zip(x,y)),S.zeros(d))
 direct=zero.copy()
 for r in range(4):
  tri=[i for i in range(4) if i!=r]
  for p in it.permutations(range(3)):
   direct+=S.Rational((-1)**(r+1+sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))),4)*J[tri[0]][p[0]]*J[tri[1]][p[1]]*J[tri[2]][p[2]]
 hp=dot(J[0],J[1])+dot(J[2],J[3]);da=[a-b for a,b in zip(J[0],J[1])];db=[a-b for a,b in zip(J[2],J[3])];prod=dot(da,db);via=(hp*prod-prod*hp)/(8*S.I)
 assert via==direct,(s,via-direct)
 return {'doubled_spins':s,'dimension':d,'exact_entries_checked':d*d}
checks=[verify(s) for s in [(1,1,1,1),(2,2,1,1),(3,3,0,1),(3,3,2,1),(4,3,1,2),(5,5,1,1)]]
z=np.load(V4/'ray_reduced_matrices.npz');ms=sorted(int(k[2:]) for k in z.files if k.startswith('lo'))
rows=[]
for m in ms:
 a,b=z['lo'+str(m)],z['hi'+str(m)];na,nb=np.linalg.norm(a,2),np.linalg.norm(b,2);r=np.diag(np.linalg.solve(b,-a));rows.append({'m':m,'A_norm':float(na),'B_norm':float(nb),'A_over_sqrt_m_plus_1':float(na/math.sqrt(m+1)),'B_over_sqrt_m_plus_1':float(nb/math.sqrt(m+1)),'max_abs_transfer':float(max(abs(r))),'min_abs_transfer':float(min(abs(r)))})
fit=json.loads((V4/'analysis_results.json').read_text())['fits_in_1_over_m']['2'];growth=fit[:8];decay=fit[8:];out={'scope':__doc__,'exact_pair_identity':checks,'number_exact_entries':sum(x['exact_entries_checked'] for x in checks),'ray_rows':rows,'max_scaled_ray_norm':max(max(r['A_over_sqrt_m_plus_1'],r['B_over_sqrt_m_plus_1']) for r in rows),'analytic_growth_orders':{'V_E_CV':0.5,'K_CK':1,'B':2.5,'commutator_cutoff':1.5},'sufficient_moment':3,'conditional_ray_exponent_threshold':-2,'empirical_growth_exponents':[min(growth),max(growth)],'empirical_decay_exponents':[min(decay),max(decay)],'conditional_decay_margin':-2-max(decay)}
(H/'anisotropic_regularity_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='ray_rows'},indent=2));print('Last ray row:',rows[-1])
