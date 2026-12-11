"""Test all 16 supports containing q2's three nonroot nodes and a subset of q1.
Exact integer conditional ranks, numerical B amplitude spectrum. This is a
minimality test for the declared local-unitary ansatz, not all possible codes.
"""
from pathlib import Path
import itertools as it,json,numpy as np
import scipy.linalg as la
H=Path(__file__).resolve().parent
# Load definitions without running the historical V5 scan.
scope=__doc__
src=(H/'protected_patch.py').read_text().split('records=[]',1)[0]
exec(compile(src,str(H/'protected_patch.py'),'exec'))
rows=[]
for k in range(5):
 for subset in it.combinations(q1,k):
  S=sorted(list(subset)+q2);fix=[v for v in q1 if v not in S];d=2**len(S);ww=conditional(S,fix);u,sv,_=la.svd(ww,full_matrices=False);rank,nc=exact_rank(S,fix);assert rank==sum(sv>1e-10)
  ind=[i for i in range(d) if all(((i>>(len(S)-1-S.index(v)))&1)==chosen[v] for v in q1 if v in S)];R=np.zeros((8,d),complex);P=np.zeros_like(R);R[:,ind]=B[:,64:72];P[:,ind]=A[:,64:72];Y=-P@u[:,:rank];X=np.linalg.pinv(R,rcond=1e-12)@Y;assert np.linalg.norm(R@X-Y)<1e-9
  ev=la.eigvalsh(X.conj().T@X);c=float(ev[-1]);mult=int(sum(abs(ev-c)<1e-9));ker=d-8;min_defect_rank=rank-mult;ok=min_defect_rank<=ker
  rows.append({'active':S,'fixed':fix,'dim':d,'exact_rank':rank,'kernel_dim':ker,'max_eigenvalue':c,'multiplicity_numerical':mult,'min_completion_rank':min_defect_rank,'feasible_numerical':bool(ok),'top_eigenvalue_gap':float(c-ev[-mult-1]) if mult<len(ev) else None})
  print(rows[-1],flush=True)
report={'scope':scope,'rows':rows,'minimum_sites':min(len(r['active']) for r in rows if r['feasible_numerical'])}
(H/'minimal_active_results.json').write_text(json.dumps(report,indent=2)+'\n')
