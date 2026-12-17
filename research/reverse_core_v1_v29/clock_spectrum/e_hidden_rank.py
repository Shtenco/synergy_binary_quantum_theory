"""Strict rank certificates for hidden E-only source orbits in P.
No conclusion of joint surjectivity from single-block rank.
"""
import sys,itertools as it,json
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,sys.argv[1])
import interval_b as I,parallel_B as N,numpy as np
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'orbit_ledger'))
sys.argv.append(str(base/'protected82/REPAIR_PLAN.json'))
from frontier94 import character
rows=json.loads(Path('e_hidden_support.json').read_text())
def n2(M):return F(M.normbound())*F(M.T.normbound())
out=[]
for h,i,s,t,p,a,b in rows:
    q=next(q for q in it.combinations((1,2,4,8),2) if set(N.ed(q))==set(p))
    sb,tb=bytes(map(int,s)),bytes(map(int,t))
    A=I.fromI(I.C.block(tuple(sb),tuple(tb),q))
    assert A.c.shape==(b,a)
    Y=I.B(np.linalg.pinv(A.c))
    defect=n2(I.eye(a)-Y@A);assert defect<F(1,10**8)
    lo=F(1,20)
    assert lo**2*n2(Y)<F(9999,10000)**2
    cs,ct=character(sb,False),character(tb,True)
    assert h*cs['orbit']%ct['orbit']==0
    k=h*cs['orbit']//ct['orbit']
    assert max(sb)==max(tb)==3
    # If k=1 each output has precisely one source from this orbit.
    # Then squaring and summing all rows supplies a strict global lower bound.
    bound=h*lo**2/F(3**17) if k==1 else F(0)
    rec=dict(row=i,source=s,target=t,squares=list(q),h=h,shape=[b,a],
      source_orbit=cs['orbit'],target_orbit=ct['orbit'],sources_per_row=k,
      invariant_source_dimension=cs['dim'],invariant_target_dimension=ct['dim'],
      rank_local=a,sigma_local_lower=str(lo),defect_squared_upper=str(defect),
      invariant_rank_exact=cs['dim'] if k==1 else None,
      weighted_sigma_squared_lower=str(bound),
      matrix_center=A.c.tolist(),matrix_radius=A.r.tolist(),left_inverse=Y.c.tolist())
    out.append(rec)
    print(i,h,a,b,cs['orbit'],ct['orbit'],k,cs['dim'],str(bound),flush=True)
Path('e_hidden_rank.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
print('local certified',len(out),'unique-incoming source orbits',sum(r['sources_per_row']==1 for r in out))
print('best',max((r for r in out if r['sources_per_row']==1),key=lambda r:r['invariant_rank_exact'])['invariant_rank_exact'])
