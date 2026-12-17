"""Combine the 288 old safe sources and two new E-only joint injection certificates."""
import sys,json
from fractions import Fraction as F
from pathlib import Path
from remote import *
sys.path.insert(0,sys.argv[1])
import interval_b as I,parallel_B as N,numpy as np
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'orbit_ledger'))
sys.argv.append(str(base/'protected82/REPAIR_PLAN.json'))
from frontier94 import character
rr={y for v,y in piv if v==0}
reps=sorted({min(bytes(map(y.__getitem__,g)) for g in group[:24]) for y in rr})
C=Counter()
for z in safe:
 y,t=sources[z]
 roots=[v for v,w in piv if w==y]
 ids=[]
 for v in roots:
    w=bytes(y[edge(i^v,j^v)] for i,j in pairs)
    ids.append(reps.index(min(bytes(map(w.__getitem__,g)) for g in group[:24])))
 assert len(ids)==4 and sum(i not in (0,2) for i in ids)>=2
 assert max(z)==max(y)==3
 C[tuple(sorted(ids))]+=1
assert C=={(2,2,5,5):192,(0,0,8,8):96}
left=set(safe);rank_old=0
while left:
 z=min(left);orb=images(z);assert orb<=left
 c=character(z,False);assert c['orbit']==len(orb);rank_old+=c['dim'];left-=orb
assert rank_old==49408
q=(4,8)
s,t=(tuple(j if k in N.ed(q) else 1 for k in range(32)) for j in (3,2))
E=I.fromI(I.C.block(s,t,q));Y=I.B(np.linalg.pinv(E.c))
def n2(M):return F(M.normbound())*F(M.T.normbound())
assert n2(I.eye(16)-Y@E)<F(1,10**8)
assert F(1,20)**2*n2(Y)<F(9999,10000)**2
upper=1 if n2(E)<1 else 2
assert n2(E)<upper**2
J=json.loads(Path('e_hidden_full_joint.json').read_text())
assert {r['row'] for r in J}=={0,2} and all(F(r['weighted_sigma_squared_lower'])*3**17>=F(2,20**2) for r in J)
rank=rank_old+sum(r['rank_invariant_exact'] for r in J)
# sqrt(2)/20 > 1/15. G = 3^(17/2) P H. ||x||<=15||G||,
# ||G x||<=2 upper ||x||. ||z||<=15(||G||+2 upper ||x||).
T=15+15*(1+2*upper*15)
lower=F(1,T*T*3**17)
print('safe incidence',sorted(C.items()))
print('old',rank_old,'new',[(r['row'],r['rank_invariant_exact']) for r in J],'total',rank)
print('single E upper',upper,'global weighted sigma squared lower',lower,float(lower))
Path('e_hidden_combined.json').write_text(json.dumps(dict(old=rank_old,new={str(r['row']):r['rank_invariant_exact'] for r in J},
 rank_invariant_exact=rank,E_upper=upper,unweighted_inverse_norm_upper=T,weighted_sigma_squared_lower=str(lower)),indent=1)+'\n')
