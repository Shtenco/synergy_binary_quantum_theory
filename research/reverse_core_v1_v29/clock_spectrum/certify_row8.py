"""Exact rational certificate of a private KKV right inverse and obstruction on untouched rows."""
from remote import *
from fractions import Fraction as F
import numpy as np
R=json.loads(Path('private_block.json').read_text())
s,t=bytes(map(int,R['source'])),bytes(map(int,R['target']))
q=tuple(R['square'])
assert R['row']==8 and R['shape']==[16,24] and R['rank_lower']==16
# Exact right inverse from the saved enclosure. SVD is only a proposal.
def mat(x):return [[F(v) for v in r] for r in x]
def n2(x):return max(sum(map(abs,r)) for r in x)*max(sum(map(abs,c)) for c in zip(*x))
C,D=mat(R['center']),mat(R['radius'])
assert all(x>=0 for row in D for x in row)
B=np.linalg.pinv(np.array(R['center'],float));Y=mat(B.tolist())
err=[[abs(F(i==j)-sum(C[i][k]*Y[k][j] for k in range(24)))+sum(D[i][k]*abs(Y[k][j]) for k in range(24)) for j in range(16)] for i in range(16)]
e=n2(err);assert e<F(1,10**8)
sig=F(1,16);assert sig**2*n2(Y)<F(9999,10000)**2
assert s not in direct and s not in sources and not match(s)
assert max(s)==4 and max(t)==3
# Direct independent verification of the private incidence for representative.
links={(v,y) for v in range(16) for y in candidates(s,v) if (v,y) in piv}
assert links=={(0,t)}
assert all(abs(s[k]-t[k])==(2 if k in square(0,*q) else 0) for k in range(32))
fs=[set(f) for f in squares[0]]
pairs_ok=[(a,b) for a,b in it.combinations_with_replacement(range(6),2)
          if all(abs(s[k]-t[k]) in ((0,2) if k in fs[a]&fs[b] else (1,) if k in fs[a]^fs[b] else (0,)) for k in range(32))]
assert pairs_ok==[(0,0)]
rr={y for v,y in piv if v==0}
reps=sorted({min(bytes(map(y.__getitem__,g)) for g in group[:24]) for y in rr})
assert t==reps[8]
def row_class(v,y):
 w=bytes(y[edge(i^v,j^v)] for i,j in pairs)
 return reps.index(min(bytes(map(w.__getitem__,g)) for g in group[:24]))
# Full orbit is private by equivariance. Each row has >=1 source.
nrow=sum(row_class(v,y)==8 for v,y in piv)
nsrc=len(images(s));assert nsrc%nrow==0
# All prior E-hidden corrections hit only 0,2,5,8; remaining rows untouched.
untouched={1,3,4,6,7}
counts=Counter(t0 for (v,y),t0 in piv.items() if row_class(v,y) in untouched)
assert set(counts)==T and set(counts.values())=={16}
# Existing certified local E anchor lower 816/10^6, weighted V28 max label 3.
w2=F(1,4**13*3**4)
lower=sig**2*w2
obstruction=16*F(816,10**6)**2/F(3**17)
out=dict(row=8,source=R['source'],target=R['target'],source_orbit=nsrc,row_orbit=nrow,
 sources_per_row=nsrc//nrow,local_shape=[16,24],local_sigma_lower=str(sig),weighted_gram_lower=str(lower),
 right_inverse_norm_squared_upper=str(1/lower),defect_squared_upper=str(e),
 untouched_orbits=sorted(untouched),untouched_rows=sum(counts.values()),
 untouched_rows_per_clock_target=16,clock_residual_squared_lower=str(obstruction),
 right_inverse=B.tolist())
Path('row8_certificate.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
print({k:v for k,v in out.items() if k!='right_inverse'})
