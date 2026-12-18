"""Strict clock Gram after one more full-Q2 row and four private P row orbits."""
from fractions import Fraction as F
import json,math
from pathlib import Path
s=json.loads(Path('second_row_certificate.json').read_text())
p=json.loads(Path('private_rows_certificate.json').read_text())
# V28 block bound, 16 roots included.
def b2(n,m):return F(16*10**18*(m+18)**15,max(1,n)**4*max(1,m)**13)
c2=1/F(s['gram_lower']);c3=max(1/F(r['gram_lower']) for r in p['certs'])
C=F(6540000,3237959)*(1+c2*b2(2,3))*(1+c3*b2(3,3))
# All second-stage input is on m=3; orthogonality of source families.
Ce=math.ceil(C)
print('Q2 new orbit',s['row'],'P orbits',p['closed'])
print('joint finite lift squared norm upper',Ce)
print('joint finite clock Gram lower',str(F(1,Ce)),float(F(1,Ce)))
Path('finite_joint_lift.json').write_text(json.dumps(dict(second_row=s['row'],third_P_orbits=p['closed'],clock_rank=2297,
 norm_squared_upper=str(Ce),gram_lower=str(F(1,Ce)),uniform_full_cutoffs=False),indent=1)+'\n')
