"""Exact updates for invariant first rows and a necessary cost of flux variation."""
from fractions import Fraction as F
from pathlib import Path
import json
r=json.loads((Path(__file__).parent/'results.json').read_text())
k=F(179,10000)**2/3
lower=F(r['invariant_gram_min_gt'])
upper=F(r['invariant_gram_max_lt'])
slack=lower-k
old=k*F(131,200)
def first(x):return x/(x+3**13*16*10**18*19**15+k)
gap=first(slack)
align=(1-k/lower)*k/upper
M2=sum(F(10**18*(m+18)**15,max(1,m)**13) for m in range(6))
# ||P_h(x+y)|| >= ||x|| |delta g| / (7/16) if ||x||=||y||.
force=F(134275,10**6)*F(16,7)**2/2
assert force>F(35,100)
assert gap>F(278,10**49)
assert gap/first(old)>154
print(json.dumps(dict(invariant_first_gap=str(slack),first_coordinate_lower=str(gap),
    first_display=float(gap),gain=float(gap/first(old)),alignment_sq_gt=str(align),
    alignment_display=float(align),other_rows_force=str(force),
    other_inputs_factor_display=float(force/M2)),indent=2))
