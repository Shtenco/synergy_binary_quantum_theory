"""Exact bounds from the published VI/VII summaries. No amplitude replay."""
import json,sys,math
from pathlib import Path
from fractions import Fraction as Q
here=Path(__file__).resolve().parent
base=here.parents[5]
def load(p): return json.loads(p.read_text())
vi=load(base/'feshbach_pass6/SUMMARY.json')
vii=load(base/'feshbach_pass7/SUMMARY.json')
s=vi['simultaneous']
assert len(set(s['order']))==98 and s['nilpotence_exponent_upper']==31
assert (s['interval_blocks'],s['positive_LDL_pivots'],s['forbidden_hits'])==(270,793,0)
v=vii['invariant']
assert v['selected_output']==395576 and v['signed_root_anchor']==2864
lift=load(here.parent/'results.json')
lost=lift['clock_frame']+v['signed_root_anchor']
dim=v['selected_output']-lost
# Squared all-shell operator bound by five diagonals and 16 roots.
a2=400*10**18*19**15
g=Q(298066125341,9533978189028781015665300)
# ||T||^2 <= 1/g, ||BT-I|| <= 1+ceil(sqrt(a2/g))
r=math.isqrt(int(a2/g))+1
assert r*r>=a2/g
R2=Q(sum((1+r)**j for j in range(31))**2,1)/g
L2=1/Q(lift['first_rows_weighted_lower'])
C=R2*a2*L2
def upper(x):
    n=len(str(x.numerator))-len(str(x.denominator))
    while Q(10)**n<x:n+=1
    assert Q(10)**(n-1)<x
    return n
def rho(n):
    return Q(1,n*n)/sum(Q(1,(n-i)**2) for i in range(1,5))
def tail(L):
    return Q(20*10**9,L-1)*Q(L+17,L-1)**8*Q(L-1,L-3)**2
for L in range(10,210):
    z=rho(L+1)
    assert 0<z<Q(1,4)
    assert z*sum(Q(1,j*j) for j in range(L-3,L+1))==Q(1,(L+1)**2)
    assert tail(L)>tail(L+1)
print(json.dumps(dict(selected_dimension=v['selected_output'],loss_upper=lost,
    retained_lower=dim,first_frontier_remaining_upper=v['full_output']-dim,
    A_norm_squared_upper=a2,selected_inverse_squared_power10=upper(R2),
    selected_C_power10=upper(C),selected_projection_lower_power10=-upper(2*(L2+C)),
    four_shell_ratios={n:str(rho(n)) for n in (11,21,101,1001)},
    operator_tail_ceiling={n:math.ceil(tail(n)) for n in (10,100,10000,10**6,10**12)},
    full_C_certified=False,all_shell_ratio_certified=False),indent=2))
