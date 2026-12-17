"""Exact support and dimensions of the closed 98/104/117 cluster."""
from core98 import *
from fractions import Fraction
cluster={98,104,117}
for a in src:
    h=set(hits(state(*a)))
    assert all(j in cluster and v==0 and t in {state(*b) for b in dst} for j,v,t in h)
    print(a,sorted(j for j,v,t in h))
for j in cluster:
    c=character(reps[j],True)
    assert c['dim']=={98:16640,104:16640,117:12864}[j]
    print(j,c)
assert sum(character(reps[j],True)['dim'] for j in cluster)==46144
r=json.loads(Path('all98/ranks.json').read_bytes())
assert r['full_channels']==64 and r['covered']==16640 and r['rank_lower']==433128
assert len(r['selected'])==36 and all(x['rank']==11 for x in r['results'])
b=min(Fraction(x['gram']) for x in r['results'])
e=max(Fraction(x['defect']) for x in r['results'])
assert b>Fraction(169538,10**7) and e<Fraction(2474,10**9)
assert b*Fraction(4*10**6)**2>(7*73728)**2
print('full cluster, norm < 4e6, rank 433128, 107 orbits')
