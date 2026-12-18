"""Exact possible shell-3 root-pattern frontier from the clock lift T."""
from remote import *
import sys,functools as ft
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'orbit_ledger'))
sys.argv.append(str(base/'protected82/REPAIR_PLAN.json'))
from frontier94 import character
@ft.lru_cache(None)
def canon(w):return min(bytes(map(w.__getitem__,g)) for g in group[:24])
def rc(v,y):return canon(bytes(y[edge(a^v,b^v)] for a,b in pairs))
x=min(T);reps=set()
for v in range(16):
 for y in candidates(x,v):
    if max(y)==3 and dim(y):reps.add(rc(v,y))
pcr={rc(v,y) for v,y in piv}
assert len(pcr)==9 and pcr<=reps
rows=[]
for w in sorted(reps):
 c=character(w,True)
 rows.append(dict(word=''.join(map(str,w)),orbit=c['orbit'],dim=c['dim'],in_P=w in pcr))
print('third frontier',len(rows),'root-pattern pairs',sum(r['orbit'] for r in rows),'invariant dimension',sum(r['dim'] for r in rows))
print('outside P',sum(not r['in_P'] for r in rows),'pairs',sum(r['orbit'] for r in rows if not r['in_P']),'dim',sum(r['dim'] for r in rows if not r['in_P']))
Path('third_frontier.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
