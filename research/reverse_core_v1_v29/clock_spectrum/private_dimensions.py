"""Exact characters for the private source support and the nine target orbits."""
import sys,json
from pathlib import Path
from collections import Counter
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'orbit_ledger'))
sys.argv.append(str(base/'protected82/REPAIR_PLAN.json'))
from frontier94 import character
data=json.loads(Path('private_kkv.json').read_text())
src=Counter();rows={};suff=Counter()
for i,z,y,q,a,b in data:
    c=character(bytes(map(int,z)),False)
    src[i]+=c['dim']
    if i not in rows:rows[i]=character(bytes(map(int,y)),True)
    if a>=b:suff[i]+=1
for i in sorted(rows):print(i,rows[i]['orbit'],rows[i]['dim'],src[i],suff[i])
print('total',sum(r['orbit'] for r in rows.values()),sum(r['dim'] for r in rows.values()),sum(src.values()),sum(suff.values()))
