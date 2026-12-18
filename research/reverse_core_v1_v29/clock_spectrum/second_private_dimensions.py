import sys,json
from pathlib import Path
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'orbit_ledger'))
sys.argv.append(str(base/'protected82/REPAIR_PLAN.json'))
from frontier94 import character
R=json.loads(Path('second_private.json').read_text());rows={}
for i,t,z,q,a,b in R:
 if a>=b and i not in rows:rows[i]=character(bytes(map(int,t)),True)['dim']
assert len(rows)==22
print('22 potential full-row families, invariant output dimension',sum(rows.values()))
print(sorted(rows.items()))
