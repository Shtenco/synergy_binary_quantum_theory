"""Support envelope after closing the certified private P row orbits."""
from remote import *
import functools as ft
@ft.lru_cache(None)
def canon(w):return min(bytes(map(w.__getitem__,g)) for g in group[:24])
def rc(v,y):return canon(bytes(y[edge(a^v,b^v)] for a,b in pairs))
old={bytes(map(int,r['word'])) for r in json.loads(Path('third_frontier.json').read_text())}
cs=json.loads(Path('private_rows_certificate.json').read_text())
total=set(old)
for r in cs['certs']:
 s=bytes(map(int,r['source']))
 a={rc(v,y) for v in range(16) for y in candidates(s,v) if max(y)==3 and dim(y)}
 print('row',r['row'],'new support orbits',len(a-old),'total source support',len(a),flush=True)
 total.update(a)
print('expanded third frontier',len(total),'new relative T',len(total-old))
