import sys,json
from pathlib import Path
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'orbit_ledger'))
sys.argv.append(str(base/'protected82/REPAIR_PLAN.json'))
from frontier94 import character, f
rows=json.loads((base/'clock_spectrum/shell2.json').read_text())['possible']
out=[]
for i,(upper,d,l,w) in enumerate(rows):
    x=f.parse(w)
    c=character(x,True)
    assert c['orbit']==16*l and c['dim']<=upper and d==f.dim(x)
    out.append((c['dim'],i))
out.sort()
print('total',sum(d for d,i in out),'vs',sum(row[0] for row in rows))
print('first 24',out[:24])
for n in (5,6,17,18,19,20):
    print(n,sum(d for d,i in out[:n]))
from remote import safe, sources
for name,S in [('all',set(sources)),('safe',safe)]:
    left=set(S);ds=[]
    from frontier94 import groups
    while left:
        x=min(left);c=character(x,False)
        orb={bytes(x[f.edge(g[v],g[w])] for v,w in f.ED) for g,sg in groups}
        assert len(orb)==c['orbit'] and orb<=left
        left-=orb
        ds.append(c['dim'])
    print(name,ds,sum(ds))
