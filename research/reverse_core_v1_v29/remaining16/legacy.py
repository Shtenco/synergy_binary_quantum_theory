from graph import *
p=Path(__file__).resolve().parent.parent/'orbit98_recovery'/'GRAM98.json'
doc=json.loads(p.read_bytes())
assert doc['target']==f.key(reps[98])
for b in doc['blocks']:
    x=f.parse(b['source'])
    h=set(hits(x))
    assert [(v,t) for j,v,t in h if j==98]==[(0,reps[98])]
    print(b['kind'],b['source'],sorted({j for j,v,t in h if j in old|{21,7,47,96,97}}))
