from check import *
rev={u:i for i,t in enumerate(reps) for u in images(t)}
assert len(rev)==len(front)==1955
indices=[]
for op in ops:
    outside=tuple(k for k in range(32) if k not in dict(op))
    idx=co.defaultdict(list)
    for t in front:idx[bytes(t[k] for k in outside)].append(t)
    indices.append((op,outside,idx))
def hits(s):
    for v in V:
        x=translate(s,v)
        for op,outside,idx in indices:
            for t in idx.get(bytes(x[k] for k in outside),()):
                if all(t[k]-x[k] in ds for k,ds in op):
                    yield rev[t],v,t
order={st['row']:k for k,st in enumerate(plan['stages'],1)}
