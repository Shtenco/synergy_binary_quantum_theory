import sys,json
from pathlib import Path
sys.path.insert(0,sys.argv[1])
import interval_b as I, parallel_B as N, e_pilot as P,numpy as np
d=json.loads(Path(sys.argv[2]).read_text());t=P.parse(d['target'])
for b in d['blocks'][:6]:
    s=P.parse(b['source'])
    assert N.valid(s,t,(1,2))
    z=I.fromI(I.C.block(s,t,(1,2)))
    assert list(z.c.shape)==b['shape']
    np.savez(b['token']+'.npz',c=z.c,r=z.r)
    print(b['token'][:8],z.c.shape,np.max(z.r))
