"""Pack interval centers onto a common dyadic grid with outward rounding."""
import sys,json,math,hashlib
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,sys.argv[1])
import interval_b as I,numpy as np
p=Path(sys.argv[2])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='6c0f85c9058de5931b5469ae337150629f83063ceaa5562ab5c54b2227e6d5e3'
d=json.loads(p.read_text())
def read(tag):
    z=np.load(tag+'.npz')
    return I.B(z['c'],z['r'])
D=2**60
for b in d['blocks']:
    tag=b['token']
    if b['kind']=='KKV':
        z=(read(tag+'f')-read(tag+'r').T).mul(F(16,9))
    else:z=read(tag)
    assert list(z.c.shape)==b['shape']
    entries=[]
    for i,(x,y) in enumerate(zip(z.c.flat,z.r.flat)):
        center=F(float(x))*D
        a=round(center);r=math.ceil(abs(center-a)+F(float(y))*D)
        if a or r>1:entries.append([i,a,r])
    print(tag[:16],len(entries),np.max(z.r))
    Path(tag[:16]+'.json').write_text(json.dumps(dict(token=tag,shape=b['shape'],denominator=D,
        default=[0,1],entries=entries),separators=(',',':'))+'\n')
files=[Path(b['token'][:16]+'.json') for b in d['blocks']]
Path('intervals.json').write_text(json.dumps({p.stem:json.loads(p.read_text()) for p in files},separators=(',',':'))+'\n')
