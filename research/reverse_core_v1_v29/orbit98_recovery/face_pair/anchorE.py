import sys,json,math
from pathlib import Path
sys.path.insert(0,sys.argv[1])
import interval_b as I,parallel_B as N,numpy as np
from fractions import Fraction as F
q=(4,8)
def sector(j):return tuple(j if k in N.ed(q) else 1 for k in range(32))
E=I.fromI(I.C.block(sector(1),sector(2),q))
D=2**60
m=np.vectorize(lambda x:round(F(float(x))*D),otypes=[object])(E.c)
r=np.vectorize(math.ceil,otypes=[object])(np.vectorize(lambda x:F(float(x))*D,otypes=[object])(E.r)+abs(np.vectorize(lambda x:F(float(x))*D,otypes=[object])(E.c)-m))
assert m.shape==(16,16)
Path('anchorE.json').write_text(json.dumps(dict(denominator=D,center=m.tolist(),radius=r.tolist()),separators=(',',':'))+'\n')
print(np.linalg.svd(E.c,compute_uv=False))
