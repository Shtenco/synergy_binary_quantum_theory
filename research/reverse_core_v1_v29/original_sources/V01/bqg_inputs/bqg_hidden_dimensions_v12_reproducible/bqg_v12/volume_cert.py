import json
from pathlib import Path
from fractions import Fraction as F
import certify_unique as C
A=C.volume((1,1,1,1),0,0)
lo=min(A[i,i].l-sum(A[i,j].ab() for j in range(len(A)) if i!=j) for i in range(len(A)))
assert lo>0
v=F(lo,C.SCALE);normalized=v*F(50,59);out=dict(anchor_volume_lower_exact=str(v),anchor_volume_lower=float(v),normalized_anchor_lower_exact=str(normalized),normalized_anchor_lower=float(normalized));Path('volume_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
