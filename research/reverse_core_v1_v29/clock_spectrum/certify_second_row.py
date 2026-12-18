"""Full-Q2 private row certificate, if projected second candidate has passed."""
from fractions import Fraction as F
from pathlib import Path
import numpy as np
exec(Path('second_private.py').read_text().split('out=[];nc=0')[0])
# use same exact arithmetic as private P certificates, without running their main loop
src=Path('certify_private_rows.py').read_text()
exec(src[src.index('def mat('):src.index("A=json.loads")])
r=json.loads(Path('projected_second_9.json').read_text())
assert 'right_inverse' in r
s,t=bytes(map(int,r['source'])),bytes(map(int,r['target']))
assert max(s)==3 and max(t)==2 and s not in direct
assert max2(s)=={(0,t)}
sig,err,_=right_cert(r)
lower=sig**2/F(3**13*2**4)
# This source's possible output support in all Q2 is exactly one row.
# Its whole orbit provides a right inverse, covariant by averaging.
w=bytes(map(int,R[r['row']][3]));assert t==w
ns=len(images(s));nt=16*len({bytes(map(t.__getitem__,g)) for g in group[:24]});assert ns%nt==0
out=dict(row=r['row'],source=r['source'],target=r['target'],source_orbit=ns,row_orbit=nt,source_per_row=ns//nt,
 sigma_lower=str(sig),gram_lower=str(lower),defect_squared_upper=float(err))
Path('second_row_certificate.json').write_text(json.dumps(out,indent=1)+'\n')
print(out)
