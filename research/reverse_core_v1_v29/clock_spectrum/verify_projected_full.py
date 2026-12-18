from pathlib import Path
from fractions import Fraction as F
import json
x=json.loads(Path('private_block.json').read_text())
y=json.loads(Path('projected_1681.json').read_text())
assert x['source']==y['source'] and x['target']==y['target'] and x['shape']==y['shape']
n=0;delta=F(0)
for a,b,r,s in zip(x['center'],y['center'],x['radius'],y['radius']):
 for ai,bi,ri,si in zip(a,b,r,s):
    d=abs(F(ai)-F(bi));assert d<=F(ri)+F(si);delta=max(delta,d);n+=1
print('original full KKV interval overlaps',n,'/',n,'max center difference',float(delta))
