"""Verify the deposited local enclosures and require all expected joint tests."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("assertions required")
import joint
from cert import check
root=Path(__file__).resolve().parent
local={}
for tag in ('anchorE','cross','face3','face4','face5'):
    o=json.loads((root/(tag+'.json')).read_text())
    o['face']=tag
    local[tag]=check(o)
assert len(joint.tests)==9
assert F(joint.tests[6]["sigma_exact_lower"]) > F(234,10**10)
assert joint.tests[1]['rank_at_least']==192
assert joint.tests[6]['rank_at_least']==32
print(json.dumps(dict(local=local,tests=joint.tests,anchor_weighted_sq=str(joint.anchor_sq),
 mixed_required_sq=str(joint.anchor_sq/joint.other_norm_sq)),indent=2))
