"""Checks in the original sorted-neighbour convention with the V26 verifier."""
import sys,tempfile,shutil,runpy,contextlib,io,json
from pathlib import Path
import numpy as np
from build import v26,order,axes,rec,matrices,chi,nodes,orbit,sy
with tempfile.TemporaryDirectory() as d:
    dst=Path(d)/'v26'
    shutil.copytree(v26,dst)
    with contextlib.redirect_stdout(io.StringIO()):
        r=runpy.run_path(str(dst/'verify_return.py'))
def axis(v):
    d=sorted(v^b for b in axes)
    return rec(tuple(d.index(v^b) for b in axes))
count=0
for g in [r['trans'],r['swap'](1,2),r['swap'](2,4),r['swap'](4,8)]:
    p=tuple(axes.index(g(i)^g(0)) for i in axes)
    for v in order:
        assert sy.simplify(r['rec'](r['src'],g,v)*axis(v)-axis(g(v))*rec(p))==sy.zeros(2)
        count+=1
C,V,_=matrices()
assert np.linalg.norm(np.asarray(r['V'],float)/2**40-V)<1e-10
# Stabilizer at the representative rooted target interchanges axes 1 and 2.
g=r['swap'](1,2)
def action(s):
    from functools import reduce
    X=reduce(np.kron,[np.array(r['rec'](s,g,v),float) for v in nodes])
    idx=np.arange(64).reshape((2,)*6).transpose([nodes.index(g(v)) for v in nodes]).ravel()
    return X[idx]
B=np.array(r['C'],float)/2**40
err=np.linalg.norm(action(r['tgt'])@B@action(r['src']).T+B)
print('stabilizer',err,file=sys.stderr)
assert err<7e-9
print(json.dumps(dict(local_convention_checks=count,stabilizer_center_fro=err,
    V26_return_replay=True,translation_target_agrees=True),indent=2))
