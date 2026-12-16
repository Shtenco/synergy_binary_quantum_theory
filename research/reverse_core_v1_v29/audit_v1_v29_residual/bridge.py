"""Audit the inherited KKV center against V12 recomputation; optical and ADM scope checks."""
import sys,json,ast,itertools as it
from pathlib import Path
from fractions import Fraction as F
import sympy as s
import numpy as np
root=Path(sys.argv[1])
data=json.loads((root/'V08'/'adm_grid_results.json').read_text())['production']
grid={}
for seed in (1782,6030,1020):
    rows=sorted((r for r in data if r['seed']==seed),key=lambda x:x['L'])
    assert [r['L'] for r in rows]==[6,18,54]
    for key in ('relative_defect','DD_relative_defect','DH_relative_defect'):
        a,b,c=[r[key] for r in rows]
        assert 0<=c<b<a and c<.05
        grid[key]=max(grid.get(key,0),c)
tree=ast.parse(Path(sys.argv[2]).read_text())
func=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='optical_matter')
exec(compile(ast.Module(body=[func],type_ignores=[]),'optical','exec'))
report=dict(grid_archived_L54_max=grid,optical=optical_matter())
# Directly certify dyadic reference by exact positive-pivot elimination.
D=2**40
C=np.zeros(4096,dtype=object)
for item in next((root/'V26').glob('*/kkv_center_sparse.txt')).read_text().split():
    i,x=map(int,item.split(':'));C[i]=x
C=C.reshape(64,64)
q=F(179,10000)+F(33,10**10)
A=s.Matrix((C.T@C).tolist())*int(q.denominator)**2-s.eye(64)*(q.numerator*D)**2
M=np.array(A.tolist(),dtype=object);prev=1
while len(M):
    pivot=M[0,0];assert pivot>0
    num=M[1:,1:]*pivot-M[1:,:1]*M[:1,1:]
    assert (num%prev==0).all()
    M=num//prev;prev=pivot
report['center_sigma_gt']=str(q)
if len(sys.argv)>3:
    z=np.load(sys.argv[3])
    assert z['center'].shape==z['radius'].shape==(64,64) and (z['radius']>=0).all()
    w=sum((abs(F(float(a))-F(int(x),D))+F(float(b)))**2 for a,b,x in zip(z['center'].flat,z['radius'].flat,C.flat))
    report.update(frobenius_error_sq=str(w),error_display=float(w)**.5,
                  covered=w<F(33,10**10)**2)
    assert report['covered'],report
print(json.dumps(report,indent=2))
