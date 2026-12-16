"""Recompute V12 NPZ for V23/24 by the original formula. Run once per direction."""
import sys,json,zipfile
from pathlib import Path
p=Path(sys.argv[1])
sys.path.insert(0,str(p))
import interval_b as I, numpy as np
from fractions import Fraction
j=json.loads((p/'parallel_B_results.json').read_text())
s,t,q,r,n=map(tuple,[j[k] for k in ('s','t','q1','q2','active')])
assert q!=r
mode=sys.argv[2]
if mode in ('f','r'):
    if mode=='r':s,t=t,s
    A=I.raw(s,t,q,r,n)
    np.savez(mode+'.npz',c=A.c,r=A.r)
else:
    def load(tag):
        z=np.load(tag+'.npz')
        return I.B(z['c'],z['r'])
    M=(load('f')-load('r').T).mul(Fraction(16,9))
    Y=I.B(np.linalg.inv(M.c))
    e=(I.eye(64)-Y@M).normbound()
    assert e<1
    print('defect',e,'max radius',M.r.max())
    np.savez('kkv_interval_matrix.npz',center=M.c,radius=M.r)
    with zipfile.ZipFile('v12.zip','w') as z:z.write('kkv_interval_matrix.npz')
