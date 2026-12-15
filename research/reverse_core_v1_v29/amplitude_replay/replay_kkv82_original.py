#!/usr/bin/env python3
"""Independent replay entry point using unchanged original V01/V12 modules.
Local report used transcribed evaluator functions; this entry point must be
executed independently to certify byte-identical-source reproducibility.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[key]='1'
import json, sys, argparse
from pathlib import Path
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent
ORIG=HERE.parent/'original_sources/V01/bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12'
sys.path.insert(0,str(ORIG))
import interval_b as I
import parallel_B as N
import e_pilot as P
import numpy as np
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--verify-only',action='store_true')
    a=p.parse_args()
    j=json.loads((HERE/'KKV82_CERTIFICATE.json').read_text())
    c=np.array(j['center']);r=np.array(j['radius'])
    assert c.shape==r.shape==(64,1)
    bounds=[abs(F(float(x)))-F(float(y)) for x,y in zip(c.flat,r.flat)]
    assert sum(x>0 for x in bounds)==16
    assert bounds[50]==F(j['exact_witness_lower'])>F(530989771,10**10)
    print('saved interval witness verified; 16 strict nonzero entries')
    if a.verify_only:return
    s=P.parse(j['source']);t=P.parse(j['target']);q1,q2=map(tuple,j['squares']);union=tuple(j['active_nodes'])
    # Enumerate all potential root-square words, not just the selected word.
    import itertools
    squares=list(itertools.combinations((1,2,4,8),2))
    def supported(a,b):
        A=set(N.ed(a));B=set(N.ed(b))
        return all((y-x) in ((-2,0,2) if k in A&B else (-1,1) if k in A|B else (0,)) for k,(x,y) in enumerate(zip(s,t)))
    assert [(a,b) for a,b in itertools.combinations_with_replacement(squares,2) if supported(a,b)]==[(q1,q2)]
    assert all(abs(s[k]-t[k])==2 for k in set(N.ed(q1))&set(N.ed(q2)))
    L=I.raw(s,t,q1,q2,union);R=I.raw(t,s,q1,q2,union)
    B=(L-R.T).mul(F(16,9))
    assert B.c.shape==(64,1)
    lower=[abs(F(float(x)))-F(float(y)) for x,y in zip(B.c.flat,B.r.flat)]
    assert sum(x>0 for x in lower)>=16 and lower[50]>F(530989771,10**10)
    assert all(abs(F(float(x))-F(float(y)))<=F(float(u))+F(float(v)) for x,y,u,v in zip(c.flat,B.c.flat,r.flat,B.r.flat))
    print('original evaluator: 64/64 intervals overlap; rank one confirmed')
if __name__=='__main__':main()
