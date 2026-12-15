#!/usr/bin/env python3
"""Independent exact integer check of saved interval minors.
All float inputs interpreted as exact dyadic rationals. The candidate inverse
is quantized independently. No floating point matrix arithmetic in the proof.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse,json,math,hashlib
import numpy as np

def verify(path):
    with np.load(path,allow_pickle=False) as d:
        c=d['center'];r=d['radius'];y=d['preconditioner']
    n=c.shape[0];assert c.shape==r.shape==y.shape==(n,n)
    assert np.isfinite(c).all() and np.isfinite(r).all() and np.isfinite(y).all() and (r>=0).all()
    # Independent quantization. Scale selection is checked by integer overflow bound.
    a,b=6,44;sy,sb=1<<a,1<<b;scale=sy*sb
    Y=np.array([round(F(float(x))*sy) for x in y.flat],dtype=np.int64).reshape(n,n)
    B=np.array([round(F(float(x))*sb) for x in c.flat],dtype=np.int64).reshape(n,n)
    rowy=[sum(abs(int(x)) for x in row) for row in Y]
    cap=max(rowy)*max(abs(int(x)) for x in B.flat);assert cap+scale<2**63
    # Every dot product, including each intermediate partial sum, fits signed int64.
    D=np.eye(n,dtype=np.int64)*scale-Y@B
    rowd=[sum(abs(int(x)) for x in row) for row in D]
    E=np.array([math.ceil(abs(F(float(x))*sb-int(z))+F(float(w))*sb) for x,w,z in zip(c.flat,r.flat,B.flat)],dtype=np.int64).reshape(n,n)
    rowe=[sum(int(x) for x in row) for row in E];assert max(rowe)*max(rowy)<2**63
    err=[sum(abs(int(x))*z for x,z in zip(row,rowe)) for row in Y]
    defect=F(max(x+z for x,z in zip(rowd,err)),scale);ynorm=F(max(rowy),sy)
    assert defect<1 and ynorm>0
    lower=(1-defect)/ynorm
    return {'file':path.name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'rank':n,'scales_bits':[a,b],'int64_dot_abs_bound':cap,'int64_safe':True,'defect_upper_exact':str(defect),'defect_upper_decimal':float(defect),'inverse_norm_upper_exact':str(ynorm),'lower_exact':str(lower),'lower_decimal':float(lower)}
def main():
    a=argparse.ArgumentParser();a.add_argument('minors',nargs='+',type=Path);a.add_argument('--out',type=Path);p=a.parse_args();v=[verify(f) for f in p.minors];s=json.dumps({'scope':__doc__,'certificates':v},indent=2)+'\n';print(s,end='');
    if p.out:p.out.write_text(s)
if __name__=='__main__':main()
