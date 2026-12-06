#!/usr/bin/env python3
"""Open vacuum adjoint KKV term, symmetric volume. No amplitude pruning."""
import sys,math,time,json,resource
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT/('bqg_v15' if (ROOT/'bqg_v15').exists() else 'v15')))
import safe_kkv as A
from volume_extension_audit import symapply
P=A.P;F=A.F

def gauss(x):
    g={};err=0.
    for s,z in x.items():
        b=F.localbasis(0,P.local_spins(s,0),'G');n=b.shape[0]
        z=z.reshape(n,-1);y=b.conj().T@z
        err+=np.linalg.norm(z-b@y)**2
        if y.size:g[s]=np.asarray(y).reshape(-1,1)
    return g,math.sqrt(err)

def save(name,x):
    keys=sorted(x);np.savez_compressed(HERE/(name+'.npz'),keys=np.array(keys,dtype=int),**{f'b{i}':x[s] for i,s in enumerate(keys)})

def load(name):
    with np.load(HERE/(name+'.npz')) as z:return {tuple(map(int,s)):z[f'b{i}'] for i,s in enumerate(z['keys'])}

def run(a=1,b=2,c=3):
    P.apply_volume_tensor_oriented=symapply;A.WALL=6;m=A.modes();X=A.trlift({(0,)*10:np.ones((1,1),complex)});t=time.monotonic()
    def note(tag,x):print(tag,len(x),A.norm(x),'max spin2',max((max(s) for s in x),default=0),'seconds',time.monotonic()-t,'rss MiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,flush=True)
    f=f'CK{a}';g=f'CK{b}CK{a}'
    y=load(f) if (HERE/(f+'.npz')).exists() else A.CK(X,m,a);note('CK_a',y);save(f,y)
    z=load(g) if (HERE/(g+'.npz')).exists() else A.CK(y,m,b);note('CK_b CK_a',z);save(g,z)
    w=A.apply(lambda s:A.cv(s,m,c),z);note('CV_c CK_b CK_a',w)
    g,err=gauss(A.untrace(w));note('Gauss',g);assert err<1e-9,err
    save(f'adj_{a}{b}{c}',g)
    (HERE/f'adj_{a}{b}{c}.json').write_text(json.dumps(dict(scope='Single open adjoint ordered term on zero-spin vacuum, symmetric candidate, no physical kernel',edges=[a,b,c],output_blocks=len(g),output_dimension=sum(z.size for z in g.values()),norm=A.norm(g),gauss_leak=err,max_spin2=max(map(max,g)),seconds=time.monotonic()-t),indent=2)+'\n')
if __name__=='__main__':
    args=list(map(int,sys.argv[1:]));
    if len(args)==2:
        for c in range(1,5):
            if c not in args:run(*args,c)
    else:run(*args)
