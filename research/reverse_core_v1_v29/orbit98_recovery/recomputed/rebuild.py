import os,sys,json,itertools as it,math
from pathlib import Path
from fractions import Fraction as F
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
sys.path.insert(0,sys.argv[1])
import interval_b as I,parallel_B as N,e_pilot as P,numpy as np
d=json.loads(Path(sys.argv[2]).read_text());t=P.parse(d['target'])
b=d['blocks'][6+int(sys.argv[3])]
s=P.parse(b['source'])
qs=[]
for a,c in it.combinations_with_replacement(it.combinations((1,2,4,8),2),2):
    A=set(N.ed(a));B=set(N.ed(c))
    if all((y-x) in ((-2,0,2) if k in A&B else (-1,1) if k in A|B else (0,)) for k,(x,y) in enumerate(zip(s,t))):
        assert all(abs(s[k]-t[k])==2 for k in A&B)
        qs.append((a,c))
(a,c),=qs
u=tuple(b['active'])
assert tuple(sorted(set(N.nodes(a))|set(N.nodes(c))))==u
x,y=(s,t) if sys.argv[4]=='f' else (t,s)
z=I.raw(x,y,a,c,u)
np.savez(b['token']+sys.argv[4]+'.npz',c=z.c,r=z.r)
