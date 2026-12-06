#!/usr/bin/env python3
"""One complete open-return KKV matrix element to vacuum, original V123.
No intermediate amplitude pruning. Only the final middle-leg output is restricted to
support of the bra. Not a full L or S column.
"""
import argparse,itertools as it,json,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path.insert(0,str(ROOT/('bqg_v15' if (ROOT/'bqg_v15').exists() else 'v15')))
import safe_kkv as A
P=A.P
from volume_extension_audit import symapply

def run(kind,cycle):
    if kind=='symmetric':P.apply_volume_tensor_oriented=symapply
    A.WALL=7;m=A.modes();start=time.monotonic();neigh=P.NEIG[0];s0=(0,)*10
    s=tuple(int(e in {tuple(sorted((cycle[k],cycle[(k+1)%len(cycle)]))) for k in range(len(cycle))}) for e in P.EDGES)
    x={s0:np.ones((1,1),complex)};y=A.seed(s,'k0');X=A.trlift(x);Y=A.trlift(y)
    neigh=neigh[:-1] if kind=='original' else neigh
    r={'scope':'All oriented terms of one matrix element <vac|L_raw|cycle>, open intermediate spin routes and exact final overlap support; not full column or physical kernel.','volume':kind,'cycle':cycle,'cycle_spins2':s,'terms':[],'wall2':7}
    path=HERE/f'{kind}_vacuum_return.json'
    def save():path.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r),flush=True)
    Cx={};Cy={}
    for c in neigh:
        Cy[c]=A.apply(lambda t:A.cv(t,m,c),Y)
        r.setdefault('first_legs',[]).append({'edge':c,'CV_cycle_norm':A.norm(Cy[c]),'CV_cycle_blocks':len(Cy[c])});save()
    raw=0j
    for a,b,c in it.permutations(neigh,3):
        sg=(-1)**(next(i for i,w in enumerate(P.NEIG[0]) if w not in (a,b,c))+sum(p>q for i,p in enumerate((a,b,c)) for q in (a,b,c)[i+1:]))
        # With original V123, the source has only two nonzero spins. Acting with
        # C(V) on an already occupied edge cannot produce three nonzero V123 legs.
        absent=sum(s[P.EIDX[tuple(sorted((0,w)))]]==0 for w in neigh)
        zero=(kind=='original' and absent>=1 and (absent>=2 or s[P.EIDX[tuple(sorted((0,c)))]]!=0))
        if zero:
            assert A.norm(Cy[c])<1e-10
            z=0j
        else:
            if a not in Cx:Cx[a]=A.CK(X,m,a)
            z=-A.inner(Cx[a],A.CK(Cy[c],m,b,set(Cx[a])))
        raw+=sg*z;r['terms'].append({'edges':[a,b,c],'sign':sg,'re':z.real,'im':z.imag,'analytic_zero':zero});r['partial_raw']=[raw.real,raw.imag];r['seconds']=time.monotonic()-start;save()
    h=16j/9*raw
    r.update(completed=True,omitted_terms=24-len(r['terms']),raw_matrix_element=[raw.real,raw.imag],H_vacuum_to_cycle_conjugate=[h.real,h.imag],H_vacuum_residual_lower_bound=abs(h));save()
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--kind',choices=['original','symmetric'],default='original');p.add_argument('--cycle',nargs='+',type=int,default=[0,1,2,3]);a=p.parse_args();run(a.kind,a.cycle)
