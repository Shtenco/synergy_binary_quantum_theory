#!/usr/bin/env python3
"""Selected odd-output matrix element of completed symmetric KKV on uniform triangles.
Full intermediate spin routes reaching the final overlap retained. Not full B column.
"""
import sys,itertools as it,math,json,time,functools as ft
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE));import joint_compensation as J
from volume_extension_audit import symapply
import safe_kkv as A
P=A.P;F=A.F;P.apply_volume_tensor_oriented=symapply;A.WALL=7

def setup(kind):
    m=A.modes(); x={s:A.seed(s,'k0')[s]/math.sqrt(10) for s in J.tri}
    if kind=='seven':
        s=tuple(int(0 in e or 1 in e) for e in P.EDGES)
        U=[]
        for p in it.permutations([2,3,4]):
            g=(0,1)+p;t,M=J.relabel(s,g);assert t==s;U.append(J.sign(p)*M)
        Z=sum(U)/6;ev,V=np.linalg.eigh(Z);assert ev[-1]>1-1e-10
        z=V[:,-1:];z*=np.sign(z[np.argmax(abs(z)),0].real)
        b=F.localbasis(0,P.local_spins(s,0),'G').toarray();y={s:(b@z.reshape(2,-1)).reshape(-1,1)}
    else:
        cyc=(0,1,2,3,4);es={tuple(sorted((a,b))) for a,b in zip(cyc,cyc[1:]+cyc[:1])};s=tuple(int(e in es) for e in P.EDGES);y=A.seed(s,'k0');z=np.ones((1,1))
    assert abs(A.norm(x)-1)<1e-10 and abs(A.norm(y)-1)<1e-10
    return m,x,y,s,z

def run(kind,a,b,c):
    start=time.monotonic();m,x,y,s,z=setup(kind);X=A.trlift(x);Y=A.trlift(y)
    def note(*p):print(kind,a,b,c,*p,round(time.monotonic()-start,3),flush=True)
    # Use full first/last leg supports, exact restriction at overlap only.
    Cx=A.CK(X,m,a);note('CKx',len(Cx),A.norm(Cx))
    Cy=A.CK(Y,m,a);note('CKy',len(Cy),A.norm(Cy))
    Vx=A.apply(lambda t:A.cv(t,m,c),X);Vy=A.apply(lambda t:A.cv(t,m,c),Y);note('CV',len(Vx),len(Vy))
    f=-A.inner(Cy,A.CK(Vx,m,b,set(Cy)));note('forward',f)
    r=-A.inner(Cx,A.CK(Vy,m,b,set(Cx)));note('reverse',r)
    sg=(-1)**(next(i for i,w in enumerate(P.NEIG[0]) if w not in (a,b,c))+sum(p>q for i,p in enumerate((a,b,c)) for q in (a,b,c)[i+1:]))
    d=dict(kind=kind,edges=[a,b,c],sign=sg,forward=[f.real,f.imag],reverse=[r.real,r.imag],target_spins2=s,target_coefficients=[[v.real,v.imag] for v in z.ravel()],seconds=time.monotonic()-start)
    (HERE/f'{kind}_{a}{b}{c}.json').write_text(json.dumps(d,indent=2)+'\n');print(d,flush=True)
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))
