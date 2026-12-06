#!/usr/bin/env python3
"""Open E,K for all 32 all-jhalf K5 intertwiners at source 0.
Three volume candidates. A closed Gauss seed sector does not truncate outputs.
"""
import argparse,json,sys,time,math
from pathlib import Path
import numpy as np
from scipy import sparse as sp
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE/('bqg_v15' if (BASE/'bqg_v15').is_dir() else 'v15')))
import safe_kkv as A
from volume_extension_audit import symapply
P=A.P;F=A.F

def deformed_apply(T,s,v):
    # V_lambda=(I+lambda J_total^2)V_sym, lambda=4/3 (dimensionless test only).
    x=symapply(T,s,v)
    for l,w in enumerate(P.NEIG[v]):
        if w<v:x=P.apply_axis_np(x,l,P.epsilon_j(s[l]).conj().T)
    mats=[P.spin_mats_cached(k) for k in s]
    def J(x,k):return sum(P.apply_axis_np(x,l,mats[l][k]) for l in range(4))
    x=x+(4/3)*sum(J(J(x,k),k) for k in range(3))
    for l,w in enumerate(P.NEIG[v]):
        if w<v:x=P.apply_axis_np(x,l,P.epsilon_j(s[l]))
    return x

def run(kind,wall):
    A.WALL=wall
    if kind=='symmetric':P.apply_volume_tensor_oriented=symapply
    elif kind=='deformed':P.apply_volume_tensor_oriented=deformed_apply
    m=A.modes();s=(1,)*10
    B=F.localbasis(0,(1,)*4,'G');x={s:F.kron([B]+[sp.eye(2,format='csr')]*4).toarray()}
    start=time.monotonic()
    E=A.E(x,m);K=A.K(x,m)
    def check(z):
        err=0.;G=np.zeros((32,32),complex)
        for t,a in z.items():
            b=F.localbasis(0,P.local_spins(t,0),'G');d=A.B(0,t,'free').shape[1];y=a.reshape(d,-1)
            err+=float(np.linalg.norm(y-b@(b.conj().T@y))**2);G+=a.conj().T@a
        e=np.linalg.eigvalsh(G);return G,{'gauss_leak_F':math.sqrt(err),'blocks':len(z),'min':float(e[0]),'max':float(e[-1]),'trace':float(np.trace(G).real),'eigenvalues':e.tolist()}
    ge,re=check(E);gk,rk=check(K);assert max(re['gauss_leak_F'],rk['gauss_leak_F'])<1e-9
    for name,z in [('E',E),('K',K)]:
        ks=sorted(z);np.savez_compressed(HERE/f'{kind}_{name}_full.npz',keys=np.array(ks),**{f'b{i}':z[k] for i,k in enumerate(ks)})
    out={'scope':'one source, all 32 fixed all-jhalf Gauss inputs, open outputs; not full KKV or physical kernel','volume':kind,'wall2':wall,'input_dim':32,'E':re,'K':rk,'seconds':time.monotonic()-start}
    if kind=='original':
        fn=BASE/'bqg_v5'/'full_results.json'
        if fn.exists():
            d=json.loads(fn.read_text());e=np.array(d['node_spectra'][0]);err=float(np.max(abs(np.linalg.eigvalsh(ge)-e)));out['V5_node0_spectrum_error']=err;assert err<1e-9
    (HERE/f'{kind}_full_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--kind',choices=['original','symmetric','deformed'],required=True);p.add_argument('--wall2',type=int,default=7);a=p.parse_args();run(a.kind,a.wall2)
