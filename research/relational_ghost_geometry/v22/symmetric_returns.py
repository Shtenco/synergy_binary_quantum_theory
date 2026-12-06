#!/usr/bin/env python3
"""V22 all-node open E with symmetric volume and V20 return comparison."""
import sys, itertools as it, json, time, concurrent.futures as cf
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
for v in (6,15,19,21):sys.path.insert(0,str(ROOT/f'bqg_v{v}'))
import history_branches as HB
from volume_extension_audit import symapply
from automorphism_audit import recouplings,k5_rep

def worker(v):
    HB.PW.apply_volume_tensor_oriented=symapply;HB.projected.cache_clear()
    k,F,R,c=HB.branches(v);return v,{s:(a-b)/(2j) for s,a,b in zip(k,F,R)},c

def gram(a,b):return sum((a[k].conj().T@b[k] for k in a.keys()&b.keys()),np.zeros((32,32),complex))
def run():
    start=time.monotonic();ds={};counts=[]
    with cf.ProcessPoolExecutor(max_workers=3) as pool:
        for v,E,c in pool.map(worker,range(5)):
            ds[v]=E;counts.append(c);print('node',v,'blocks',len(E),'paths',c,'seconds',time.monotonic()-start,flush=True)
    E=np.array([[gram(ds[v],ds[w]) for w in range(5)] for v in range(5)])
    original=np.load(ROOT/'bqg_v20'/'return_grams.npz')['E'];N=32
    ref=np.load(ROOT/'bqg_v16'/'symmetric_E_full.npz');A=sum(ref[k].conj().T@ref[k] for k in ref.files if k.startswith('b'))
    er=float(np.max(abs(E[0,0]-A)));assert er<1e-10,er
    rows=[];I=np.eye(N);pairs=list(it.combinations(range(5),2));rec,_=recouplings()
    for g in it.permutations(range(5)):
        U,s=k5_rep(g,rec);rows.append(max(float(np.linalg.norm(U@E[v,w]@U.T-s[v]*s[w]*E[g[v],g[w]])) for v in range(5) for w in range(5)))
    def analyze(G):
        J=G.transpose(0,2,1,3).reshape(160,160);ev=np.linalg.eigvalsh(J);M=sum(G[v,v] for v in range(5));em=np.linalg.eigvalsh(M)
        co=np.ones(1,complex)
        for _ in range(5):co=np.kron(co,np.array([1,1j])/np.sqrt(2))
        pp=[]
        for v,w in pairs:
            C=(G[v,w]-G[w,v])/1j;norm=float(np.linalg.norm(C,2));pp.append({'pair':[v,w],'op_norm':norm,'frobenius':float(np.linalg.norm(C)),'single_Y_coeffs':[float(np.trace(HB.kron('I'*u+'Y'+'I'*(4-u))@C).real/32) for u in range(5)],'uniform_Walsh_expectation':float(np.vdot(co,C@co).real),'necessary_product_normalized_B_norms':2*norm/9})
        L=np.zeros((1024,1024),complex)
        for R in G.reshape(25,32,32):
            K=np.kron(I,R)-np.kron(R.T,I);L+=K.conj().T@K
        es=np.linalg.eigvalsh(L)
        return {'joint_minmax':ev[[0,-1]].tolist(),'joint_rank':int(sum(ev>1e-9)),'master_minmax':em[[0,-1]].tolist(),'master_trace':float(np.trace(M).real),'commutant_gap':float(es[1]),'commutant_nullity':int(sum(es<1e-9)),'pairs':pp}
    r={'scope':'Open all-node fixed all-jhalf K5 Euclidean returns, alternative symmetric V, not full Lorentzian or HDA','original':analyze(original),'symmetric':analyze(E),'node0_reference_max_error':er,'full_S5_signed_covariance_count':sum(x<1e-9 for x in rows),'full_S5_max_error':max(rows),'route_counts':counts,'seconds':time.monotonic()-start}
    np.savez_compressed(HERE/'symmetric_return_grams.npz',E=E);(HERE/'symmetric_return_results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2),flush=True)
if __name__=='__main__':run()
