#!/usr/bin/env python3
"""Open two-step returns of frozen local K5 E and F/R. Not full HDA or physical time."""
import sys,itertools as it,concurrent.futures as cf,json,hashlib,time,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
sys.path.insert(0,str(ROOT/('bqg_v19' if (ROOT/'bqg_v19').exists() else 'v19')))
from history_branches import branches,kron,P

def worker(v):
    keys,F,R,counts=branches(v)
    return v,dict(zip(keys,F)),dict(zip(keys,R)),counts

def gram(a,b):
    return sum((a[k].conj().T@b[k] for k in a.keys()&b.keys()),np.zeros((32,32),complex))
def herm(a): return (a+a.conj().T)/2

def run():
    start=time.monotonic();ds={};counts=[];checks=[]
    with cf.ProcessPoolExecutor(max_workers=3) as pool:
        for v,F,R,c in pool.map(worker,range(5)):
            E={k:(F[k]-R[k])/(2j) for k in F}; ds[v]=[F,R,E];counts.append(c)
            path=ROOT/('bqg_v19' if (ROOT/'bqg_v19').exists() else 'v19')/f'node{v}_history_grams.npz'
            if path.exists():
                with np.load(path) as z:
                    checks.append(max(float(np.max(abs(gram(F,F)-z['FF']))),float(np.max(abs(gram(R,R)-z['RR']))),float(np.max(abs(gram(F,R)-z['FR']))),float(np.max(abs(gram(E,E)-z['EGram'])))))
            print('node',v,'blocks',len(E),'elapsed',time.monotonic()-start,flush=True)
    words=[''.join(w) for w in it.product('IXYZ',repeat=5)];ps=np.array([kron(w) for w in words]);pflat=ps.reshape(1024,-1).conj();
    def pauli(A):
        c=(pflat@A.ravel()/32);order=np.argsort(-abs(c));ys=np.array([w.count('Y')%2==1 for w in words]);return {'op_norm':float(np.linalg.norm(A,2)),'frobenius':float(np.linalg.norm(A)),'real_max':float(np.max(abs(A.real))),'imag_max':float(np.max(abs(A.imag))),'odd_Y_count':int(np.count_nonzero(abs(c[ys])>1e-10)),'even_Y_count':int(np.count_nonzero(abs(c[~ys])>1e-10)),'single_Y_coefficients':[float(c[words.index('I'*v+'Y'+'I'*(4-v))].real) for v in range(5)],'top':[{'word':words[k],'re':float(c[k].real),'im':float(c[k].imag)} for k in order[:10]]}
    E=np.array([[gram(ds[v][2],ds[w][2]) for w in range(5)] for v in range(5)])
    branches10=[ds[v][a] for v in range(5) for a in range(2)]
    J=np.array([[gram(a,b) for b in branches10] for a in branches10]);JM=J.transpose(0,2,1,3).reshape(320,320)
    EM=E.transpose(0,2,1,3).reshape(160,160)
    assert np.max(abs(EM-EM.conj().T))<1e-10
    ev=np.linalg.eigvalsh(EM);jv=np.linalg.eigvalsh(JM);assert ev[0]>-1e-9 and jv[0]>-1e-9
    assert max(checks,default=0)<1e-9
    rows=[];probe=np.ones(1,complex)
    for _ in range(5):probe=np.kron(probe,np.array([1,1j])/np.sqrt(2))
    Ys=[kron('I'*v+'Y'+'I'*(4-v)) for v in range(5)]
    for v,w in it.combinations(range(5),2):
        q=E[v,w];a=(q-q.conj().T)/1j;b=herm(q)
        row={'pair':[v,w],'common_blocks':len(ds[v][2].keys()&ds[w][2].keys()),'cross_return_F':float(np.linalg.norm(q)),'commutator_over_i':pauli(a),'symmetric_return':pauli(b),'walsh_commutator_expectation':float(np.vdot(probe,a@probe).real),'mixed_orientation_contrast':[float(np.trace(Y@a).real/16) for Y in Ys]}
        rows.append(row)
    # All ordered F/R cross-node returns; imaginary antisymmetric interference for each pair.
    hr=[]
    for i,j in it.combinations(range(10),2):
        a=(J[i,j]-J[i,j].conj().T)/(2j)
        hr.append({'branches':[[i//2,'FR'[i%2]],[j//2,'FR'[j%2]]],'odd_phase':pauli(a)})
    joint=sum(E[v,v] for v in range(5));sumE=E.sum(axis=(0,1));eig=np.linalg.eigvalsh(sumE)
    # Projected norm for any real lapse N at fixed Walsh input; cross terms retained.
    lapse=np.array([[np.vdot(probe,E[v,w]@probe).real for w in range(5)] for v in range(5)])
    # Complete normalized forward-backward history channel, now with node labels.
    G=sum(J[i,i] for i in range(10));d,U=np.linalg.eigh(G);W=(U/np.sqrt(d))@U.conj().T
    channel=[]
    for v,Y in enumerate(Ys):
        states=[]
        for sg in (1,-1):
            rho=(np.eye(32)+sg*Y)/32
            z=np.array([[np.trace(W@J[j,i]@W@rho) for j in range(10)] for i in range(10)])
            assert abs(np.trace(z)-1)<1e-10;assert np.linalg.eigvalsh(z)[0]>-1e-10;states.append(z)
        channel.append(float(np.sum(abs(np.linalg.eigvalsh(states[0]-states[1])))/2))
    result={'scope':'Actual two-step projected returns P E_v E_w P=(E_v P)^dagger E_w P, from original local V6 transcription and V19 separate F/R; no higher open output, no physical time/HDA or KKV claim. F/R adjoints assume frozen operator definitions. Node-label channel is optional mathematical normalization, not physical measure.','input_dim':32,'branches':10,'primitive_routes':counts,'archived_V19_gram_max_error':max(checks,default=None),'E_combined_output_rows':sum(next(ds[v][2][k].shape[0] for v in range(5) if k in ds[v][2]) for k in set().union(*(ds[v][2] for v in range(5)))),'E_joint_rank':int(sum(ev>1e-9)),'E_joint_min':float(ev[0]),'E_joint_max':float(ev[-1]),'FR_joint_rank':int(sum(jv>1e-9)),'FR_joint_min':float(jv[0]),'FR_joint_max':float(jv[-1]),'pair_returns':rows,'FR_pair_interference':hr,'joint_constraint_minmax':np.linalg.eigvalsh(joint)[[0,-1]].tolist(),'uniform_lapse_minmax':eig[[0,-1]].tolist(),'walsh_lapse_gram':lapse.tolist(),'walsh_lapse_spectrum':np.linalg.eigvalsh(lapse).tolist(),'node_label_orientation_trace_distances':channel,'seconds':time.monotonic()-start}
    np.savez_compressed(HERE/'return_grams.npz',E=E,FR=J)
    (HERE/'return_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('pair_returns','FR_pair_interference')},indent=2),flush=True)
    for r in rows: print(r['pair'],r['commutator_over_i']['op_norm'],r['commutator_over_i']['odd_Y_count'],r['commutator_over_i']['single_Y_coefficients'],r['walsh_commutator_expectation'],r['commutator_over_i']['top'][:2],flush=True)
    print('max FR pair',max((r for r in hr),key=lambda r:r['odd_phase']['op_norm']),flush=True)
if __name__=='__main__':run()
