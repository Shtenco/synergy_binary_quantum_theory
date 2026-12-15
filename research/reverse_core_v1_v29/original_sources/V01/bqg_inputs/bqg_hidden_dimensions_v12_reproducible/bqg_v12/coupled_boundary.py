"""V12 full reverse preimages for a genuine two-half carrier with frozen links.
A crossed-pair KKV output at root 0, all 16 B preimages and no E preimage.
Numerical all 24 triples, both orders, Hermitian completion, for this row only.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import itertools as it, json,time,math
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import numpy as np
import parallel_B as B
import frontier as F
H=Path(__file__).parent
s=(1,)*32;q1,q2=(1,8),(2,8);a,b=set(F.QS[q1]),set(F.QS[q2]);t=tuple(x+int(k in a)+int(k in b) for k,x in enumerate(s));link={i for i,(v,w) in enumerate(F.ED) if v^w==8};union=tuple(sorted(set(B.nodes(q1))|set(B.nodes(q2))))
E=set(F.outputs(t,F.EOP.values()));K=set(F.outputs(t,F.BOP));es=[z for z in E if all(z[k]==1 for k in link)];bs=sorted(z for z in K if all(z[k]==1 for k in link));assert not es and len(bs)==16 and bs[0]==s
# Pair is fixed by 3 altered cross links, including the unique doubled shift.
for z in bs:
    p=[(u,v) for u,v in it.combinations_with_replacement(F.QS,2) if F.support(z,t,[tuple((k,(-2,0,2) if k in set(F.QS[u])&set(F.QS[v]) else (-1,1)) for k in sorted(set(F.QS[u])|set(F.QS[v])))])]
    assert p==[(q1,q2)],p

def worker(i):
    z=bs[i];start=time.monotonic();L,_=B.raw(z,t,q1,q2,union);R,_=B.raw(t,z,q1,q2,union);M=16j/9*(L-R.conj().T);sv=np.linalg.svd(M,compute_uv=False);near=sum(v&8==0 and w&8==0 and z[k]!=1 for k,(v,w) in enumerate(F.ED));far=sum(v&8!=0 and w&8!=0 and z[k]!=1 for k,(v,w) in enumerate(F.ED));d=dict(i=i,sector=F.key(z),near=near,far=far,shape=list(M.shape),rank=int(sum(sv>1e-10)),smin=float(sv[-1]),fro=float(np.linalg.norm(M)),seconds=time.monotonic()-start);np.savez_compressed(H/f'boundary_block_{i:02}.npz',B=M,meta=json.dumps(d));print(d,flush=True);return d

def assemble():
    done={i:np.load(H/f'boundary_block_{i:02}.npz') for i in range(16) if (H/f'boundary_block_{i:02}.npz').exists()};rows=[json.loads(str(v['meta'])) for v in done.values()];res=dict(scope=__doc__,input_sectors=16,E_preimages=0,B_preimages=16,full_reverse_E=len(E),full_reverse_B=len(K),computed=len(done),active=union,rows=rows)
    if 0 in done:
        M0=done[0]['B'];groups={}
        for name,ids in [('all_other',[i for i in done if i]),('both_halves',[r['i'] for r in rows if r['near'] and r['far']]),('one_half',[r['i'] for r in rows if bool(r['near'])!=bool(r['far'])])]:
            if not ids:continue
            M=np.hstack([done[i]['B'] for i in ids]);u,d,vh=np.linalg.svd(M,full_matrices=False);rk=int(sum(d>1e-10));Q=u[:,:rk];R=M0-Q@(Q.conj().T@M0);x=-np.linalg.pinv(M)@M0;groups[name]=dict(ids=ids,shape=list(M.shape),rank=rk,smin_positive=float(d[rk-1]),anchor_residual=float(np.linalg.norm(R)),relative_residual=float(np.linalg.norm(R)/np.linalg.norm(M0)),minimum_correction_op=float(np.linalg.norm(x,2)),minimum_correction_fro=float(np.linalg.norm(x)),minimum_correction_residual=float(np.linalg.norm(M@x+M0)))
        res['groups']=groups
    (H/'coupled_boundary_results.json').write_text(json.dumps(res,indent=2)+'\n');print('ASSEMBLED',res.get('groups',{}),flush=True)
if __name__=='__main__':
    # Anchor and truly coupled sources first; complete all 16 if possible.
    order=[0]+[i for i,z in enumerate(bs) if i and any(z[k]!=1 for k,(v,w) in enumerate(F.ED) if not(v&8 or w&8)) and any(z[k]!=1 for k,(v,w) in enumerate(F.ED) if v&8 and w&8)];order+= [i for i in range(16) if i not in order]
    with ProcessPoolExecutor(max_workers=2) as pool:
        futures={pool.submit(worker,i):i for i in order if not (H/f'boundary_block_{i:02}.npz').exists()}
        for f in as_completed(futures):f.result();assemble()
    assemble()
