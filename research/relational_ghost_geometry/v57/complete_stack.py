#!/usr/bin/env python3
"""V57: extend saved V56 KKV blocks. Checkpoint each new block; no re-evaluation of the four archived blocks."""
import os,sys,json,math,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
HERE=Path(__file__).resolve().parent; OLD=HERE.parent/'bqg_v56';sys.path.insert(0,str(OLD))
import targeted_mixed_B as M
F,P=M.F,M.P
r=json.loads((OLD/'mixed_B_block_results.json').read_text());w=json.loads((M.BASE/'repair_witness_results.json').read_text())['witnesses'][1];m=json.loads((M.BASE/'rooted_open_metadata.json').read_text());rows=[x for x in m if x['representative']==w['representative'] and x['square']==w['square']]
s=tuple(r['spins_in']);odd=tuple(r['old_odd_input']);q1,q2=map(tuple,r['square_pair']);union=tuple(r['active_nodes']);na=M.nodes(q1);spect=tuple(v for v in union if v not in na);order=na+spect;ax=[order.index(v) for v in union];n=len(order)
def worker(i):
    row=rows[i];t=tuple(row['spins_out']);k=row['block'];p=HERE/f'block_{i:02}.npz'
    if p.exists():return i,'checkpoint'
    assert all(abs(a-b)==int(e in set(M.ed(q1))|set(M.ed(q2))) for e,(a,b) in enumerate(zip(s,t)))
    start=time.monotonic();L,terms=M.raw(s,t,q1,q2,union);Lr,rev=M.raw(t,s,q1,q2,union);B=16j/9*(L-Lr.conj().T)
    with np.load(M.BASE/'rooted_open_EK.npz') as z:E=z[f'E{k}']
    D=math.prod(M.gd(t,v) for v in spect);A=np.kron(2*E/3,np.eye(D));do=tuple(M.gd(t,v) for v in order);di=tuple(M.gd(odd,v) for v in order);A=A.reshape(do+di).transpose(ax+[n+j for j in ax]).reshape(math.prod(do),math.prod(di));assert A.shape[0]==B.shape[0]
    info=dict(index=i,block=k,output_spins=list(t),shape=list(B.shape),B_rank=int(np.linalg.matrix_rank(B,tol=1e-10)),B_fro=float(np.linalg.norm(B)),A_rank=int(np.linalg.matrix_rank(A,tol=1e-10)),A_fro=float(np.linalg.norm(A)),terms=terms,reverse_terms=rev,seconds=time.monotonic()-start)
    np.savez_compressed(p,B=B,A=A,L=L,Lr=Lr,info=json.dumps(info));M.CK.cache_clear();M.K.cache_clear();F.localmat.cache_clear();F.cv.cache_clear()
    return i,info['seconds'],B.shape,info['B_rank']
def assemble():
    with np.load(OLD/'mixed_B_stack.npz') as old:
        oldmeta=json.loads((OLD/'mixed_B_stack_results.json').read_text());blocks=[];As=[];record=[];off=0
        for i,info in enumerate(oldmeta['output_blocks']):
            b=old[f'B{i}'];a=old['A'][off:off+b.shape[0]];off+=b.shape[0];blocks.append(b);As.append(a);record.append(info)
    for i in range(len(record),len(rows)):
        p=HERE/f'block_{i:02}.npz'
        if not p.exists():break
        with np.load(p) as z:record.append(json.loads(str(z['info'])));blocks.append(z['B']);As.append(z['A'])
    progress=[]
    for i in range(1,len(blocks)+1):
        B=np.vstack(blocks[:i]);A=np.vstack(As[:i]);u,sv,vh=np.linalg.svd(B,full_matrices=False);rk=int(sum(sv>1e-10));Q=u[:,:rk];R=A-Q@(Q.conj().T@A);rs=np.linalg.svd(R,compute_uv=False);X=(vh[:rk].conj().T/sv[:rk])@(Q.conj().T@A)
        d=dict(blocks=i,rows=B.shape[0],B_rank=rk,A_rank=int(np.linalg.matrix_rank(A,tol=1e-10)),R_rank=int(sum(rs>1e-9)),R_op=float(rs[0]),relative_residual=float(np.linalg.norm(R)/np.linalg.norm(A)),B_min_positive=float(sv[rk-1]),solution_op=float(np.linalg.norm(X,2)),solution_fro=float(np.linalg.norm(X)),equation_residual=float(np.linalg.norm(B@X-A)),R_singular_values=rs.tolist());progress.append(d)
    np.savez_compressed(HERE/'complete_stack.npz',B=B,A=A,solution=X,schur=R.conj().T@R)
    report=dict(scope='Selected shared even input, odd input, node 0, sixteen E output blocks from one square; not all H output rows or full physical kernel.',reused_blocks=len(oldmeta['output_blocks']),completed_blocks=len(record),total_target_blocks=len(rows),B_shape=list(B.shape),A_shape=list(A.shape),progress=progress,output_blocks=record)
    (HERE/'complete_stack_results.json').write_text(json.dumps(report,indent=2)+'\n');print('FINAL',{k:v for k,v in progress[-1].items() if k!='R_singular_values'},flush=True)
if __name__=='__main__':
    start=time.monotonic();lo=int(sys.argv[1]) if len(sys.argv)>1 else 4;hi=int(sys.argv[2]) if len(sys.argv)>2 else len(rows);print('targets',len(rows),'reuse 4; range',lo,hi,flush=True)
    with ProcessPoolExecutor(max_workers=int(os.environ.get('BQG_WORKERS','3'))) as pool:
        for f in as_completed([pool.submit(worker,i) for i in range(lo,hi)]):print('DONE',f.result(),'elapsed',time.monotonic()-start,flush=True)
    assemble()
