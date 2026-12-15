#!/usr/bin/env python3
"""Original E and KKV maps combined on common sampled output coordinates.
Conditional on signed Q4 covariance and original interval arithmetic contract.
Full direct group sum for each selected input column; no added physical terms.
"""
import os,sys,json,math,time,argparse
from pathlib import Path
from fractions import Fraction as F
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
HERE=Path(__file__).resolve().parent
REPLAY=HERE.parent/'bqg_v1_v29_replay';OMEGA=HERE.parent/'bqg_omega_x'
if not REPLAY.is_dir():REPLAY=HERE.parent/'amplitude_replay'
if not OMEGA.is_dir():OMEGA=HERE.parent/'feshbach_pass10'
sys.path.insert(0,str(REPLAY));sys.path.insert(0,str(OMEGA))
import project_kkv82 as P
import certify_unique as C
import e_pilot as ep
K=P.K
import numpy as np
G=list(P.group());T=(1,)*32

def dims(s):return tuple(len(C.basis(0,P.loc(s,v))) for v in range(16))
def digits(indices,ds):return np.stack(np.unravel_index(indices,ds),axis=1)
def flatten(coords,ds):return np.ravel_multi_index(coords.T,ds)
def loadrows():
    rows=[]
    for i in range(3):
        with np.load(REPLAY/f'projected_768_batch{i}.npz',allow_pickle=False) as z:rows.extend(z['rows'])
    return np.array(rows)
def project(cid,ncols,batch):
    start=time.monotonic();j=json.loads((OMEGA/'ORBIT82_AMPLITUDE_REQUESTS.json').read_text());c=next(c for c in j['source_classes'] if c['source_orbit_id']==cid)
    s=tuple(map(int,c['global_representative']));ds=dims(s);d=math.prod(ds);req={tuple(map(int,x['source'])):x for x in c['root0_requests']}
    assert all(len(x['word_requests'])==1 and x['word_requests'][0]['kind']=='E' for x in req.values())
    support={x for op in P.E+P.K_WORDS for x in P.outputs(T,op)};images={P.image(s,inv) for _,g,sg,inv in G};assert images&support==set(req)
    stab=[g for _,g,sg,inv in G if P.image(s,inv)==s];assert sum(P.trace(s,g) for g in stab)==len(stab)*c['invariant_input_dim']
    rows=loadrows();rcoords=digits(rows,(2,)*16);rng=np.random.default_rng(20261215+cid);cols=np.sort(rng.choice(d,min(ncols,d),replace=False));ccoords=digits(cols,ds)
    terms=[(g,inv) for _,g,sg,inv in G if P.image(s,inv) in req];assert len(terms)==len(req)*len(stab)
    BATCH=16;chunks=(len(terms)+BATCH-1)//BATCH
    if batch<0:
        A=K.zeros(len(rows),len(cols));orth=0;reg=0;count=0
        for i in range(chunks):
            with np.load(HERE/f'E{cid}_{ncols}_batch{i}.npz',allow_pickle=False) as z:
                assert np.array_equal(z['rows'],rows) and np.array_equal(z['cols'],cols)
                A=A+K.B(z['center'],z['radius']);orth+=int(z['orth']);reg=max(reg,float(z['reg']));count+=int(z['count'])
        assert count==len(terms);A=A.mul(F(1,384));np.savez_compressed(HERE/f'E{cid}_{ncols}.npz',center=A.c,radius=A.r,rows=rows,cols=cols)
        meta=dict(source_orbit=cid,representative=c['global_representative'],input_dimension=d,invariant_input_dimension=c['invariant_input_dim'],root0_preimages=len(req),source_stabilizer=len(stab),group_terms=count,orthogonality_checks=orth,shape=A.c.shape,max_radius=float(A.r.max()),max_numeric_regression=reg,selected_neighbors=c['selected_neighbors'],other_residual_neighbors=c['other_residual_neighbors'])
        (HERE/f'E{cid}_{ncols}.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta,flush=True);return
    assert 0<=batch<chunks
    blocks={};reg=0;R=K.zeros(len(rows),len(cols));count=0;orth=0
    for g,inv in terms[batch*BATCH:(batch+1)*BATCH]:
        x=P.image(s,inv)
        if x not in blocks:
            q=tuple(req[x]['word_requests'][0]['root_squares'][0]);assert ep.q_for(x,T)==q
            B=C.block(x,T,q);num,act=ep.block(x,T,q);err=float(np.linalg.norm(np.vectorize(lambda z:z.mid())(B)-num.imag));assert err<1e-9;reg=max(reg,err);blocks[x]=(K.fromI(B),act)
        U,active=blocks[x];ms=P.maps(s,g);oldactive=tuple(g.index(v) for v in active)
        for m in ms:
            check=m.T@m-K.eye(m.c.shape[1]);assert np.all(abs(check.c)<=check.r);orth+=1
        U=U@K.kron([ms[v] for v in oldactive]);ri=flatten(rcoords[:,active],(2,)*len(active));ci=flatten(ccoords[:,oldactive],tuple(ds[v] for v in oldactive))
        Z=K.B(U.c[ri[:,None],ci[None,:]],U.r[ri[:,None],ci[None,:]])
        for v in range(16):
            if v in oldactive:continue
            m=ms[v];rr=rcoords[:,g[v]];cc=ccoords[:,v];Z=Z.mul(K.B(m.c[rr[:,None],cc[None,:]],m.r[rr[:,None],cc[None,:]]))
        R=R+Z.mul(P.phase(s,g));count+=1
    np.savez_compressed(HERE/f'E{cid}_{ncols}_batch{batch}.npz',center=R.c,radius=R.r,rows=rows,cols=cols,orth=orth,reg=reg,count=count)
    print('source',cid,'batch',batch,'of',chunks,'terms',count,'seconds',time.monotonic()-start,flush=True)

def combine(paths):
    cs=[];rs=[];rows=loadrows()
    for i in range(3):
        with np.load(REPLAY/f'projected_768_batch{i}.npz',allow_pickle=False) as z:cs.append(z['center']);rs.append(z['radius'])
    with np.load(REPLAY/'KKV82_INVARIANT_MINOR.npz',allow_pickle=False) as z:kcols=z['source_columns']
    center=[np.vstack(cs)[:,kcols]];radius=[np.vstack(rs)[:,kcols]];labels=[(669,int(c)) for c in kcols];sources=[669]
    for path in paths:
        with np.load(path,allow_pickle=False) as z:
            assert np.array_equal(rows,z['rows']);center.append(z['center']);radius.append(z['radius']);cid=int(path.stem.split('_')[0][1:]);sources.append(cid);labels.extend((cid,int(c)) for c in z['cols'])
    A=K.B(np.hstack(center),np.hstack(radius));print('combined',A.c.shape,'radius',float(A.r.max()),flush=True)
    cert,B,Y,D=P.rankcert(A);np.savez_compressed(HERE/'JOINT82_MINOR.npz',center=B.c,radius=B.r,preconditioner=Y.c,defect_center=D.c,defect_radius=D.r,output_rows=rows[np.array(cert['rows'])],source_columns=np.array([labels[i] for i in cert['columns']]))
    report=dict(scope=__doc__,sources=sources,prior_rank=528,target_dimension=2864,sampled_rows=len(rows),combined_shape=A.c.shape,certified_rank=cert['rank_lower'],strict_rank_gain=cert['rank_lower']-528,selected_columns_by_source={str(c):sum(labels[i][0]==c for i in cert['columns']) for c in sources},certificate=cert,full_orbit_rank_proved=cert['rank_lower']==2864,joint_compensation_proved=False,full_kernel_proved=False,physical_HDA_proved=False)
    (HERE/'JOINT82_REPORT.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items() if k!='certificate'},flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=int);p.add_argument('--cols',type=int,default=128);p.add_argument('--batch',type=int,default=-1);p.add_argument('--combine',nargs='+',type=Path);a=p.parse_args();project(a.source,a.cols,a.batch) if a.source is not None else combine(a.combine)
