"""Recompute E blocks using recovered V01 dyadic and numerical evaluator functions.
Certifies local square rank lower bounds only, not full invariant/all-constraint rank.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import argparse,json,math,time
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.linalg import qr
import e_pilot as ep
import certify_unique as C

def rank_witness(A):
 a=np.vectorize(lambda z:z.mid())(A);r=int(np.linalg.matrix_rank(a,tol=1e-10))
 if not r:return {'numerical_rank':r,'certified_rank_lower':0}
 _,_,p=qr(a,pivoting=True);cols=p[:r];_,_,p2=qr(a[:,cols].T,pivoting=True);rows=p2[:r];b=A[np.ix_(rows,cols)];inv=np.linalg.inv(a[np.ix_(rows,cols)]);Y=C.obj([[C.I(Fraction(float(x))) for x in row] for row in inv]);D=C.eye(r)-Y@b;defect=max(sum(z.ab() for z in row) for row in D);ynorm=max(sum(z.ab() for z in row) for row in Y);assert defect<C.SCALE
 return dict(numerical_rank=r,certified_rank_lower=r,rows=rows.tolist(),columns=cols.tolist(),defect=str(Fraction(defect,C.SCALE)),defect_decimal=defect/C.SCALE,inf_lower=str(Fraction(C.SCALE-defect,ynorm)),inf_lower_decimal=(C.SCALE-defect)/ynorm)

def main():
 p=argparse.ArgumentParser();p.add_argument('requests',type=Path,nargs='+');p.add_argument('--out',type=Path,default=Path('E_REPLAY.json'));p.add_argument('--limit',type=int,default=0);a=p.parse_args();report=[];start=time.monotonic()
 for f in a.requests:
  d=json.loads(f.read_text());t=ep.parse(d['target']);blocks={};rows=[];seen=set()
  for c in d['source_classes']:
   for item in c['root0_requests']:
    for w in item['word_requests']:
     if w['kind']!='E':continue
     s=ep.parse(item['source']);q=tuple(w['root_squares'][0]);assert ep.q_for(s,t)==q
     if (s,q) in seen:continue
     seen.add((s,q));B=C.block(s,t,q);mid=np.vectorize(lambda z:z.mid())(B);num,ns=ep.block(s,t,q);err=float(np.linalg.norm(mid-num.imag));assert err<1e-9,(item['source'],q,err)
     rec=dict(source=item['source'],source_orbit_id=c['source_orbit_id'],square=q,active_nodes=ns,shape=B.shape,spectator=math.prod(ep.dims(s)[v] for v in ep.V if v not in ns),max_width=max(z.h-z.l for z in B.flat)/C.SCALE,numeric_regression=err,strict_nonzero_entries=sum(z.l>0 or z.h<0 for z in B.flat),**rank_witness(B));rows.append(rec);blocks.setdefault(q,[]).append(B)
     if len(rows)%8==0:print('orbit',d['orbit'],'blocks',len(rows),'elapsed',round(time.monotonic()-start,2),flush=True)
     if a.limit and len(rows)>=a.limit:break
    if a.limit and len(rows)>=a.limit:break
   if a.limit and len(rows)>=a.limit:break
  local=[]
  for q,bb in sorted(blocks.items()):
   A=np.hstack(bb);local.append(dict(square=q,shape=A.shape,blocks=len(bb),**rank_witness(A)))
  report.append(dict(orbit=d['orbit'],target=d['target'],blocks=len(rows),rows=rows,local_square_concatenations=local));a.out.write_text(json.dumps(dict(scope=__doc__,bits=C.BITS,orbits=report),indent=2)+'\n');print('DONE',d['orbit'],len(rows),[(r['square'],r['shape'],r['certified_rank_lower']) for r in local],flush=True)
if __name__=='__main__':main()
