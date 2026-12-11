"""Numerical local-rank audit of exact unique-preimage E rows at n=4.
Does not certify rank intervals or rule out general BQG states.
"""
import json,itertools as it,math,time
from pathlib import Path
import numpy as np
import scan_high_layers as sc
H=Path(__file__).resolve().parent;P=sc.P;r=sc.r
src=json.loads((H/'support_leakage_results.json').read_text())['rows'][0];assert src['n']==4
rows=[];start=time.time()
for item in src['witnesses']:
 s=tuple(item['source']);best=None;tested=0
 groups={q:[tuple(w['target']) for w in item['rows'] if tuple(w['q'])==q] for q in set(tuple(w['q']) for w in item['rows'])}
 for q,ts in sorted(groups.items(),key=lambda z:-len(z[1])):
  ns=(0,q[0],q[1],q[0]^q[1]);di=math.prod(len(P.ks(P.local(s,v))) for v in ns);stack=[];chosen=[]
  ts.sort(key=lambda t:-math.prod(len(P.ks(P.local(t,v))) for v in ns))
  for t in ts:
   A=r.block(s,t,*q);assert A.shape[1]==di;stack.append(A);chosen.append(list(t));tested+=1
   sv=np.linalg.svd(np.vstack(stack),compute_uv=False);rank=int(sum(sv>max(1e-10,sv[0]*1e-10)))
   if rank==di:
    best={'q':list(q),'target_rows':chosen,'stack_shape':[sum(x.shape[0] for x in stack),di],'rank':rank,'sigma_min':float(sv[-1]),'sigma_max':float(sv[0])};break
  if best:break
 rows.append({'source':list(s),'tested_blocks':tested,'full_column_rank_witness':best})
 print(len(rows), 'rank',best['rank'] if best else 'none','min',best['sigma_min'] if best else None,'tested',tested,'elapsed',time.time()-start,flush=True)
 (H/'leakage_rank_results.json').write_text(json.dumps({'scope':__doc__,'n':4,'tested_sources':len(rows),'full_column_rank_sources':sum(x['full_column_rank_witness'] is not None for x in rows),'rows':rows},indent=2)+'\n')
print('done',flush=True)
