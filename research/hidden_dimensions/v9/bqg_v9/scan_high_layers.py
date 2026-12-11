"""Numerical higher mixed-layer repair scan. Original V4 evaluator, unchanged H_E."""
import os,sys,itertools as it,json,math,time
from pathlib import Path
import numpy as np
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent/'bqg_v7'/'v4'));import reduced_ray as r
P=r.P
anchor=(1,)*32;q1=tuple(r.edges)
patterns=[p for p in it.product([0,2],repeat=4) if len(set(p))>1]
groups=[((0,)+p,(1,4)) for p in it.product([0,2],repeat=3) if len(set(p))>1]+[((2,0,0,0),(2,4)),((0,2,2,2),(2,4))]
def edges(q):
 a,b=q;return tuple(P.edge(i,j) for i,j in [(0,a),(a,a^b),(a^b,b),(b,0)])
def target(n,p):
 t=list(anchor)
 for k,v in zip(q1,p):t[k]=2*n-2+v
 return tuple(t)
def pair(n,i):
 p,q=groups[i];ed=edges(q);ix=q1.index(ed[0]);u=list(p);u[ix]=2-u[ix];u=tuple(u)
 t,v=target(n,p),target(n,u);blocks=[];src=[]
 for vals in it.product([0,2],repeat=3):
  s=list(t)
  for k,x in zip(ed,(2*n-1,)+vals):s[k]=x
  s=tuple(s)
  if not all(P.ks(P.local(s,w)) for w in range(16)):continue
  A=r.block(s,t,*q);B=r.block(s,v,*q);assert A.shape[1]==B.shape[1];blocks.append(np.vstack((A,B)));src.append(s)
 R=np.column_stack(blocks);sv=np.linalg.svd(R,compute_uv=False);rank=int(sum(sv>1e-9*sv[0]));gap=sv[-1]**2 if rank==R.shape[0] else 0
 ds=[]
 for pat in ([p,u] if i<6 else [p]):
  A=r.block(r.spin(2*n-1),target(n,pat),*r.Q);ds.append(float(np.linalg.norm(A[:,15])**2))
 return dict(i=i,n=n,patterns=[p,u],shape=list(R.shape),sources=len(src),rank=rank,smin=float(sv[-1]),smax=float(sv[0]),gap=float(gap),gap_over_n=float(gap/n),rhs_sq=sum(ds),rhs_sq_over_n=sum(ds)/n,cost_upper=sum(ds)/gap if gap>0 else None)
if __name__=='__main__':
 out=H/'high_layer_scan.json';res=json.loads(out.read_text()) if out.exists() else {'scope':__doc__,'rows':[]};start=time.time()
 for n in [int(x) for x in sys.argv[1:]] or [1,2,3,4,6,8,12]:
  if any(x['n']==n for x in res['rows']):continue
  rows=[]
  for i in range(8):
   z=pair(n,i);rows.append(z);print(json.dumps(z),flush=True)
  res['rows'].append(dict(n=n,groups=rows,all_full_row_rank=all(x['rank']==x['shape'][0] for x in rows),min_gap_over_n=min(x['gap_over_n'] for x in rows),sum_cost_upper=sum(x['cost_upper'] for x in rows) if all(x['cost_upper'] is not None for x in rows) else None));out.write_text(json.dumps(res,indent=2)+'\n');r.clear();print('LAYER',n,'elapsed',time.time()-start,flush=True)
