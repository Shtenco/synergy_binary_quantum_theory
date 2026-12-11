"""V8: exact pairwise repair of all 14 mixed 0/2 square outputs at root 0.
Uses unchanged V58 dyadic E evaluator. All 16 selected uniform families
are protected by exact spin support and grade. No other rows are certified.
"""
import sys,itertools as it,json,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
H=Path(__file__).resolve().parent
p=H/'deps'
if not (p/'verify_v58.py').exists():p=H.parent/'bqg_v7/v4/deps/bqg_hd_v3/deps/bqg_v60'
sys.path.insert(0,str(p));import verify_v58 as C
P=C.P
def edges(a,b,v):
 x,y,z=v^(1<<a),v^(1<<b),v^(1<<a)^(1<<b)
 return tuple(P.edge(i,j) for i,j in [(v,x),(x,z),(z,y),(y,v)])
sq=json.loads((H/'square_scan_results.json').read_text())['best_by_size']['4']['squares']
selected=[(set(edges(*x['axes'],x['base'])),set(x['nodes'])) for x in sq]
active=set.union(*(ns for ed,ns in selected));assert len(active)==14
allQ=[(set(edges(a,b,v)),set((v,v^(1<<a),v^(1<<b),v^(1<<a)^(1<<b)))) for a,b in it.combinations(range(4),2) for v in range(16) if v&((1<<a)|(1<<b))==0]
qByEdges={frozenset(e):ns for e,ns in allQ}
cochain=[((v & ((v^w)-1)).bit_count()%2) for v,w in P.E]
def grade(s):return sum(x*y for x,y in zip(s,cochain))%2
assert all(sum(cochain[i] for i in e)%2==1 for e,ns in allQ)
anchor=(1,)*32;q1=edges(0,1,0);assert grade(anchor)==0
patterns=[p for p in it.product([0,2],repeat=4) if len(set(p))>1]
def target(p):
 t=list(anchor)
 for k,v in zip(q1,p):t[k]=v
 return tuple(t)
targets={p:target(p) for p in patterns}
groups=[((0,)+p,(1,4)) for p in it.product([0,2],repeat=3) if len(set(p))>1]+[((2,0,0,0),(2,4)),((0,2,2,2),(2,4))]
# First six pairs partition twelve outputs; last two assign a nonzero RHS
# only to the missing target and zero to their already included partner.
covered=set();spec=[];allsources=set();totalchecks=0
for i,(p,q) in enumerate(groups):
 a,b=q;ed=edges(a.bit_length()-1,b.bit_length()-1,0);assert len(set(ed)&set(q1))==1
 ix=q1.index(ed[0]);u=list(p);u[ix]=2-u[ix];u=tuple(u);assert u in targets
 want=[p,u] if i<6 else [p];assert not set(want)&covered;covered.update(want)
 t,v=targets[p],targets[u];sources=[];checks=0
 assert {0,a,b,a^b}<=active
 for vals in it.product([0,2],repeat=3):
  s=list(t)
  for k,x in zip(ed,(1,)+vals):s[k]=x
  s=tuple(s);assert grade(s)==0 and max(s)<=2 and all(P.ks(P.local(s,w)) for w in range(16));assert s not in allsources;allsources.add(s);sources.append(s)
  for ee,ns in selected:
   for m in range(0,max(s)+2,2):
    z=tuple(m if k in ee else 1 for k in range(32));assert grade(z)==1
    df=frozenset(k for k,(x,y) in enumerate(zip(s,z)) if (x-y)%2)
    for root in ns:
     checks+=1;assert not (df in qByEdges and root in qByEdges[df] and all(abs(x-y)==(k in df) for k,(x,y) in enumerate(zip(s,z))))
  hits=[]
  for pt,z in targets.items():
   df=frozenset(k for k,(x,y) in enumerate(zip(s,z)) if (x-y)%2);checks+=1
   if df in qByEdges and 0 in qByEdges[df] and all(abs(x-y)==(k in df) for k,(x,y) in enumerate(zip(s,z))):hits.append(pt)
  assert set(hits)=={p,u},(p,q,hits)
 spec.append((p,u,q,want,sources,checks));totalchecks+=checks
assert covered==set(patterns) and len(allsources)==64
out=H/'mixed_layer_certificate.json'
res=json.loads(out.read_text()) if out.exists() else {'scope':__doc__,'group_count':len(spec),'source_sectors':len(allsources),'mixed_output_count':len(patterns),'support_comparisons':totalchecks,'groups':[]}
start=int(sys.argv[1]) if len(sys.argv)>1 else 0;end=int(sys.argv[2]) if len(sys.argv)>2 else len(spec)
for i in range(start,end):
 if any(x['index']==i for x in res['groups']):continue
 p,u,q,want,sources,checks=spec[i];t,v=targets[p],targets[u]
 pair=[];radii=[]
 for s in sources:
  A=C.eball(s,t,*q);B=C.eball(s,v,*q);assert A.c.shape[1]==B.c.shape[1]
  pair.append(C.Ball(np.vstack((A.c,B.c)),max(A.r,B.r)));radii.append([A.r,B.r])
 R=C.Ball(np.column_stack([a.c for a in pair]),max(a.r for a in pair));G=R@R.T;ap=G.to_float();ev=np.linalg.eigvalsh(ap)
 floor=F(math.floor(0.9*ev[0]*100000),100000);assert floor>0
 L=np.linalg.cholesky(ap-float(floor)*np.eye(ap.shape[0]));D=C.Ball(np.array([int(F(float(x))*C.SCALE) for x in L.flat],dtype=object).reshape(L.shape));err=F((G-C.eye(ap.shape[0]).mul(floor)-D@D.T).norminf_units(),C.SCALE);gap=floor-err;assert gap>0
 # Exact bounds for original anchor residuals. Even tiny values are included.
 lower2=F(0);upper2=F(0);rhs=[]
 for w in want:
  A=C.eball(anchor,targets[w],1,2);col=A.c[:,15];lo=sum(F(max(0,int(abs(x))-A.r),C.SCALE)**2 for x in col);hi=sum(F(int(abs(x))+A.r,C.SCALE)**2 for x in col);lower2+=lo;upper2+=hi;rhs.append({'pattern':list(w),'residual_norm_squared_interval':[str(lo),str(hi)]})
 bound=upper2/gap
 # independent exact right inverse defect bound
 Y=C.Ball(np.array([int(F(float(x))*C.SCALE) for x in np.linalg.pinv(R.to_float()).flat],dtype=object).reshape(R.c.shape[::-1]));de=F((C.eye(R.c.shape[0])-R@Y).norminf_units(),C.SCALE);assert de<1
 r={'index':i,'targets':[list(p),list(u)],'assigned_rhs':rhs,'repair_square':list(q),'sources':[list(x) for x in sources],'stack_shape':list(R.c.shape),'rank':R.c.shape[0],'gram_min_lower':str(gap),'gram_min_lower_decimal':float(gap),'numeric_min_singular':math.sqrt(ev[0]),'inverse_defect_upper':str(de),'inverse_defect_decimal':float(de),'relative_cost_upper':str(bound),'relative_cost_upper_decimal':float(bound),'support_checks':checks,'entry_radii':radii}
 res['groups'].append(r);res['groups'].sort(key=lambda r:r['index']);res['certified_groups']=len(res['groups']);res['cost_upper_sum']=str(sum(F(r['relative_cost_upper']) for r in res['groups']));res['cost_upper_sum_decimal']=float(F(res['cost_upper_sum']));out.write_text(json.dumps(res,indent=2)+'\n');print(i,'targets',p,u,'shape',R.c.shape,'gram lower',float(gap),'cost bound',float(bound),'defect',float(de),flush=True)
print('certified groups',res['certified_groups'],'cost bound sum',res['cost_upper_sum_decimal'],flush=True)
