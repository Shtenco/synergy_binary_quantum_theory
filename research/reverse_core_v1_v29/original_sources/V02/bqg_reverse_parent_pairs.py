"""Exact overlap of rank-two K5 parent constraints on intersecting Q4 stars."""
import json,itertools as it
from pathlib import Path
import sympy as s
import numpy as np
R=Path(__file__).parent;j=json.loads((R/'bqg_reverse_core_results.json').read_text());Z=list(map(s.sympify,j['exact_tensor']));V=s.Matrix(2,16,Z).T*6/s.sqrt(7)
# real recoupling basis, identical at each vertex; sqrt(7) cancels in Gram.
V=(V*s.sqrt(7)).applyfunc(s.simplify)
stars=[tuple(sorted(v^(1<<d) for d in range(4))) for v in range(16)]
cache={};records=[]
for a,b in it.combinations(range(16),2):
 A,B=stars[a],stars[b];common=set(A)&set(B)
 if not common:continue
 assert len(common)==2
 un=sorted(set(A)|set(B));p=tuple(un.index(v) for v in A);q=tuple(un.index(v) for v in B)
 if (p,q) not in cache:
  def emb(ix):
   rem=[i for i in range(6) if i not in ix];z=s.zeros(64,8)
   for k,bits in enumerate(it.product(range(2),repeat=6)):
    v=sum(bits[i]<<(3-h) for h,i in enumerate(ix));r=sum(bits[i]<<(1-h) for h,i in enumerate(rem))
    for root in range(2):z[k,4*root+r]=V[v,root]
   return z
  E,F=emb(p),emb(q);assert E.T*E==7*s.eye(8) and F.T*F==7*s.eye(8)
  M=(E.T*F/7).applyfunc(s.simplify);G=(M.T*M).applyfunc(s.simplify);D=s.eye(8)-G
  rank=D.rank();ev=np.linalg.eigvalsh(np.array(G.evalf(),dtype=float));ub=s.Rational(int(np.ceil(ev[-1]*1000)),1000)
  if rank==8:
   while not all(s.simplify((ub*s.eye(8)-G)[:k,:k].det()).is_positive for k in range(1,9)):ub+=s.Rational(1,1000)
   assert ub<1
  cache[(p,q)]=dict(intersection_dimension=8-rank,largest_squared_overlap=float(ev[-1]),strict_squared_upper=str(ub) if rank==8 else None)
 rec=dict(centers=[a,b],port_pattern=[list(p),list(q)],**cache[(p,q)]);records.append(rec)
 print(a,b,rec['intersection_dimension'],rec['largest_squared_overlap'],flush=True)
print('distinct patterns',len(cache),'pair count',len(records),'ranks',sorted(set(x['intersection_dimension'] for x in records)))
(R/'bqg_reverse_parent_pairs_results.json').write_text(json.dumps(dict(scope='Fixed real local basis, sorted K5 output port assignment on overlapping Q4 open stars. Induced parent constraints, not original E-KKV.',pairs=records),indent=2)+'\n')
