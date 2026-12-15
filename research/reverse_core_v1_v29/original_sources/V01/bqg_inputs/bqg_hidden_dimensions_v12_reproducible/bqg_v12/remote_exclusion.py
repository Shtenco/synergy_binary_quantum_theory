"""Remote-square exclusion for a whole infinite one-half extension.
Exact support argument; strict local E inverse certificate. Signed translation
covariance and the fixed square-spur support rules are required.
"""
import itertools as it,math,json
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
import frontier as F
import all_root_support as A
import e_pilot as E
import certify_unique as C
from parallel_E import sector,planes,transverse
H=Path(__file__).parent
near={k for k,(v,w) in enumerate(F.ED) if not (v&8 or w&8)}
frozen=set(range(32))-near
# Axis-4 edges in the near cube; axis-8 edges necessarily cross the halves.
near_tr={k for k in near if F.ED[k][0]^F.ED[k][1]==4}
assert len(near)==12 and len(frozen)==20 and len(near_tr)==4

def product(z):return all(z[k]==1 for k in transverse) and all(len({z[k] for k in p})==1 for p in planes)

def half(z):return all(z[k]==1 for k in frozen)

def incident_pair_ops(v):
 es,bs=A.ops(v);return es,bs

def prove_structural(v):
 # Remote q raises the four edges from 1 to 2, all other frozen edges stay 1.
 es,bs=A.ops(v);q=(1,2);delta={k:1 for k,_ in es[q]};assert set(delta)<=frozen
 def matches(o):
  d=dict(o);return all(delta.get(k,0) in d.get(k,(0,)) for k in frozen)
 ee=[p for p,o in es.items() if matches(o)];bb=[o for o in bs if matches(o)];assert ee==[q] and not bb
 # The product carrier freezes every transverse edge. At this root, at most one
 # near transverse edge can be reached by any incident square or square pair.
 hit=set(k for o in es.values() for k,_ in o)&near_tr
 assert len(hit)==1 and hit=={F.edge(v^8,v^8^4)}
 return dict(root=v,remote_q=q,unique_E_square=ee[0],B_pairs=0,near_transverse_reachable=list(hit))

def main():
 root_tests=[prove_structural(v) for v in range(8,16)]
 s=(1,)*32;t=list(s)
 for k in F.Q:t[k]=2
 t=tuple(t);AA=C.block(s,t,(1,2));mid=np.vectorize(lambda x:x.mid())(AA);Y=C.obj([[C.I(Fr(float(z))) for z in r] for r in np.linalg.inv(mid)]);D=C.eye(AA.shape[1])-Y@AA;err=max(sum(x.ab() for x in r) for r in D);yn=max(sum(x.ab() for x in r) for r in Y);assert err<C.SCALE;num,_=E.block(s,t,(1,2));assert np.linalg.norm(mid-num.imag)<1e-9
 data=json.loads((H/'repair_B_leakage_results.json').read_text());sources=[F.parse(x['sector']) for x in data['rows']];out=[]
 for z in sources:
  assert half(z) and not product(z);changed={k for k in near_tr if z[k]!=1};assert len(changed)==2
  v=8;es,bs=A.ops(v);tar=list(z)
  for k,_ in es[(1,2)]:tar[k]=2
  tar=tuple(tar);assert F.dim(tar)
  # Independent enumeration of the full reverse support for each of 16 rows.
  ep=set(F.outputs(tar,es.values()));bp=set(F.outputs(tar,bs));assert {w for w in ep if half(w) or product(w)}=={z};assert not {w for w in bp if half(w) or product(w)}
  out.append(dict(sector=F.key(z),root=v,remote_target=F.key(tar),E_reverse=len(ep),B_reverse=len(bp),infinite_carrier_E=1,infinite_carrier_B=0,nonunit_near_transverse=len(changed)))
  print(out[-1],flush=True)
 # Check all nonempty sets of changed near transverse edges have at least one
 # remote root whose incident squares cannot reach at least one changed edge.
 cases=0
 for r in range(1,len(near_tr)+1):
  for subset in it.combinations(near_tr,r):
   assert any(set(subset)-set(x['near_transverse_reachable']) for x in root_tests);cases+=1
 res=dict(scope=__doc__,near_edges=len(near),frozen_edges=len(frozen),near_transverse_edges=sorted(near_tr),remote_roots=root_tests,nonempty_patterns=cases,excluded_repair_sectors=len(out),rows=out,local_shape=AA.shape,left_inverse_defect=float(Fr(err,C.SCALE)),defect_exact=str(Fr(err,C.SCALE)),lower=float(Fr(C.SCALE-err,yn)),lower_exact=str(Fr(C.SCALE-err,yn)),theorem='For any admissible source in the arbitrary near-half carrier with all other labels frozen at 1 and at least one nonunit near axis-4 edge, a remote root has a unique E preimage in the union of that carrier and the full four-parallel-plane product carrier, with no B preimage. Thus its amplitude is zero in the common kernel, conditional on the signed translation covariance and fixed support. No global no-go claimed.')
 (H/'remote_exclusion_results.json').write_text(json.dumps(res,indent=2)+'\n');np.savez_compressed(H/'remote_exclusion_block.npz',A=num);print({k:v for k,v in res.items() if k not in ('rows','remote_roots')},flush=True)
if __name__=='__main__':main()
