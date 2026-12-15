"""General exact support theorem: every one-half extension of parallel-plane
carrier is ineffective in the full all-root common kernel, conditional on
fixed support and signed translation covariance and certified remote E map.
"""
import json,itertools as it
from pathlib import Path
import frontier as F
import all_root_support as A
import remote_exclusion as R
from parallel_E import planes,transverse
H=Path(__file__).parent

def roots_for(s):
 if not R.half(s) or R.product(s):return []
 good=[]
 for v in range(8,16):
  es,_=A.ops(v);hit={k for o in es.values() for k,_ in o}&R.near
  # Every possible E/B near-edge modification belongs to this one near star.
  assert hit=={F.edge(v^8,w^8) for w in (v^1,v^2,v^4)}
  # In a product preimage, every transverse edge must be 1, and each plane
  # must have a single uniform value on every unmodified edge.
  blocked=any(s[k]!=1 for k in R.near_tr-hit) or any(len({s[k] for k in p if k not in hit})>1 for p in planes[:2])
  if blocked:good.append(v)
 return good

def main():
 remote=json.loads((H/'remote_exclusion_results.json').read_text());assert remote['left_inverse_defect']<1
 j=json.loads((H/'parallel_B_results.json').read_text());s,t=tuple(j['s']),tuple(j['t']);es=set(F.outputs(t,F.EOP.values()));bs=set(F.outputs(t,F.BOP));e={z for z in es if R.half(z)};b={z for z in bs if R.half(z)};assert {z for z in e|b if R.product(z)}=={s};rows=[]
 for z in sorted((e|b)-{s}):
  good=roots_for(z);assert good;rows.append(dict(sector=F.key(z),operator='E' if z in e else 'B',remote_root=good[0],valid_roots=good))
 # Universal proof: if a near transverse edge differs from 1, choose a remote
 # root whose near star misses it. Otherwise nonproduct implies a nonuniform
 # near horizontal plane. Choose root above the other plane, so that none
 # of the four nonuniform plane's edges is touched. Thus all nonproduct
 # near-half sources have a root with no P preimage, without a spin cutoff.
 pattern_checks=0
 for k in R.near_tr:
  assert any(k not in {F.edge(v^8,w^8) for w in (v^1,v^2,v^4)} for v in range(8,16));pattern_checks+=1
 for p in planes[:2]:
  assert any(not set(p)&{F.edge(v^8,w^8) for w in (v^1,v^2,v^4)} for v in range(8,16));pattern_checks+=1
 res=dict(scope=__doc__,near_E_preimages=len(e),near_B_preimages=len(b),excluded_E=len(e),excluded_B=len(b)-1,excluded_total=len(rows),remaining_E_outside_half=len(es-e),remaining_B_outside_half=len(bs-b),root_pattern_checks=pattern_checks,remote_defect=remote['left_inverse_defect'],rows=rows,exact_theorem='Let P consist of arbitrary four parallel uniform square spins, transverse spins fixed to doubled label 1; let A consist of all Gauss-admissible assignments with arbitrary labels in the near half (bit 8=0), all other 20 labels 1. On the carrier P union A, any common kernel state has zero amplitudes on A minus P. This follows from the unique remote E preimage and no B preimage at a root chosen by the nonuniformity of the near assignment. Holds for unbounded spin labels and both parity grades. It is not a no-go for unrestricted carriers; numerical B rank on P is a separate result.')
 (H/'halfspace_theorem_results.json').write_text(json.dumps(res,indent=2)+'\n');print({k:v for k,v in res.items() if k!='rows'},flush=True)
if __name__=='__main__':main()
