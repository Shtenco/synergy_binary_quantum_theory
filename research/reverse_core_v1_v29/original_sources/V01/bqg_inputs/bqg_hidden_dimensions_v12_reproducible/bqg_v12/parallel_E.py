"""Cross-plane E witness for four independent parallel square spin families.
Exact support uniqueness for a fixed common parity grade; numerical scans and
112-bit certificates for the all-half anchor, not arbitrary spin layers.
"""
import itertools as it, json, math, time
from pathlib import Path
from fractions import Fraction as Fr
import numpy as np
import frontier as F
import e_pilot as E
import certify_unique as C
H=Path(__file__).parent
planes=[tuple(F.edge(v^x,v^y) for x,y in [(0,1),(1,3),(3,2),(2,0)]) for v in (0,4,8,12)]
transverse=set(range(32))-set(it.chain.from_iterable(planes))
assert len(transverse)==16

def sector(labels):
 s=[1]*32
 for m,p in zip(labels,planes):
  for k in p:s[k]=m
 return tuple(s)
def target(s,q,signs):
 t=list(s)
 for k,d in zip(F.QS[q],signs):t[k]+=d
 return tuple(t)
def unique_E(s,t,q):
 # Only one root-incident square contains both altered transverse edges.
 changed={k for k in transverse if t[k]!=1};assert len(changed)==2
 qs=[p for p,e in F.QS.items() if changed<=set(e) and set(e)&transverse==changed];assert qs==[q],qs
 # Each plane contains at least three unchanged edges, hence unique labels.
 recovered=[]
 for p in planes:
  m={t[k] for k in p if k not in F.QS[q]};assert len(m)==1;recovered.append(m.pop())
 assert sector(recovered)==s and F.grade(s)!=F.grade(t)
 return recovered

def numeric(m,n):
 s=sector((m,n,1,1));q=(1,4);rows=[];blocks=[]
 for signs in it.product((1,-1),repeat=4):
  t=target(s,q,signs)
  if min(t)<0 or not F.dim(t):continue
  unique_E(s,t,q);A,_=E.block(s,t,q);sv=np.linalg.svd(A,compute_uv=False);rank=int(sum(sv>1e-10));rows.append(dict(signs=signs,shape=A.shape,rank=rank,smin=float(sv[-1]),smax=float(sv[0])));blocks.append(A)
  if rank==A.shape[1]:break
 Z=np.vstack(blocks);sv=np.linalg.svd(Z,compute_uv=False);return dict(m=m,n=n,rows=rows,stack_shape=Z.shape,rank=int(sum(sv>1e-10)),smin=float(sv[-1]),smax=float(sv[0])),Z

def certify(m,n,rows):
 s=sector((m,n,1,1));q=(1,4);blocks=[C.block(s,target(s,q,r['signs']),q) for r in rows];A=np.vstack(blocks);M=np.vectorize(lambda x:x.mid())(A);Y=C.obj([[C.I(Fr(float(z))) for z in row] for row in np.linalg.pinv(M)]);D=C.eye(A.shape[1])-Y@A;err=max(sum(x.ab() for x in row) for row in D);yn=max(sum(x.ab() for x in row) for row in Y);return dict(m=m,n=n,shape=A.shape,defect=float(Fr(err,C.SCALE)),defect_exact=str(Fr(err,C.SCALE)),certified=err<C.SCALE,lower=float(Fr(C.SCALE-err,yn)),lower_exact=str(Fr(C.SCALE-err,yn)))

def main():
 start=time.monotonic();rows=[];certs=[];arrays={}
 for m,n in [(1,1),(1,2),(2,1),(2,2),(1,3),(3,1),(3,3),(1,5),(5,1),(3,5),(5,3),(5,5),(1,7),(7,1),(7,7),(3,7),(7,3),(1,11),(11,1),(11,11)]:
  r,A=numeric(m,n);rows.append(r);arrays[f'A{m}_{n}']=A;print(m,n,r['stack_shape'],r['rank'],r['smin'],len(r['rows']),flush=True)
  if m<=3 and n<=3 and r['rank']==A.shape[1]:
   c=certify(m,n,r['rows']);certs.append(c);print('cert',c,flush=True)
  (H/'parallel_E_results.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,certificates=certs,seconds=time.monotonic()-start),indent=2)+'\n');np.savez_compressed(H/'parallel_E_blocks.npz',**arrays)
if __name__=='__main__':main()
