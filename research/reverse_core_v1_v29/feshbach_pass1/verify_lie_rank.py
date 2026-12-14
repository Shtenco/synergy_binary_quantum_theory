"""Modular lower certificate on the rational V18 Lie-word span.
A good-prime nonzero minor proves independence over Q, not full closure.
"""
import argparse,itertools as it,json
from pathlib import Path
from fractions import Fraction
import numpy as np

def main():
 p=argparse.ArgumentParser();p.add_argument('results');p.add_argument('--output',default='LIE_RESULTS.json');a=p.parse_args();r=json.loads(Path(a.results).read_text());out={}
 for key in ['second_order_matrix_sparse','schur_matrix_sparse']:
  for prime in [1009,1013,10007,10009,10037]:
   mats=[]
   try:
    for row in r['blocks'][:5]:
     A=np.zeros((32,32),dtype=np.int64)
     for i,j,v in row[key]:
      f=Fraction(v);A[i,j]=(f.numerator*pow(f.denominator,-1,prime))%prime
     mats.append(A)
   except ValueError:continue
   break
  else:raise AssertionError('no good prime')
  # RREF-incremental certificate, retaining original independent words.
  piv=[];basis=[];words=[];original=[];depth=[];stats={}
  def append(A,word,d):
   v=A.ravel().copy()%prime
   for k,b in zip(piv,basis):
    t=int(v[k])
    if t:v=(v-t*b)%prime
   nz=np.flatnonzero(v)
   if not len(nz):return False
   k=int(nz[0]);v=(v*pow(int(v[k]),-1,prime))%prime
   piv.append(k);basis.append(v);words.append(word);original.append(A);depth.append(d);return True
  for i,A in enumerate(mats):append(A,str(i),1)
  stats['1']=len(words)
  for d in range(2,6):
   old=[(w,A) for w,A,h in zip(words,original,depth) if h==d-1]
   for w,A in old:
    for i,B in enumerate(mats):append((B@A-A@B)%prime,f'[{i},{w}]',d)
   stats[str(d)]=len(words)
   if len(words)>100:break
  assert len(words)>45
  # Independent determinant of the original selected rows/columns by modular elimination.
  A=np.stack([v.ravel()[piv] for v in original]);det=1
  for i in range(len(A)):
   j=i+int(np.flatnonzero(A[i:,i])[0])
   if i!=j:A[[i,j]]=A[[j,i]];det=-det
   x=int(A[i,i]);det=det*x%prime;A[i]=(A[i]*pow(x,-1,prime))%prime
   A[i+1:]=(A[i+1:]-A[i+1:,i,None]*A[i])%prime
  assert det%prime!=0
  out[key]={'good_prime':prime,'lower_rank':len(words),'rank_lower_by_word_depth':stats,'words':words,'pivot_flattened_entries':piv,'minor_determinant_mod_prime':int(det%prime),'scope':'Nonzero modular minor of rational Lie words; lower bound only. For skew-Hermitian generators iF, complexification gives the same span dimension. No claim of full generated Lie algebra or exclusion of a smaller physical subalgebra.'}
  print(key,stats,'det',det,flush=True)
 Path(a.output).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
