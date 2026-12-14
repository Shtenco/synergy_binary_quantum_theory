#!/usr/bin/env python3
"""Combine every private Euclidean source for the 192 selected Q4 rows.
Independent integer Gram positivity check on a 7-vertex output tensor.
Scope: same exact original word and covariance premises as verify_private_repair.
"""
import argparse,collections as co,itertools as it,json,math,hashlib,sys,time
from fractions import Fraction as F
from pathlib import Path
import numpy as np

def verify(src,out):
 sys.path.insert(0,str(src))
 import frontier as G
 import certify_unique as C
 import e_pilot as ep
 AX=(1,2,4,8); V=tuple(range(16));S=(1,)*32
 T=tuple(x+int(i in G.QS[(1,2)])+int(i in G.QS[(1,4)]) for i,x in enumerate(S))
 transforms={}
 for t,p in it.product(V,it.permutations(AX)):
  g=tuple(t^sum(p[i] for i,a in enumerate(AX) if v&a) for v in V)
  idx=tuple(G.edge(g[v],g[w]) for v,w in G.ED);inv=tuple(idx.index(i) for i in range(32))
  transforms.setdefault((g[0],tuple(T[i] for i in inv)),inv)
 E={s:q for q in G.QS for s in G.outputs(T,[G.EOP[q]])};assert len(E)==96 and len(transforms)==192
 count=co.Counter(tuple(s[i] for i in inv) for inv in transforms.values() for s in E)
 priv=[s for s in sorted(E) if count[s]==1];assert len(priv)==43 and all(max(s)==3 for s in priv)
 groups=co.defaultdict(list);results=[];start=time.monotonic()
 for s in priv:
  q=E[s];a=C.block(s,T,q);ref,_=ep.block(s,T,q);ctr=np.array([[x.mid() for x in row] for row in a]);err=float(np.max(abs(ctr-ref.imag)));assert err<1e-8
  ns=(0,*q,q[0]^q[1]);assert a.shape[0]==16 and all(ep.local(s,v)==ep.local(T,v) for v in V if v not in ns)
  groups[q].append(a);results.append({'source':G.key(s),'square':list(q),'shape':list(a.shape),'lo':[[str(x.l) for x in rr] for rr in a],'hi':[[str(x.h) for x in rr] for rr in a]})
  print('private',len(results),q,a.shape,round(time.monotonic()-start,2),flush=True)
 union=tuple(sorted({v for q in groups for v in (0,*q,q[0]^q[1])}));assert len(union)==7
 size=2**len(union);M=C.zeros(size,size);local_records=[]
 for q,blocks in groups.items():
  A=np.hstack(blocks);local=A@A.T;ns=tuple(sorted((0,*q,q[0]^q[1])));rest=tuple(v for v in union if v not in ns);order=ns+rest;p=[order.index(v) for v in union];n=len(order)
  L=np.kron(local,C.eye(2**len(rest))).reshape((2,)*(2*n)).transpose(p+[n+i for i in p]).reshape(size,size)
  M=M+L
  local_records.append({'square':list(q),'source_count':len(blocks),'local_shape':list(A.shape),'Gram_lo':[[str(x.l) for x in rr] for rr in local],'Gram_hi':[[str(x.h) for x in rr] for rr in local]})
 # Choose dyadic center for interval Gram. Exact rational row sum bound on error.
 den=2**40; scale=C.SCALE;N=np.empty((size,size),dtype=object);err=0
 for i in range(size):
  for j in range(size):N[i,j]=((M[i,j].l+M[i,j].h)*den+scale)//(2*scale)
 assert all(N[i,j]==N[j,i] for i in range(size) for j in range(size))
 err=max(sum(max(abs(F(int(N[i,j]),den)-F(M[i,j].l,scale)),abs(F(int(N[i,j]),den)-F(M[i,j].h,scale))) for j in range(size)) for i in range(size))
 # Numerical eigenvalues choose a conservative rational trial only. The
 # integer Sylvester certificate below, not eigvalsh, proves positivity.
 eig=np.linalg.eigvalsh(np.asarray(N,dtype=float)/den);print('7-vertex eig min',eig[0],'max',eig[-1],'err',float(err),flush=True)
 # Require a fixed outward-rounded rational lower target, with 1e-5 reserve.
 sig=F(math.floor((eig[0]-1e-5)*10000),10000);assert sig>F(2,100)
 shift=sig+err;J=shift.denominator;h=shift.numerator
 a=[[int(N[i,j])*J-(h*den if i==j else 0) for j in range(size)] for i in range(size)];prev=1;piv=[]
 for k in range(size):
  x=a[k][k];assert x>0,(k,x);piv.append(x)
  for i in range(k+1,size):
   for j in range(k+1,size):
    q,r=divmod(x*a[i][j]-a[i][k]*a[k][j],prev);assert r==0;a[i][j]=q
  for i in range(k+1,size):a[i][k]=0
  prev=x
 print('all',len(piv),'positive integer leading minors',flush=True)
 beta=F(813,1000);glo=sig/3**17;C2=192*beta**2/81;K=C2/glo
 used={tuple(s[i] for i in inv) for inv in transforms.values() for s in priv};assert len(used)==8256 and all(count[s]==1 for s in used)
 res={'scope':__doc__,'target':G.key(T),'private_count':43,'root_target_rows':192,'source_sector_count':len(used),'source_dimension':sum(map(G.dim,used)),'output_dimension':192*65536,'active_union':list(union),'reduced_output_dim':size,'spectator_dim':2**(16-len(union)),'private_blocks':results,'local_Grams':local_records,'interval_bits':C.BITS,'center_denominator':den,'center_sparse':[[i,j,int(N[i,j])] for i in range(size) for j in range(size) if N[i,j]],'row_sum_error_upper':str(err),'integer_Gram_shift':str(shift),'positive_integer_leading_minors':len(piv),'last_minor_sha256':hashlib.sha256(str(piv[-1]).encode()).hexdigest(),'gram_numerical_min':float(eig[0]),'gram_numerical_max':float(eig[-1]),'unweighted_gram_lower':str(sig),'weighted_gram_lower':str(glo),'weighted_right_inverse_norm_square_upper':str(1/glo),'selected_anchor_factorization_K_upper':str(K),'selected_anchor_projection_lower':str(1/(1+K)),'full_kernel_projection_proved_positive':False}
 Path(out).write_text(json.dumps(res,indent=2)+'\n');print('PASS',len(used),'sectors; gram lower',sig,'weighted',glo,'K',K,'Gsel',1/(1+K),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('archive_source');p.add_argument('--output',default='ALL_PRIVATE_RESULTS.json');a=p.parse_args();verify(Path(a.archive_source),a.output)
