"""Exact local star restriction, all 16 natural Q4 partitions, and KKV inverse enclosure."""
import itertools as it,json,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as s
R=Path(__file__).parent
j=json.loads((R/'bqg_reverse_core_results.json').read_text());out=json.loads((R/'bqg_reverse_joint_core_results.json').read_text())
V=s.Matrix(2,16,list(map(s.sympify,j['exact_tensor']))).T*6/s.sqrt(7);Y=s.Matrix([[1,-s.I],[1,s.I]])/s.sqrt(2)
A=(s.kronecker_product(Y,Y,Y,Y)*V).applyfunc(s.simplify);C=A[[0,15],:];Q=(C.conjugate().T*C).applyfunc(s.simplify)
assert Q==s.Matrix([[1,s.sqrt(3)],[s.sqrt(3),3]])/14
assert Q.eigenvals()=={s.Rational(2,7):1,s.Integer(0):1}
v=s.Matrix([-s.sqrt(3),1])/2;assert Q*v==s.zeros(2,1) and (v.T*v)[0]==1
amp=(A*v).applyfunc(s.simplify);probs=[s.simplify(x*s.conjugate(x)) for x in amp];assert sum(probs)==1 and probs[0]==probs[15]==0
marg={}
for mask in range(16):
 for bit in (0,1):marg[(mask,bit)]=sum(p for i,p in enumerate(probs) if (i&mask)==(mask if bit else 0))
vs=range(16);stars=[set(v^(1<<d) for d in range(4)) for v in vs];records=[]
for x in out['partitions'][1:]:
 groups=x['groups'];rr=[]
 for a,st in enumerate(stars):
  masks=[sum(1<<(3-h) for h,v in enumerate(g) if v in st) for g in groups]
  p=sum(s.prod(marg[(m,b)] for m in masks) for b in (0,1));rr.append(p)
 assert sum(p==0 for p in rr)>=4
 assert max(rr)>0
 records.append(dict(label=x['label'],zero_star_count=sum(p==0 for p in rr),witness_star=rr.index(max(rr)),max_forbidden_probability=str(max(rr)),all_probabilities=list(map(str,rr))))
print('star compression',Q,'probabilities',probs,flush=True)
print('all partition witnesses',[(x['label'],x['zero_star_count'],x['max_forbidden_probability']) for x in records],flush=True)
# Exact rational operator norm enclosure for archived real B/i, using dyadic input values.
base=R/'bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12';q=np.load(base/'kkv_interval_matrix.npz')
# scale all binary64 inputs to common dyadic integers (no floating operations in certificate).
def dyadic(M):
 fs=[F(float(x)) for x in M.flat];den=max(x.denominator for x in fs);return np.array([x.numerator*(den//x.denominator) for x in fs],dtype=object).reshape(M.shape),den
C,dc=dyadic(q['center']);D,dd=dyadic(q['radius']);Y,dy=dyadic(q['left_inverse'])
# bound |I-YB| entrywise by |I-YC| + |Y|D. Common denominator is power of 2.
den=dy*max(dc,dd);E=np.abs(np.eye(64,dtype=object)*den-(Y@C)*(den//(dy*dc)))+(np.abs(Y)@D)*(den//(dy*dd))
# np.eye object entries are Python ints in this environment, verify before rational norms.
assert all(isinstance(x,(int,np.integer)) for x in E.flat)
e1=F(int(max(E.sum(axis=0))),den);ei=F(int(max(E.sum(axis=1))),den)
y1=F(int(max(np.abs(Y).sum(axis=0))),dy);yi=F(int(max(np.abs(Y).sum(axis=1))),dy)
# sigma_min B >= (1-sqrt(e1*ei))/sqrt(y1*yi). Rational upper estimates by ceil of scaled sqrt.
def sqrt_up(x,bits=80):
 k=math.isqrt((x.numerator*(1<<(2*bits)))//x.denominator);return F(k+1,1<<bits)
err=sqrt_up(e1*ei);yn=sqrt_up(y1*yi);lower=(1-err)/yn
assert lower>F(179,10000)
print('exact KKV spectral lower',float(lower),'defect',float(err),flush=True)
out['star_compression']={'matrix':[[str(x) for x in row] for row in Q.tolist()],'eigenvalues':['0','2/7'],'selected_four_stars_root_dimension':1,'all_sixteen_stars_intersection_dimension':0,'partition_witnesses':records,'scope':'Fixed sorted port convention; no arbitrary local basis search.'}
out['actual_KKV_exclusion']={'source':'V12 kkv_interval_matrix.npz B/i','sigma_lower_exact':str(lower),'sigma_lower':float(lower),'inverse_defect_upper_exact':str(err),'inverse_defect_upper':float(err),'allhalf_dimension':65536,'kernel_dimension':0,'scope':'Conditional on archived exact enclosure and frozen Q4 formula; entire undressed all-half sector excluded by one row, independently of tree port assignment.'}
(R/'bqg_reverse_joint_core_results.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS')
