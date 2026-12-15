"""Exact fixed-spin K5 Pachner-amplitude test, canonical sorted face pairing.
Internal tetrahedron intertwiner contracted with identity; all triangle spins 1/2.
This is not the full spin-summed spin foam or a proof of HDA.
"""
import itertools as it,json,math
from fractions import Fraction
from pathlib import Path
import sympy as s
R=Path(__file__).parent;j=json.loads((R/'bqg_reverse_core_results.json').read_text())
z=list(map(s.sympify,j['exact_tensor']));coeff=[int(s.simplify(32*x*s.sqrt(3)**i.bit_count())) for i,x in enumerate(z)]
assert all(s.simplify(coeff[i]/(32*s.sqrt(3)**i.bit_count())-x)==0 for i,x in enumerate(z))
# 6 vertices. Simplex indexed by its omitted vertex; tetrahedron by two omitted vertices.
# Each side is a subset S of simplex indices. Boundary tetrahedra are cross pairs.
# Internal pairs within S. Sorted port order = sorted remaining vertices.
vertices=tuple(range(6))
def amp(S,boundary):
 internal=list(it.combinations(S,2));m=len(internal);ports={a:[tuple(sorted((a,b))) for b in vertices if b!=a] for a in S}
 allkeys=boundary+internal;idx={k:i for i,k in enumerate(allkeys)};pm={a:[idx[k] for k in ports[a]] for a in S}
 # Multiply tensor coefficients, sum all internal label choices with 3^(m-popcount).
 # Constant denominator 32^len(S)*3^m, and common per-boundary factor 3^(-popcount/2).
 internal_masks=[(bits,3**(m-sum(bits))) for bits in it.product((0,1),repeat=m)]
 nums=[]
 for bbits in it.product((0,1),repeat=len(boundary)):
  n=0
  for ibits,w in internal_masks:
   bits=bbits+ibits;p=w
   for a in S:
    t=0
    for k in pm[a]:t=2*t+bits[k]
    p*=coeff[t]
    if not p:break
   n+=p
  nums.append(n)
 return nums,32**len(S)*3**m

def inner(a,b):
 N=len(a);k=N.bit_length()-1;assert 1<<k==N
 return sum(Fraction(x*y,3**i.bit_count()) for i,(x,y) in enumerate(zip(a,b)))
res=[]
for k in (1,2,3):
 S=vertices[:k];T=vertices[k:];bd=sorted(tuple(sorted((a,b))) for a in S for b in T)
 a,da=amp(S,bd);b,db=amp(T,bd);aa=inner(a,a);bb=inner(b,b);ab=inner(a,b)
 assert aa>0 and bb>0
 fid=ab*ab/(aa*bb);mismatches=sum(x*db!=y*da for x,y in zip(a,b));collinear=fid==1
 w=None
 if not collinear:
  i=next(i for i,x in enumerate(a) if x);h=next(h for h in range(len(a)) if a[i]*b[h]!=a[h]*b[i]);w={'indices':[i,h],'integer_cross_minor':str(a[i]*b[h]-a[h]*b[i])}
 rec=dict(move=f'{k}-{6-k}',boundary_ports=len(bd),internal_ports_left=k*(k-1)//2,internal_ports_right=(6-k)*(5-k)//2,dimension=len(a),left_nonzero=sum(x!=0 for x in a),right_nonzero=sum(x!=0 for x in b),left_norm_squared=str(aa/da**2),right_norm_squared=str(bb/db**2),fidelity_exact=str(fid),fidelity=float(fid),equal_up_to_scalar=collinear,entry_mismatches_without_rescaling=mismatches,minor=w,boundary_order=bd,left_numerators=a,right_numerators=b,left_denominator=da,right_denominator=db)
 res.append(rec);print({key:rec[key] for key in ('move','dimension','left_nonzero','right_nonzero','fidelity_exact','fidelity','equal_up_to_scalar','minor')},flush=True)
out={'scope':'All triangles j=1/2, sums over internal two-dimensional Gauss intertwiner labels only, sorted tetrahedral port identifications and real identity gluing. Full spin-summed amplitudes, measure weights, and physical refinement not asserted.','moves':res}
(R/'bqg_reverse_pachner_results.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS exact arithmetic')
