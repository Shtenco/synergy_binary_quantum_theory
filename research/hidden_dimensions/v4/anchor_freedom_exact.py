"""Exact rational witness of information leak in the minimum all-half repair."""
from pathlib import Path
import itertools as it,collections,json
import sympy as S
H=Path(__file__).resolve().parent
# Real standard pair-coupled spin-1/2 singlet basis, exact CG convention.
from sympy.physics.wigner import clebsch_gordan as cg
h=S.Rational(1,2); basis=S.zeros(16,2)
for row,b in enumerate(it.product((0,1),repeat=4)):
 m=[h-x for x in b];p=m[0]+m[1]
 for k in (0,1):
  if sum(m)==0 and abs(p)<=k:basis[row,k]=cg(h,h,k,m[0],m[1],p)*cg(h,h,k,m[2],m[3],-p)*(-1)**(k-p)/S.sqrt(2*k+1)
assert basis.T*basis==S.eye(2)
Y=S.Matrix([[1,1],[S.I,-S.I]])/S.sqrt(2);I=S.eye(2);Z=S.diag(1,-1)
U={}
for v in (0,1,2,3,13,14):
 axes=[v^(1<<i) for i in range(4)];order=[axes.index(w) for w in sorted(axes)];T=S.zeros(16,2)
 for row,b in enumerate(it.product((0,1),repeat=4)):
  aa=[0]*4
  for i,x in enumerate(order):aa[x]=b[i]
  old=sum(x<<(3-i) for i,x in enumerate(aa));T[row,:]=basis[old,:]
 U[v]=S.simplify(basis.T*T);assert S.simplify(U[v].T*U[v])==I
O=[S.diag(0,1),S.diag(1,0),S.diag(1,0),S.diag(1,0),Z,Z];ns=(0,1,2,3,13,14);mat=[S.simplify(Y.conjugate().T*U[v].T*o*U[v]*Y) for v,o in zip(ns,O)]
group=[(tuple(z^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in range(16)),sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2) for p in it.permutations(range(4)) for z in range(16)];orb=[{sum(1<<g[v] for v in range(16) if k>>v&1)^(65535*f) for g,f in group} for k in (1782,6030,1020)];assert list(map(len,orb))==[96]*3
mask=sum(1<<v for v in ns);d=collections.defaultdict(list)
for i,o in enumerate(orb):
 for x in o:d[x&~mask].append((i,x))
G=S.zeros(3);count=0
for arr in d.values():
 for (i,x),(j,y) in it.product(arr,repeat=2):
  a=S.prod(M[x>>v&1,y>>v&1] for v,M in zip(ns,mat));G[i,j]+=a/96;count+=1
G=S.simplify(G);R=S.simplify(-S.Rational(16,15)*G);ev=R.eigenvals();assert sorted(ev)==[S.Rational(-1,18),S.Rational(-1,45),S.Rational(1,45)]
res={'scope':__doc__,'logical_compression_Z13_Z14':[[str(R[i,j]) for j in range(3)] for i in range(3)],'eigenvalues':list(map(str,sorted(ev))),'exact_cross_terms':count,'single_row_anchor_weight':'15/16','local_frame_transforms':{str(v):str(U[v]) for v in U}}
(H/'anchor_freedom_exact_results.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
