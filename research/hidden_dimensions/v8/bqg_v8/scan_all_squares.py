"""Exact anchor-rank scan for square-ray channels on fixed Q4.
Local axis-order real pair-coupling basis; no BQG physical kernel claim.
"""
import itertools as it, json, math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import sympy as S
from sympy.physics.wigner import clebsch_gordan as cg
V=range(16); half=S.Rational(1,2)
# Axis order (0,1,2,3); pair partitions and exact recoupling.
partitions=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
mag=list(it.product([half,-half],repeat=4))
def vec(part,k):
 (a,b),(c,d)=part
 return S.Matrix([sum(cg(half,half,k,m[a],m[b],p)*cg(half,half,k,m[c],m[d],-p)*cg(k,k,0,p,-p,0) for p in range(-k,k+1)) for m in mag])
base=S.Matrix.hstack(vec(partitions[0],0),vec(partitions[0],1));assert base.T*base==S.eye(2)
rec=[];phase=[]
for p in partitions:
 v=(base.T*vec(p,1)).applyfunc(S.simplify)
 if v[1]<0:v=-v
 assert v.dot(v)==1
 rec.append(list(map(str,v)))
 assert v in (S.Matrix([0,1]),S.Matrix([S.sqrt(3)/2,S.Rational(1,2)]),S.Matrix([-S.sqrt(3)/2,S.Rational(1,2)]))
 phase.append(0 if v[0]==0 else (-1 if v[0]>0 else 1))
G=[]
for p in it.permutations(range(4)):
 odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
 for t in V:G.append((tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in V),65535*odd))
O=[sorted({sum(1<<q[i] for i in V if x>>i&1)^c for q,c in G}) for x in (1782,6030,1020)]
assert list(map(len,O))==[96]*3 and len(set().union(*map(set,O)))==288
assert all(x.bit_count()==8 for o in O for x in o)
Q=[]
for a,b in it.combinations(range(4),2):
 d,e=1<<a,1<<b;pair=(a,b);part=next(i for i,p in enumerate(partitions) if pair in p)
 for v in V:
  if v&(d|e):continue
  nodes=tuple(sorted((v,v^d,v^e,v^d^e)));Q.append(dict(axes=[a,b],base=v,partition=part,nodes=nodes,mask=sum(1<<w for w in nodes)))
assert len(Q)==24
conflict=[sum(1<<j for j,y in enumerate(Q) if x['partition']!=y['partition'] and x['mask']&y['mask']) for x in Q]
# root of unity 2*zeta^e in Z[sqrt(-3)], zeta=(1+sqrt(-3))/2
roots=[(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]
def mul(x,y):a,b=x;c,d=y;return(a*c-3*b*d,a*d+b*c)
def add(x,y):return(x[0]+y[0],x[1]+y[1])
def sub(x,y):return(x[0]-y[0],x[1]-y[1])
def conj(x):return(x[0],-x[1])
def det3(M):
 z=(0,0)
 for p in it.permutations(range(3)):
  r=mul(mul(M[0][p[0]],M[1][p[1]]),M[2][p[2]])
  z=(sub if sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2 else add)(z,r)
 return z
@__import__('functools').lru_cache(None)
def gram(m0,m1,m2):
 mask=m0|m1|m2;u=mask.bit_count();g=defaultdict(lambda:[[0,0] for _ in range(3)])
 mplus=sum(m for m,p in zip((m0,m1,m2),phase) if p==1);mminus=sum(m for m,p in zip((m0,m1,m2),phase) if p==-1)
 for j,o in enumerate(O):
  for x in o:
   e=mplus.bit_count()-2*(x&mplus).bit_count()-mminus.bit_count()+2*(x&mminus).bit_count()
   a,b=roots[e%6];r=g[x&~mask][j];r[0]+=a;r[1]+=b
 # common Y basis phase at each exterior configuration cancels. denominator 4*96*2^u.
 M=[[sum_pairs([mul(conj(row[i]),row[j]) for row in g.values()]) for j in range(3)] for i in range(3)]
 d=det3(M);assert d[1]==0 and d[0]>=0
 if d[0]>0:r=3
 elif any(sub(mul(M[i][i],M[j][j]),mul(M[i][j],M[j][i]))[0]>0 for i,j in it.combinations(range(3),2)):r=2
 else:r=int(any(M[i][i][0]>0 for i in range(3)))
 return r,M,4*96*2**u

def sum_pairs(a):return(sum(x[0] for x in a),sum(x[1] for x in a))
# enumerate independent sets exactly (one increasing sequence per set)
counts=Counter();hist=Counter();examples={};best={};nsets=0;max_size=0

def visit(ids,candidates,ms):
 global nsets,max_size
 if ids:
  nsets+=1;k=len(ids);max_size=max(max_size,k);r,M,den=gram(*ms);counts[k]+=1;hist[k,r]+=1
  if r==3:
   # best example selected by exact determinant of projected anchor Gram
   d=Fraction(det3(M)[0],den**3)
   if k not in best or d>best[k][0]:best[k]=(d,ids,ms,M,den)
  if (k,r) not in examples:examples[k,r]=(ids,ms,M,den)
 while candidates:
  bit=candidates&-candidates;i=bit.bit_length()-1;candidates^=bit;x=Q[i];nm=list(ms);nm[x['partition']]|=x['mask'];assert not(nm[0]&nm[1] or nm[0]&nm[2] or nm[1]&nm[2]);visit(ids+(i,),candidates&~conflict[i],tuple(nm))
visit((),(1<<24)-1,(0,0,0))
def summary(ids,ms,M,den):
 A=S.Matrix([[S.Rational(a,den)+S.Rational(b,den)*S.sqrt(3)*S.I for a,b in row] for row in M]);assert A==A.H
 return {'square_ids':list(ids),'squares':[Q[i] for i in ids],'active_nodes':(ms[0]|ms[1]|ms[2]).bit_count(),'projector_rank':2**(16-(ms[0]|ms[1]|ms[2]).bit_count()),'gram':[[str(x) for x in row] for row in A.tolist()],'gram_det':str(S.simplify(A.det())),'eigenvalues_numeric':sorted(float(S.re(x.evalf())) for x,m in A.eigenvals().items() for _ in range(m))}
result={'scope':__doc__,'real_triplet_coordinates':rec,'phase_exponents':phase,'compatible_nonempty_square_sets':nsets,'maximum_compatible_set_size':max_size,'size_counts':dict(sorted(counts.items())),'rank_by_size':{str(k):{str(r):hist[k,r] for r in range(4) if hist[k,r]} for k in sorted(counts)},'max_full_rank_square_count':max(best),'best_by_size':{str(k):summary(ids,ms,M,den) for k,(_,ids,ms,M,den) in best.items()}}
assert counts[1]==24 and sum(counts.values())==nsets
assert result['max_full_rank_square_count']>=3
Path(__file__).with_name('square_scan_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
