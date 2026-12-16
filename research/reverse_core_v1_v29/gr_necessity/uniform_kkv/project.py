"""First-layer invariant dimensions and independent exact V18 physical projection."""
import sys,math,hashlib,runpy,contextlib,io,json
from pathlib import Path
import sympy as s
from itertools import permutations,product
from fractions import Fraction as F
from collections import Counter
def cycles(p):
    remaining=set(range(16))
    while remaining:
        x=min(remaining);m=0
        while x in remaining:
            remaining.remove(x);x=p[x];m+=1
        yield m
def perm_char(p,m):
    a=list(range(4))
    for _ in range(m):a=[p[j] for j in a]
    # [2,2] is the permutation rep on the three pairings less its constant line.
    return sum(set((a[0],a[j])) in ({0,j},set(range(4))-{0,j}) for j in (1,2,3))-1
counts=Counter()
for t,p in product(range(16),permutations(range(4))):
    g=tuple(t^sum(((x>>j)&1)<<p[j] for j in range(4)) for x in range(16))
    sign=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
    f=sum(x==y for x,y in enumerate(g))
    a=math.prod(perm_char(p,m) for m in cycles(g))
    for name,tr in dict(A=a,X=a*sign*f,E=a*(f-1),A_sign=a*sign).items():
        counts[name]+=tr
assert all(x%384==0 for x in counts.values())
dims={k:j//384 for k,j in counts.items()}
assert dims['A']==243 and dims['X']==2864
extra=16512-2*dims['X']-dims['E']
assert extra>=243
k=F(32041,300000000)
# Second centered difference in clock units times hbar^2 for a first-layer invariant history.
print(json.dumps(dict(invariant=dims,reserve=extra,centered_upper_factor=str(-7*k/64)),indent=2))
p=Path(sys.argv[1])/'V18/bqg_reverse_v18/micro_inverse.py'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='864c43c6e0499b2a0b603c93f51dca887822a05464558220679403b751825451'
with contextlib.redirect_stdout(io.StringIO()):
    m=runpy.run_path(str(p))
    raw,paths=m['build_raw']()
D=s.diag(*map(int,m['G']))
R=[s.SparseMatrix(r.tolist()) for r in raw]
L=s.SparseMatrix.vstack(*(r+r.T for r in R))
N=s.Matrix.hstack(*L.nullspace())
assert N.shape==(140,3)
S=N.T*D*N
P=N*S.inv()*N.T*D
assert P*P==P and P.T*D==D*P
J=[4*D.inv()*(r+r.T) for r in R]
assert all((j*P).is_zero_matrix and (P*j).is_zero_matrix for j in J)
print('V18 paths',paths,'kernel dimension',N.cols,'physical Gram',list(S.diagonal()))
print('All five projected generators and their first and second expectation responses vanish.')
