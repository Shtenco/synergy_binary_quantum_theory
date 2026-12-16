"""Exact Q4 chirality count, monogamy bound and V29 label checks. Python 3 + SymPy."""
import itertools as it, math, json
from fractions import Fraction as Q
from collections import Counter
import sympy as s

def cycles(p):
    left=set(range(len(p)))
    while left:
        i=min(left); n=0
        while i in left:
            left.remove(i);i=p[i];n+=1
        yield n

# Half-spin singlet representation in a real recoupling basis.
Z=s.diag(1,-1)
X=s.Matrix([[0,1],[1,0]])
a=-Z
b=(Z+s.sqrt(3)*X)/2
Y=s.simplify((a*b-b*a)/(s.I*s.sqrt(3)))
assert Y.is_hermitian and Y*Y==s.eye(2)
assert a*Y*a==b*Y*b==-Y
assert (a*b)**3==s.eye(2)
# Even subgroup character at each eigenvalue m of sum Y.
# For an even permutation p the two phases are inverse cube roots.
# Their real parts at m are 1 or -1/2. Inverses cancel imaginary parts.
tr2=Counter()
odd=0
seen=Counter()
for t,p in it.product(range(16),it.permutations(range(4))):
    g=tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in range(16))
    lengths=tuple(cycles(g))
    sign=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
    for v in range(16): seen[g[v],sign]+=1
    if sign<0:
        # Odd permutations exchange the two local eigenvectors.
        if all(l%2==0 for l in lengths):odd+=2**len(lengths)
        continue
    c=Counter({0:1})
    for l in lengths:
        nxt=Counter()
        for m,n in c.items():
            nxt[m+l]+=n;nxt[m-l]+=n
        c=nxt
    order3=3 in tuple(cycles(p))
    for m,n in c.items():tr2[m]+=n*(-1 if order3 and m%3 else 2)
assert set(seen.values())=={192} and len(seen)==32
assert all(n%384==0 for n in tr2.values())
even={m:tr2[m]//384 for m in sorted(tr2)}
assert all(even[m]==even[-m] for m in even)
rank=sum(n for m,n in even.items() if m>0)
triv0,sign0=[(tr2[0]+sg*2*odd)//768 for sg in (1,-1)]
assert 768*triv0==tr2[0]+2*odd and 768*sign0==tr2[0]-2*odd
assert triv0+rank==243 and sign0+rank==190
# Independent enumeration of invariant chirality pairs via even-subgroup orbits.
# Split into the 64 translation/Klein-four actions with no spin phase and
# the other 128 even actions with order-three phase. A stabilizer with
# nontrivial phase excludes that orbit.
good=Counter()
actions=[]
for t,p in it.product(range(16),it.permutations(range(4))):
    if (4-len(list(cycles(p))))%2: continue
    actions.append(([t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in range(16)],3 in tuple(cycles(p))))
assert len(actions)==192
left=set(range(65536))
while left:
    x=next(iter(left))
    m=2*x.bit_count()-16
    idx=[i for i in range(16) if (x>>i)&1]
    ok=True
    for g,rot in actions:
        y=sum(1<<g[i] for i in idx)
        left.discard(y)
        if y==x and rot and m%3:ok=False
    if ok: good[m]+=1
assert all(good[m]==n for m,n in even.items())
# Monogamy for four maximally entangled pairs in arbitrary local frames.
# Off-diagonal blocks have norm 1/2. The scalar comparison is sharp.
comparison=(s.ones(4)+s.eye(4))/2
assert comparison.eigenvals()=={s.Rational(5,2):1,s.Rational(1,2):3}
root=4*Q(239,100)-Q(5,2)*Q(5,2)
k=Q(179,10000)**2/3
new=root*k/2
fraction=1-k/new
assert fraction==Q(131,331)
# V29 labels. S changes sign, u maps to the uniform odd vector.
u=s.ones(32,1)/s.sqrt(32)
S=s.diag(*([1,-1]*16))
swap=s.kronecker_product(s.eye(16),X)
assert swap*S*swap==-S and swap*u==u and (u.T*S*u)[0]==0
assert (S*u).dot(S*u)==1
# On each paired two-dimensional chirality space R interchanges parity.
assert s.kronecker_product(swap,Z)*s.kronecker_product(S,X)==s.kronecker_product(S,X)*s.kronecker_product(swap,Z)
print(json.dumps(dict(group=384,even_invariants_by_m=even,trivial_zero=triv0,
    sign_zero=sign0,orientation_rank=rank,selected_compression_rank_lower=2*rank,
    root_bound=str(root),gram_lower=str(new),gram_gain=str(new/k),
    reserve_min_sq=str(fraction),signed_retention_max="1/2",label_retention_max="1/32",
    full_kernel_established=False),indent=2))
