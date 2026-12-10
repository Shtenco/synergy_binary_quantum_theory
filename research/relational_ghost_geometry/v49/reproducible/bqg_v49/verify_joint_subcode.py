#!/usr/bin/env python3
"""Exact two-site logical readout span in V48 kernel (V49)."""
import contextlib,io,itertools as it,json,sys
from pathlib import Path
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bqg_v48'))
with contextlib.redirect_stdout(io.StringIO()): import verify_kernel_qfi as q
V,R,T,D,L,owner=q.V,q.R,q.T,q.D,q.L,q.owner;n=len(R)
stars=[sum(1<<(v^(1<<j)) for j in range(4)) for v in V]
selected=[i for i,o in enumerate(R) if all((o[0]&m) not in (0,m) for m in stars)]
B=sp.eye(n)[:,selected]; K=B*sp.Matrix.hstack(*(T*B).nullspace()); H=K.T*D*K
# All distance classes and Pauli labels; exact symmetry reduces pair choices.
def form(f,z):
    A=sp.zeros(n)
    for i,o in enumerate(R):
        for s in o:
            j=owner.get(s^f)
            if j is not None:A[j,i]+=(-1)**((s&z).bit_count()%2)
    return K.T*A*K
names=['I']; matrices=[H]
for v in [1,3,7,15]:
    for labels in it.product('XYZ',repeat=2):
        f=sum(1<<i for i,l in zip([0,v],labels) if l in 'XY'); z=sum(1<<i for i,l in zip([0,v],labels) if l in 'YZ'); ph=sp.I**labels.count('Y')
        E=ph*form(f,z)
        assert E==E.H
        names.append(f'0,{v}:{"".join(labels)}');matrices.append(E)
F=sp.Matrix.hstack(*(M.reshape(9,1) for M in matrices)); piv=F.rref()[1]
# Rank-five real symmetric hyperplane. Its trace-orthogonal normal N is indefinite
# because H is positive definite and Tr(N H)=0. Real null cone spans R^3.
# For every v on that cone, vv^T is a real combination of the local forms.
# A scalar compression of a rank-one form to a subcode of dimension >=2 must
# vanish. Thus such a subcode must be orthogonal to the whole null cone, impossible.
assert all(M==M.T and all(x.is_real for x in M) for M in matrices)
assert F.rank()==5 and H.is_positive_definite
Nvars=sp.symbols('a b c d e f')
a,b,c,d,e,f=Nvars
N=sp.Matrix([[a,b,c],[b,d,e],[c,e,f]])
sol=sp.linsolve([sp.trace(N*M) for M in matrices],Nvars)
vec=list(sol)[0]; free=set().union(*(v.free_symbols for v in vec));assert len(free)==1
N=N.subs(dict(zip(Nvars,[v.subs({x:1 for x in free}) for v in vec])),simultaneous=True)
assert N!=sp.zeros(3) and all(sp.trace(N*M)==0 for M in matrices)
result={'scope':'V48 invariant balanced joint diagnostic kernel, not full physical constraints','dimension':K.cols,'local_linear_span_rank':len(piv),'independent_observables':[names[i] for i in piv],'hyperplane_normal':str(N),'normal_trace_with_gram':str(sp.trace(N*H)),'gram_positive_definite':bool(H.is_positive_definite),'max_subcode_detecting_all_two_site_errors':1,'proof':'N is real symmetric nonzero, Tr(NH)=0 with H positive definite, hence indefinite. Its real null cone spans R^3; the corresponding vv^T belong to the local observable span. Scalar compressions of rank-one operators to dimension >=2 must vanish. Their simultaneous annihilator is zero.'}
Path(__file__).with_name('joint_subcode_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
