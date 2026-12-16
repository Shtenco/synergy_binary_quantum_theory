"""Run with Python 3 and sympy. Independent check of V17, commit 86802d00.
Optional argument: path to original GRAM98.json for metadata checks only.
No microscopic equations or continuum convergence are assumed verified.
"""
from itertools import combinations, combinations_with_replacement
import sympy as s
import sys, json, hashlib
from fractions import Fraction

e = s.eye(4).columnspace()
g = s.diag(-1,1,1,1)
pairs = list(combinations(range(4),2))
a,b = s.Rational(3,5), s.Rational(4,5)
rays = []
for i in range(1,4):
    for sign in (1,-1):
        rays.append((e[0]+sign*e[i],*[e[j] for j in range(1,4) if j!=i]))
for i,j in combinations(range(1,4),2):
    rays.append((e[0]+a*e[i]+b*e[j], b*e[i]-a*e[j], e[6-i-j]))

# Symmetric bilinear form on bivectors. Bianchi: R0123 - R0213 + R0312 = 0.
R = s.zeros(6)
for n,(i,j) in enumerate(combinations_with_replacement(range(6),2)):
    R[i,j]=R[j,i]=s.Symbol('r'+str(n))
R[0,5]=R[5,0]=R[1,4]-R[2,3]
coords=sorted(R.free_symbols,key=str)
assert len(coords)==20
def wedge(x,y):
    return s.Matrix([x[i]*y[j]-x[j]*y[i] for i,j in pairs])
full,trace,shear,rows=[],[],[],[]
for k,u,v in rays:
    frame=s.Matrix.hstack(k,u,v)
    assert frame.T*g*frame==s.diag(0,1,1)
    W=s.Matrix.hstack(wedge(u,k),wedge(v,k))
    T=W.T*R*W
    full.extend([T[0,0],T[1,1],T[0,1]])
    trace.append(T.trace())
    shear.extend([T[0,0]-T[1,1],2*T[0,1]])
    # S modulo g, choosing S00=0. Coordinates Sii+S00, S0i, Sij.
    rows.append([x*x for x in k[1:]]+[2*x for x in k[1:]]+
                [2*k[i]*k[j] for i,j in combinations(range(1,4),2)])
F,H,C=[s.Matrix(x).jacobian(coords) for x in (full,trace,shear)]
ranks=[m.rank() for m in (F,H,C)]
assert ranks==[19,9,10]
constant=s.diag(*[g[i,i]*g[j,j] for i,j in pairs])
values={R[i,j]:constant[i,j] for i in range(6) for j in range(6) if R[i,j].is_Symbol}
assert R.subs(values)==constant and F*s.Matrix([values[x] for x in coords])==s.zeros(27,1)
print('Ranks (full, trace, shear)',ranks,'constant curvature kernel verified')
A=s.Matrix(rows)
B=A.inv()
bounds=[sum(map(abs,B.row(i))) for i in range(9)]
assert bounds==[1]*3+[s.Rational(1,2)]*3+[s.Rational(5,2)]*3
# Exact extremizer for mixed component 12.
w=s.Matrix([s.sign(x) for x in B.row(6)])
assert (B*w)[6]==s.Rational(5,2) and A*B*w==w
print('Sharp component bounds per unit max residual',bounds)
print('Extremal residual vector',list(w))
if len(sys.argv)>1:
    from pathlib import Path
    raw=Path(sys.argv[1]).read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='6c0f85c9058de5931b5469ae337150629f83063ceaa5562ab5c54b2227e6d5e3'
    d=json.loads(raw)
    defect,sq,lower=[Fraction(d[k]) for k in ('preconditioned_defect_upper','preconditioner_frobenius_sq','positive_Gram_lower')]
    assert 0<=defect<1 and lower*sq==1-defect and lower>=Fraction(d['conservative_Gram_lower'])
    count=sum(d['local_dim']//x['shape'][0]*x['shape'][1] for x in d['blocks'])
    assert count*d['spectator_dim']*d['orbit_size']==d['source_dim']
    print('GRAM98 metadata only',count,float(lower),'joint',d['joint_with_previous_proved'])
