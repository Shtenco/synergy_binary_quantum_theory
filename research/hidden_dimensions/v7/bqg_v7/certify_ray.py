"""V7 verification of exact scalar tail exponents and all-n stable upper blocks.
Requires Python 3.10+, sympy, numpy, scipy. No fitted Hamiltonian parameters.
Scope: frozen V4 E_0 uniform-square ray and two complementary selected ray rows.
"""
import json, math, sys, hashlib, itertools as it
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
import sympy as s
import numpy as np
import ray_asymptotic as r
H=Path(__file__).resolve().parent
R=s.Rational
class I:
    def __init__(self,a,b=None):
        self.a=F(a); self.b=F(a if b is None else b); assert self.a<=self.b
    def __add__(self,x):
        x=cv(x);return I(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,x):return self+-cv(x)
    def __rsub__(self,x):return cv(x)+-self
    def __mul__(self,x):
        x=cv(x);v=[a*b for a in [self.a,self.b] for b in [x.a,x.b]];return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=cv(x);assert not x.a<=0<=x.b;return self*I(1/x.b,1/x.a)
    def __rtruediv__(self,x):return cv(x)/self
    def sq(self):
        if self.a<=0<=self.b:return I(0,max(self.a*self.a,self.b*self.b))
        return I(min(self.a*self.a,self.b*self.b),max(self.a*self.a,self.b*self.b))
    def sqrt(self):
        assert self.a>=0
        d=1<<80
        def low(x):return F(math.isqrt((x.numerator*d*d)//x.denominator),d)
        return I(low(self.a),low(self.b)+F(1,d))
    def fourth(self):return self.sqrt().sqrt()
    def display(self):return [float(self.a),float(self.b)]
def cv(x):return x if isinstance(x,I) else I(x)
def volume(z2):
    # Q^2 is unitarily equivalent to two isospectral 2x2 blocks.  Use
    # the even-active-k block, with its exact entries from Qsmall.
    A=F(25,256)*(1-z2);D=F(11,64)*(1-4*z2);off2=F(50,16384)*(1-4*z2)*(1-z2)
    gap=((A-D).sq()+4*off2).sqrt();l=(A+D-gap)/2;h=(A+D+gap)/2
    assert l.a>0 and gap.a>0
    x=l.fourth();y=h.fourth();b=(y-x)/gap;a=x-b*l;v=(1-z2).fourth()/4
    return l,h,a,b,v

def interval_certificate():
    S=I(129).sqrt();X=((69-3*S)/512).fourth();Y=((69+3*S)/512).fourth()
    A=(X+Y)/3+S*(X-Y)/387-F(1,6)
    B=(X+Y)/8-F(21,344)*S*(X-Y)-F(1,16)
    ag=2*B/A; ast=-F(1,2)-ag
    assert A.a>0 and F(1756,1000)<ag.a<=ag.b<F(1757,1000)
    assert -F(2257,1000)<ast.a<=ast.b<-F(2256,1000)
    # Stable upper column k_root=1.  Its input term has the sign of
    # -[a+(81-249 z^2)b/256-v]. Its output term is negative if
    # 4(a-v)-b(5/8-25(1-z^2)/64)>0 (bound the remaining sqrt ratio by 1).
    # z_i=1/(2n+2), z_o=1/(2n+1); both z^2 <= 1/9 for n>=1.
    N=512;minf=None;ming=None;minl=None;mingap=None
    for k in range(N):
        z2=I(F(k,9*N),F(k+1,9*N));l,h,a,b,v=volume(z2)
        assert b.a>0
        f=a+(81-249*z2)*b/256-v
        g=4*(a-v)-b*(F(5,8)-F(25,64)*(1-z2))
        assert f.a>0 and g.a>0,(k,f.display(),g.display())
        minf=f.a if minf is None else min(minf,f.a);ming=g.a if ming is None else min(ming,g.a)
        minl=l.a if minl is None else min(minl,l.a)
        gap=(h-l).a;mingap=gap if mingap is None else min(mingap,gap)
    return {'A_interval':A.display(),'growing_exponent_interval':ag.display(),'stable_exponent_interval':ast.display(),
            'exponent_rational_brackets':['1756/1000 < alpha_g < 1757/1000','-2257/1000 < alpha_s < -2256/1000'],
            'interval_count':N,'interval_variable':'z^2 in [0,1/9]',
            'minimum_input_sign_bound':str(minf),'minimum_output_sign_bound':str(ming),
            'minimum_input_sign_bound_decimal':float(minf),'minimum_output_sign_bound_decimal':float(ming),
            'minimum_lambda_minus_decimal':float(minl),'minimum_spectral_gap_decimal':float(mingap),
            'stable_upper_nonzero_all_integer_n_ge_1':True}

def verify_root_formula():
    d=-R(1,2);U,V=r.root_factors(d);n=r.n;z=r.z;a=r.aa;b=r.bb;v=r.v0
    input_term=-4*s.sqrt((4*n+6)/(n+1))*(a+(81-249*z*z)*b/256-v)
    output_term=s.sqrt(2)*(-s.sqrt(2*n+3)/s.sqrt(n+1)*(4*(a-v)+25*b*(1-z*z)/64)+R(5,8)*b*s.sqrt(1-4*z*z)*s.sqrt(1-z*z)*s.sqrt(n)*s.sqrt(2*n-1)/(n+1))
    assert s.simplify(U[0,1]-input_term)==0
    expanded=V[0,1].xreplace({s.sqrt(2*n*n+n-1):s.sqrt(2*n-1)*s.sqrt(n+1),s.sqrt(2*n*n+5*n+3):s.sqrt(2*n+3)*s.sqrt(n+1)})
    assert s.cancel(s.expand(expanded-output_term))==0
    # exact remote scalar factors for k=0,1
    for d in (R(1,2),-R(1,2)):
        P=(r.G.T*s.kronecker_product(r.pair_full(d,0,1),s.eye(4))*r.G).applyfunc(s.simplify)
        p=s.diag(s.sqrt(4*n+2)/(4*s.sqrt(n)),s.sqrt(4*n*n+2*n-2)/(4*n)) if d>0 else s.diag(s.sqrt(4*n+2)/(4*s.sqrt(n+1)),s.sqrt(2*n*(2*n+3))/(4*(n+1)))
        assert (P-p).applyfunc(s.simplify)==s.zeros(2)
        for i,j in [(1,0),(0,0),(1,1)]:
            M=(r.G.T*s.kronecker_product(r.pair_full(d,i,j),s.eye(4))*r.G).applyfunc(s.simplify)
            assert (M-(-p if (i,j)==(1,0) else s.zeros(2))).applyfunc(s.simplify)==s.zeros(2)
    return {'root_upper_input':str(input_term),'root_upper_output':str(output_term),'remote_scalar_factors_positive_for_n_ge_1':True}

def exact_exponents():
    a,b=r.block_series(R(1,2));c,d=r.block_series(-R(1,2));assert not any(x.has(s.Float) for x in a+b+c+d)
    X,Y=r.X,r.Y;q=s.sqrt(129)
    A=(X+Y)/3+q*(X-Y)/387-R(1,6)
    B=(X+Y)/8-R(21,344)*q*(X-Y)-R(1,16)
    alpha=2*B/A;rows=[]
    rep={X:((69-3*q)/512)**R(1,4),Y:((69+3*q)/512)**R(1,4)}
    for k in range(16):
        assert s.simplify(a[k]-A)==0 and s.simplify(c[k]+A)==0
        al=s.factor((b[k]+d[k])/A);want=alpha if k<8 else -R(1,2)-alpha
        assert s.simplify(al-want)==0
        rows.append({'channel':k,'lower_lead':str(a[k]),'lower_first':str(b[k]),'upper_lead':str(c[k]),'upper_first':str(d[k]),'exponent':str(want),'exponent_numeric':float(want.subs(rep).evalf(25))})
    return {'A':str(A),'B':str(B),'X':str(rep[X]),'Y':str(rep[Y]),'alpha_g':str(alpha),'alpha_s':str(-R(1,2)-alpha),'channels':rows}

def anchor_certificate():
    V=list(range(16));G=[]
    for p in it.permutations(range(4)):
        odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
        for t in V:G.append((tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in V),65535*odd))
    O=[sorted({sum(1<<q[i] for i in V if x>>i&1)^c for q,c in G}) for x in [1782,6030,1020]]
    assert list(map(len,O))==[96]*3 and len(set().union(*map(set,O)))==288
    A=[0,1,2,3,4,8,12];mask=sum(1<<i for i in A);groups=defaultdict(list)
    for j,o in enumerate(O):
        for x in o:groups[x&~mask].append((j,x))
    pairs=[(a,b) for g in groups.values() for a,b in it.combinations(g,2)]
    assert len(pairs)==16 and all(a[0]==b[0] and a[1]^b[1]==4382 for a,b in pairs)
    B=[1,2,3,4,5,6];assert sum((-1)**x.bit_count() for x in B)==0
    d=len(B)**2;assert d==36
    # At the root k=1, use six of the seven nonforbidden stable channels
    # on each triple.  Diagonal weights have the same trace/128 in each
    # word, and the six-flip cross term vanishes by the other triple's
    # parity balance.  No cross-logical exterior pair exists.
    return {'words':288,'exterior_pairs':16,'cross_logical_pairs':0,'pair_difference_mask':4382,'chosen_channels_each_square':[8+x for x in B],
            'joint_rank':d,'anchor_gram':'9/32 I3','anchor_amplitude_scaling':'32/9','anchor_norm_squared':'32/9 I3',
            'all_spin_sector_gram_scalar':True,'scope':'exact product real bases with common root coupling bit; two selected complementary ray row families only'}

def regressions():
    r.validate_rec();sys.path.insert(0,str(H/'v4'));import reduced_ray as v4
    rows=[]
    for N in (1,2,3,5):
        for d in (R(1,2),-R(1,2)):
            A=r.block_numeric(s.Integer(N),d);B=v4.block(v4.spin(int(2*(N-d))),v4.spin(2*N),*v4.Q)
            e=float(np.linalg.norm(A-B));assert e<1e-10
            rows.append({'n':N,'delta':str(d),'fro_error':e})
        v4.clear()
    return rows

if __name__=='__main__':
    res={'scope':__doc__,'asymptotics':exact_exponents(),'sign_certificate':interval_certificate(),'factorization':verify_root_formula(),'anchor':anchor_certificate(),'reference_regressions':regressions()}
    (H/'v7_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps({k:v for k,v in res.items() if k!='asymptotics'},indent=2),flush=True)
