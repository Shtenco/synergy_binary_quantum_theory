"""Run python verify.py with SymPy and mpmath. Outputs reproducible JSON to stdout."""
import hashlib, json
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
import sympy as s
import mpmath as mp

root = Path(__file__).resolve().parent.parent
def read(path):
    return (root / path).read_bytes()

def frontier():
    raw=read("orbit98_recovery/GRAM98.json")
    assert hashlib.sha256(raw).hexdigest()=="6c0f85c9058de5931b5469ae337150629f83063ceaa5562ab5c54b2227e6d5e3"
    d=json.loads(raw)
    z=json.loads(read("cluster21_protected/SUMMARY.json"))
    assert z['joint_rank_lower']==z['previous_joint_rank']+z['increment']==399216
    assert z['orbit21']['dimension']-z['increment']==824
    for row in z['combined']:
        assert 0<=Q(row['integer_defect'])<1 and row['rank_lower']==232
    defect,norm2,lower=map(Q,[d['preconditioned_defect_upper'],d['preconditioner_frobenius_sq'],d['positive_Gram_lower']])
    assert 0<=defect<1 and lower*norm2==1-defect
    assert Q(1,2400000)**2 < lower and not d['joint_with_previous_proved']
    E=[x for x in d['blocks'] if x['kind']=='E']
    K=[x for x in d['blocks'] if x['kind']=='KKV']
    assert len(E)==6 and all(x['active']==[0,1,2,3] and x['shape'][0]==16 for x in E)
    assert len(K)==5 and d['local_dim']==512
    caps={x['token']:512//x['shape'][0]*x['shape'][1] for x in K}
    assert sum(caps.values())==240
    # Necessary rank of concatenated local E images, before symmetry reduction.
    hist={}
    for n in range(6):
        for kept in combinations(caps,n):
            need=(512-sum(caps[t] for t in kept)+31)//32
            hist[need]=hist.get(need,0)+1
    assert min(hist)==9 and sum(hist.values())==32
    return dict(published_lower=z['joint_rank_lower'],unverified21=824,
                KKV_column_caps=caps,minimum_E_rank_histogram=hist,
                conditional_gram_lower=str(float(lower)),raw_minors_replayed=False)

def linear():
    # All first-octant integer directions in a cube and both TT tensors.
    # q is the lattice wave vector, p is the physical Fourier covector.
    mp.mp.dps=45
    dot=mp.fdot
    def cross(x,y):
        return mp.matrix([x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]])
    def unit(x):
        return x/mp.norm(x)
    worst=mp.mpf(0)
    count=0
    for i in range(4):
      for j in range(4):
       for k in range(4):
        if i+j+k==0: continue
        x=mp.matrix([i,j,k])
        for n in [8,16,32,64]:
            a=mp.mpf(1)/n
            q=mp.matrix([2*mp.sin(a*t/2)/a for t in x])
            w=mp.norm(q)
            u=unit(cross(q,mp.matrix([1,0,0] if j+k else [0,1,0])))
            v=unit(cross(q,u))
            p=mp.matrix([-w,i,j,k])
            for pol in [u*u.T-v*v.T,u*v.T+v*u.T]:
                assert mp.norm(pol*q)<mp.mpf('1e-40')
                H=mp.zeros(4)
                H[1:,1:]=pol
                y=H*p
                Ric=((dot(x,x)-w*w)*H-p*y.T-y*p.T)/2
                bound=(1+mp.sqrt(2))*a*a*mp.norm(x)**4*mp.norm(H)/24
                ratio=mp.norm(Ric)/bound
                assert ratio<=1
                worst=max(worst,ratio)
                count+=1
    return dict(tests=count,max_ratio_to_bound=mp.nstr(worst,14))

def nonlinear():
    # Independent coordinate Ricci computation at a crest, where all first
    # derivatives vanish. Coordinates t,x,y,z, signature -+++.
    A,k,w=s.symbols("A k w",positive=True)
    g=s.diag(-1,1+A,1-A,1)
    inv=g.inv()
    p=[w,0,0,-k]
    def dd(i,j,m,n):
        return -s.diff(g[i,j],A)*A*p[m]*p[n]
    def ric(i,j):
        return s.factor(sum(inv[l,l]*(dd(l,j,l,i)+dd(l,i,l,j)-dd(i,j,l,l)-dd(l,l,i,j))/2 for l in range(4)))
    R=s.Matrix(4,4,ric)
    ell=s.Matrix([1,0,0,-1])
    assert (ell.T*g*ell)[0]==0
    residual=s.factor((ell.T*R*ell)[0])
    assert s.simplify(residual+A**2*(w+k)**2/(1-A**2))==0
    assert s.limit(residual,w,k).subs({A:s.Rational(1,10),k:1})==-s.Rational(4,99)
    # General Rosen wave. Verify the area equation directly.
    u=s.Symbol('u')
    b=s.Function('b')(u)
    beta=s.Function('beta')(u)
    f,h=b*s.exp(beta),b*s.exp(-beta)
    assert s.simplify(-f.diff(u,2)/f-h.diff(u,2)/h+2*(b.diff(u,2)/b+beta.diff(u)**2))==0
    # Independent vacuum positive control on a local patch.
    f,h=s.cos(u),s.cosh(u)
    assert s.simplify(-f.diff(u,2)/f-h.diff(u,2)/h)==0
    assert f.diff(u,2).subs(u,0)!=0
    rows=[]
    for N in [8,16,32,64,128,256]:
        omega=2*mp.sin(mp.pi/N)/(2*mp.pi/N)
        rows.append([N,mp.nstr((1-omega**2)/20,12),mp.nstr(-(omega+1)**2/99,14)])
    return dict(crest_contraction=str(residual),limit_A01_k1="-4/99",
                columns=["N","abs_linear_Rxx","exact_Rll"],data=rows,
                vacuum_control="cos(u), cosh(u)")
if __name__=="__main__":
    print(json.dumps(dict(A=frontier(),B=linear(),C=nonlinear()),indent=2))
