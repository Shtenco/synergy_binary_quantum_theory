"""Exact finite-Fourier regressions of the continuum matter algebra of V11/V15.
The metric is a commuting smooth coefficient field; no physical gravitational HDA claimed.
Gaussian integers are represented by pairs of arbitrary-precision Python integers.
"""
import itertools as it, json, math, hashlib
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
z=(0,0,0)
class GI:
    __slots__=('r','i')
    def __init__(self,r,i=0):self.r=int(r);self.i=int(i)
    def __add__(self,b):
        if not isinstance(b,GI):b=GI(b)
        return GI(self.r+b.r,self.i+b.i)
    __radd__=__add__
    def __mul__(self,b):
        if not isinstance(b,GI):b=GI(b)
        return GI(self.r*b.r-self.i*b.i,self.r*b.i+self.i*b.r)
    __rmul__=__mul__
    def __neg__(self):return GI(-self.r,-self.i)
    def __bool__(self):return bool(self.r or self.i)
    def __eq__(self,b):
        if not isinstance(b,GI):b=GI(b)
        return self.r==b.r and self.i==b.i
    def __abs__(self):return math.hypot(self.r,self.i)
I=GI(0,1)
def add(*ps):
    r={}
    for p in ps:
        for k,v in p.items():r[k]=r.get(k,0)+v
    return {k:v for k,v in r.items() if v}
def scale(p,a):return {k:v*a for k,v in p.items() if v*a}
def mul(p,q):
    r={}
    for k,a in p.items():
        for l,b in q.items():
            j=tuple(x+y for x,y in zip(k,l));r[j]=r.get(j,0)+a*b
    return {k:v for k,v in r.items() if v}
def der(p,i):return {k:I*k[i]*v for k,v in p.items() if k[i]}
def const(a):return {z:a} if a else {}
def wave(k,imag=False):return {k:I if imag else 1,tuple(-i for i in k):-I if imag else 1}
def proj(p,K):return {k:v for k,v in p.items() if max(map(abs,k))<=K}
def div(u):return add(*(der(u[i],i) for i in range(3)))
def dotgrad(u,f):return add(*(mul(u[i],der(f,i)) for i in range(3)))
def matvec(B,u):return [add(*(mul(B[i][j],u[j]) for j in range(3))) for i in range(3)]
def grad(f):return [der(f,i) for i in range(3)]
def shear(s):
    # E=[[1,s,0],[0,1,0],[0,0,1]], q=E^T E, det q=1
    return [[add(const(1),mul(s,s)),scale(s,-1),{}],[scale(s,-1),const(1),{}],[{},{},const(1)]]
def L(N,B,m2,f):return add(div([mul(N,g) for g in matvec(B,grad(f))]),scale(mul(N,f),-m2))
def H(N,B,m2,u):return (mul(N,u[1]),L(N,B,m2,u[0]))
def D(xi,u):return (dotgrad(xi,u[0]),div([mul(x,u[1]) for x in xi]))
def minus(u,v):return tuple(add(a,scale(b,-1)) for a,b in zip(u,v))
def Pcut(u,K):return tuple(proj(f,K) for f in u)
def bracket(A,B,u,K=None):
    if K is None:return minus(A(B(u)),B(A(u)))
    return Pcut(minus(A(Pcut(B(u),K)),B(Pcut(A(u),K))),K)
def beta(N,M,B):return matvec(B,[add(mul(N,der(M,i)),scale(mul(M,der(N,i)),-1)) for i in range(3)])
def lievec(xi,eta):return [add(dotgrad(xi,eta[i]),scale(dotgrad(eta,xi[i]),-1)) for i in range(3)]
def deltaB(xi,B):
    # B=sqrt(det q) q^{-1}, a contravariant tensor density of weight 1
    d=div(xi)
    return [[add(dotgrad(xi,B[i][j]),mul(d,B[i][j]),*(scale(mul(B[k][j],der(xi[i],k)),-1) for k in range(3)),*(scale(mul(B[i][k],der(xi[j],k)),-1) for k in range(3))) for j in range(3)] for i in range(3)]
def deltaH(xi,N,B,m2,u):
    d=div(xi);dB=deltaB(xi,B)
    return (scale(mul(mul(N,d),u[1]),-1),add(div([mul(N,g) for g in matvec(dB,grad(u[0]))]),scale(mul(mul(N,d),u[0]),-m2)))
def counts(a):return sum(len(p) for p in a)
def check():
    tests=[];hs=0;ds=0;dds=0;nonzero=[0,0,0];cut={K:{'cases':0,'low_band_mismatches':0,'full_projected_mismatches':0} for K in (1,2,3,4,5,6,8,10)}
    a,b,c=(1,0,0),(0,1,0),(0,0,1)
    profiles=[(add(const(3),wave(a)),add(const(2),wave(b,True))), (add(wave((1,1,0),True),wave(c)),add(wave((0,1,-1)),const(1))), (add(wave((2,0,1)),wave(b)),add(wave((1,-1,0),True),wave(c,True)))]
    shears=[{},wave(a),add(wave(b,True),wave((1,0,1)))];shifts=[[wave(a),wave(c,True),const(1)],[wave((0,1,1),True),wave((1,1,0)),wave(c)]]
    modes=list(it.product(range(-1,2),repeat=3)); maxabs=0
    for si,s in enumerate(shears):
      B=shear(s)
      for ni,(N,M) in enumerate(profiles):
       xi=shifts[ni%2];eta=shifts[(ni+1)%2]
       for m2 in (0,1,7):
        AN=lambda u:H(N,B,m2,u);AM=lambda u:H(M,B,m2,u);DX=lambda u:D(xi,u);DE=lambda u:D(eta,u)
        for l in modes:
         for slot in range(2):
          u=({l:1},{}) if slot==0 else ({},{l:1})
          target=D(beta(N,M,B),u);actual=bracket(AN,AM,u)
          assert actual==target,(si,ni,m2,l,slot,'HH');hs+=1;nonzero[0]+=bool(counts(actual))
          other=bracket(DX,AN,u);wanted=tuple(add(x,y) for x,y in zip(H(dotgrad(xi,N),B,m2,u),deltaH(xi,N,B,m2,u)))
          assert other==wanted,(si,ni,m2,l,slot,'DH');ds+=1;nonzero[1]+=bool(counts(other))
          dtarget=D(lievec(xi,eta),u);dactual=bracket(DX,DE,u)
          assert dactual==dtarget,(si,ni,m2,l,slot,'DD');dds+=1;nonzero[2]+=bool(counts(dactual))
          for K,v in cut.items():
           cactual=bracket(AN,AM,u,K);ctarget=Pcut(target,K);v['cases']+=1
           v['full_projected_mismatches']+=int(cactual!=ctarget)
           v['low_band_mismatches']+=int(Pcut(cactual,1)!=Pcut(target,1))
          maxabs=max(maxabs,*[abs(v) for p in actual+other+dactual for v in p.values()],0)
    assert cut[10]['full_projected_mismatches']==0
    assert maxabs<2**40
    return {'HH_exact':hs,'DH_with_metric_variation_exact':ds,'DD_exact':dds,'nonzero_actions':nonzero,'cutoffs':cut,'max_coefficient_magnitude':maxabs,'scope':'Three smooth unimodular reference metrics, three lapse pairs, three mass squares, all 27 low Fourier basis modes, both canonical components. This is matter CCR derivation convergence with metric variation, not full gravitation.'}

def mass():
    # original V15 verify_continuum.py parameters lambda=.6, r0=.45
    lam=.6;r0=.45;integral=32*math.pi*r0**3/105
    rows=[]
    for L in (1,2,4,8,16,32):
      # integrate in r only; independent midpoint quadrature of the original pair profile
      r=(np.arange(10000)+.5)*r0/10000
      quad=4*np.pi*np.sum(r*r*np.maximum(0,1-r*r/r0**2)**2)*r0/10000
      assert abs(quad-integral)<1e-10
      g=4*math.pi/L;w=lam*(3/4)**2;p0=4*math.pi*(r0/2)**3/(3*L**3)
      lower=g*w*p0/(g+w)
      upper=lam*integral/L**3
      assert 0<lower<=upper
      rows.append({'box_side':L,'two_scalar_zero_momentum_energy_upper_bound':upper,'two_scalar_energy_lower_bound':lower,'integral_check':float(quad)})
    # spectator E=|k|+Delta (not a relativistic mass shell); original Delta=3
    spectators=[{'abs_k':k,'energy':k+3,'invariant_E2_minus_k2':(k+3)**2-k*k} for k in (0,1,2,3,4,8)]
    return {'original_scalar_TT_rest_mass':0,'interaction_profile_integral':integral,'lambda':lam,'r0':r0,'two_scalar_bounds':rows,'spectator':spectators,'scope':'Extension of the V15 reference continuum Hamiltonian to periodic boxes of increasing physical side, fixed pair range and coupling. Not the graph-changing original Hamiltonian.'}
if __name__=='__main__':
    r={'matter_algebra':check(),'mass':mass()};(P/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2));print('PASS')
