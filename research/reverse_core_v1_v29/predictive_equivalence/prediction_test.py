#!/usr/bin/env python3
"""Out-of-sample V18 HH response, all-state microscopic mixed-loop predictions,
V27 flat-jet ambiguity and V15 dispersion. No physical-HDA equivalence assumed.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[key]='1'
import hashlib, itertools as it, json, math
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, expm
P=Path(__file__).resolve().parent
for f,expected in [('micro_matrices.npz','8cdc3107d44eeb16e13fcf614450653267700c8632afe973a379498ae0af9716'),('flux_metric.npz','efe13d2d0dea2ca8ae8b7ff4619d4d42f59281bac38912ad359fefa1063a3db9')]:
    assert hashlib.sha256((P/f).read_bytes()).hexdigest()==expected
z=np.load(P/'micro_matrices.npz'); raw=z['raw_integer']; gram=z['gram_diagonal']; H=z['H']; Q=np.load(P/'flux_metric.npz')['Q']; d=H.shape[-1]
assert np.allclose(H,2*np.sqrt(2)*(raw+raw.transpose(0,2,1))/np.sqrt(gram[:,None]*gram[None,:]))
assert np.allclose(H,H.transpose(0,2,1))
zero=(0,0,0)
coords=np.array([[0,0,0],[.9,0,.3],[0,1.1,.4],[.3,.4,1.2],[1.2,.8,.6]]) # Original V18 chart, not derived.
# Frozen test design: different lapse frequencies and coefficients from V18 route_metric.py.
# Test entire 140-dimensional input fibre, including inactive sectors.
# Constants and cosines only; phases fixed before numerical tests, no optimization.
def poly(c,terms):
    f={zero:complex(c)}
    for k,amp,phase in terms:
        f[k]=amp*np.exp(1j*phase)/2; f[tuple(-i for i in k)]=np.conj(f[k])
    return f
pairs=[
    (poly(.7,[((2,1,0),.32,.2),((0,0,2),.17,-.9)]),poly(1.4,[((1,-2,1),.28,.7),((0,1,0),.23,-.2)])),
    (poly(1.3,[((1,2,-1),.21,-.6),((2,0,0),.35,.5)]),poly(.6,[((0,2,1),.24,.4),((1,0,-2),.39,-.7)])),
    (poly(.8,[((0,1,2),.29,1.1),((1,-1,0),.33,.8)]),poly(1.1,[((2,0,1),.41,-1.2),((0,2,-1),.14,.3)])),
    (poly(1.,[]),poly(.9,[((2,-1,0),.42,.3),((0,1,-2),.31,-.4)]))]
carriers=[(3,7,-4),(-6,2,5),(8,-3,1)]
epsilons=[1/32,1/256,1/2048,1/16384]
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def add(D,k,M):
    if k in D: D[k]+=M
    else:D[k]=M.copy()
def norm(D):return math.sqrt(sum(float(np.vdot(a,a).real) for a in D.values()))
@lru_cache(None)
def omega(k):
    k=np.array(k); A=np.einsum('a,b,abij->ij',k,k,Q,optimize=True)
    w,v=eigh(A); assert w[0]>-1e-8
    return (v*np.sqrt(np.maximum(w,0)))@v.T

def coeff(F,e,scaled):return {k:a*(e if scaled and k!=zero else 1.) for k,a in F.items()}
def geometry(F):
    return np.einsum('v,vij->ij',np.array([sum(a*np.exp(1j*np.dot(k,y)) for k,a in F.items()).real for y in coords]),H)
# Laurent coefficients in e for the transfer matrix from k to k+s. No fitting to data.
def kernel(F,k,s,scaled,geo=True):
    out={}
    if s in F:
        power=0 if scaled and s!=zero else -1
        out[power]=F[s]*(omega(k)+omega(plus(k,s)))/2
    if s==zero and geo:
        if scaled:
            add(out,0,geometry({zero:F[zero]}).astype(complex))
            add(out,1,geometry({k:a for k,a in F.items() if k!=zero}).astype(complex))
        else:add(out,0,geometry(F).astype(complex))
    return out

def comm_coeff(N,M,k,scaled,geo=True):
    out={}
    for s,r in it.product(N,M):
        t=plus(s,r)
        ns=kernel(N,k,s,scaled,geo); mr=kernel(M,k,r,scaled,geo)
        nsr=kernel(N,plus(k,r),s,scaled,geo); mrs=kernel(M,plus(k,s),r,scaled,geo)
        for a,b in it.product(nsr,mr):add(out,(a+b,t),nsr[a]@mr[b])
        for a,b in it.product(mrs,ns):add(out,(a+b,t),-mrs[a]@ns[b])
    return out

def target_coeff(N,M,k,scaled):
    # Independent prediction: minus the symmetrically ordered spatial shift, using Q.
    # V18 uses commutator + D as residual, D has negative sign.
    out={}
    for s,r in it.product(N,M):
        t=plus(s,r); p=np.array(k)+np.array(t)/2; w=np.array(r)-np.array(s)
        a=-2+(int(s!=zero)+int(r!=zero) if scaled else 0)
        add(out,(a,t),N[s]*M[r]*np.einsum('a,b,abij->ij',p,w,Q,optimize=True))
    return out

def evaluate(C,e):
    out={}
    for (a,k),v in C.items():add(out,k,v*e**a)
    return out

def sub(A,B):
    out={k:v.copy() for k,v in A.items()}
    for k,v in B.items():add(out,k,-v)
    return out

def coeff_order(C,a):return {k:v for (b,k),v in C.items() if a==b}
# Independently evaluate full actual transfer matrices at finite e and multiply.
def direct(N,M,k,e,scaled,geo=True):
    F=coeff(N,e,scaled); G=coeff(M,e,scaled); hn=geometry(F);hm=geometry(G)
    def tr(A,h,k,s):
        V=A[s]*(omega(k)+omega(plus(k,s)))/(2*e)
        return V+h if geo and s==zero else V
    out={}
    for s,r in it.product(F,G):
        add(out,plus(s,r),tr(F,hn,plus(k,r),s)@tr(G,hm,k,r)-tr(G,hm,plus(k,s),r)@tr(F,hn,k,s))
    return out

hh=[]
for mode in ['near_constant','fixed_profile']:
    scaled=mode=='near_constant'
    for i,(N,M) in enumerate(pairs):
        for k in carriers:
            act=comm_coeff(N,M,k,scaled); pred=target_coeff(N,M,k,scaled); res=sub(act,pred)
            lead=-1 if scaled else -2
            leading_relative=norm(coeff_order(res,lead))/norm(coeff_order(pred,lead))
            row={'mode':mode,'pair':i+1,'carrier':k,'leading_relative_defect':leading_relative,'samples':[]}
            if scaled:
                assert leading_relative<1e-10
            for e in epsilons:
                actual=direct(N,M,k,e,scaled)
                target=evaluate(pred,e); residual=sub(actual,target)
                regression=norm(sub(actual,evaluate(act,e)))/norm(target)
                # For scaled case analytic residual polynomial e^0 R0+e R1+e^2 R2.
                # Include numerical remnants of cancelling negative-order coefficients too.
                bound=sum(e**a*norm(coeff_order(res,a)) for a in range(-2,3))/norm(target)
                r=norm(residual)/norm(target)
                assert regression<1e-8 and r<=bound+1e-8
                row['samples'].append({'epsilon':e,'relative_defect':r,'coefficient_prediction_error':regression,'triangle_bound':bound})
            hh.append(row)
    print('HH',mode,'cases',len(pairs)*len(carriers),flush=True)
# Independent exact modular multiplication of rational V18 matrices through third order.
# Suppress one common scalar (-i*2sqrt(2)/hbar); restored in numeric run.
prime=1000003
A=((raw+raw.transpose(0,2,1))*np.array([pow(int(x),-1,prime) for x in gram],dtype=np.int64)[:,None])%prime
I=np.eye(d,dtype=np.int64)
def cm(a,b):return (a@b-b@a)%prime
def mult(a,b):return [sum((a[i]@b[n-i])%prime for i in range(n+1))%prime for n in range(4)]
# Correct potential int64 overflow in taylor: multiply after modular reduction.
def taylor(a):
    aa=(a@a)%prime; aaa=(aa@a)%prime
    return [I,a,aa*pow(2,-1,prime)%prime,aaa*pow(6,-1,prime)%prime]
loops=[]; exact=0; scale=max(np.linalg.norm(h,2) for h in H); X=-1j*H/scale; ident=np.eye(d)
for i,j in it.combinations(range(5),2):
    a,b=A[i],A[j]; c=cm(a,b); c3=cm((a+b)%prime,c)*pow(2,-1,prime)%prime
    product=mult(mult(mult(taylor(a),taylor(b)),taylor((-a)%prime)),taylor((-b)%prime))
    for p,t in zip(product,[I,np.zeros_like(I),c,c3]):assert np.array_equal(p,t);exact+=1
    x,y=X[i],X[j]; cc=x@y-y@x; ccc=((x+y)@cc-cc@(x+y))/2
    row={'pair':[i,j],'exact_coefficients':4,'samples':[]}
    for h in [1/2,1/4,1/8,1/16,1/32]:
        u,v=expm(h*x),expm(h*y); observed=u@v@u.conj().T@v.conj().T
        second=ident+h*h*cc;third=second+h**3*ccc
        den=np.linalg.norm(h*h*cc); err2=np.linalg.norm(observed-second)/den;err3=np.linalg.norm(observed-third)/den
        row['samples'].append({'h':h,'second_relative_error':float(err2),'third_relative_error':float(err3)})
    loops.append(row)
print('mixed loop exact coefficients',exact,flush=True)
# V27 all-jet ambiguity: same original generators, same axes and equal-clock line,
# same full Taylor expansion at origin, same HDA by conjugation, different finite readout
# if the original observables are held fixed. This is a control, not an observed physical alternative.
t=np.array([1.,.5,.25,0.,0.]); f=t[0]*t[1]*(t[0]-t[1])*math.exp(-1/np.dot(t,t))
W=expm(np.einsum('i,ijk->jk',t,X));Wp=W@expm(f*X[2]); prob=np.abs(W)**2; probp=np.abs(Wp)**2
TV=.5*np.sum(np.abs(prob-probp),axis=0); j=int(np.argmax(TV)); i=int(np.argmax(np.abs(prob[:,j]-probp[:,j])))
amb={'dimensionless_clock':t.tolist(),'flat_bump':f,'common_norm_scale':float(scale),'unitarity_max_defect':float(max(np.linalg.norm(W.conj().T@W-ident),np.linalg.norm(Wp.conj().T@Wp-ident))), 'fixed_readout_input_basis':j,'output_basis':i,'maximum_column_total_variation':float(TV[j]),'probability_W':float(prob[i,j]),'probability_W_alt':float(probp[i,j]),'max_all_matrix_probability_difference':float(np.max(np.abs(prob-probp)))}
# Exact scalar invariant-sector witness for the independently defined route shift.
# Reconstruct the 1D singlet mask from V18's original enumeration; no rounding proof.
from fractions import Fraction as F
vertices=tuple(range(5)); edges=list(it.combinations(vertices,2)); index=0
for mask in range(1<<len(edges)):
    neigh=[tuple(w for w in vertices if w!=v and mask>>edges.index(tuple(sorted((v,w))))&1) for v in vertices]
    degree=list(map(len,neigh))
    if any(x not in (0,2,4) for x in degree):continue
    dim=2**degree.count(4)
    if index==4:
        assert dim==1 and max(degree)==2;break
    index+=dim
else:raise AssertionError('mask not found')
q=[[F(0) for b in range(3)] for a in range(3)]
for v in vertices:
    legs=[w for w in vertices if w!=v][:3]
    for a,b in it.product(range(3),repeat=2):
        if legs[a] in neigh[v] and legs[b] in neigh[v]:q[a][b]+=F(3 if a==b else -3,20) # singlet J1.J2 = -3/4, average 1/5
assert q==[[F(9,20),F(-3,20),F(0)],[F(-3,20),F(3,20),F(0)],[F(0),F(0),F(0)]]
col=Q[:,:,:,4].copy();col[:,:,4]=0
assert np.max(np.abs(col))<1e-13 and np.allclose(Q[:,:,4,4],np.array(q,dtype=float))
# k=0, s=e1, r=e2: relative defect for coefficient of cos(x1), cos(x2) at s+r.
# Difference for exponentials = (6+3sqrt(2)-3sqrt(6))/80; cos pair multiplies it by 1/4.
from sympy import sqrt, Rational, simplify
C=(6+3*sqrt(2)-3*sqrt(6))/80
assert simplify(C-(Rational(6,80)+sqrt(Rational(6,20))*(sqrt(Rational(3,20))-sqrt(Rational(9,20)))/4))==0
assert C>0
N=poly(0,[((1,0,0),1,0)]); M=poly(0,[((0,1,0),1,0)])
pred=target_coeff(N,M,zero,False); actual=comm_coeff(N,M,zero,False,geo=False)
actual_elem=sub(actual,pred)[(-2,(1,1,0))][4,4]
assert abs(actual_elem-float(C)/4)<1e-12
witness={'basis_index_zero_based':4,'mask':mask,'active_edges':[list(e) for i,e in enumerate(edges) if mask>>i&1],'metric':[[str(x) for x in row] for row in q],'lapses':['cos(x1)','cos(x2)'],'input_wavevector':[0,0,0],'output_wavevector':[1,1,0],'exact_scaled_residual':'(6+3*sqrt(2)-3*sqrt(6))/320','scaled_residual':float(C)/4,'relative_defect_single_coefficient':float(C/(Rational(3,20))),'numeric_independent_residual':float(actual_elem.real)}
print('exact route witness',witness,flush=True)
# V15 lattice dispersion prediction, with a chosen demonstration frequency and published bound.
# If only gravity has this axis dispersion and photons have speed c, then v_g/c=cos(pi*a/lambda).
# V15 spacing is a regulator, not a derived physical length. Conditional test only.
c=299792458.;lower=3e-15;fraction=(2/math.pi)*math.asin(math.sqrt(lower/2));freq=100.
disp={'GW170817_published_fractional_speed_interval':[-3e-15,7e-16], 'common_cone_reference_fractional_speed_difference':0.,'conditional_axis_a_over_lambda_upper':fraction,'illustrative_frequency_Hz':freq,'conditional_spacing_m':fraction*c/freq,'source':'https://arxiv.org/abs/1710.05834','scope':'If V15 axis dispersion is physical and photons are luminal; not a derived lattice spacing or photon dynamics. V15 takes a->0.'}
result={'scope':'Original archived V18 finite local Euclidean carrier and chosen V18 route extension; not the full physical graph-changing Lorentzian dynamics. Tests include the full 140-dimensional input fibre. No fitting or changes to archived H or Q. All-jet ambiguity is a mathematical control.','hh':hh,'exact_route_witness':witness,'loop_exact_coefficients':exact,'loop':loops,'ambiguity':amb,'observational_consistency':disp}
(P/'results.json').write_text(json.dumps(result,indent=2));print(json.dumps({'ambiguity':amb,'observational_consistency':disp},indent=2),flush=True)
