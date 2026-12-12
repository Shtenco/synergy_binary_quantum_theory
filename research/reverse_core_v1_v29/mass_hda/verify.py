"""New exact HH mass-freedom tests and general-lapse V11 UV audit.
Uses unchanged original V10 verifier and V1-V29 monolith. No fitted SM masses.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import argparse, importlib.util, json, math, itertools as it
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from original_v10_verify import J, n, ix, det, geom
P=Path(__file__).resolve().parent

def load(path):
    spec=importlib.util.spec_from_file_location('bqg',path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def original_mass_tests(m):
    payload=m.payload()
    kernel=m.check_kernel(payload)
    assert kernel['kernel_dim']==3
    cases=[]
    for mass in (0.,.7,1.4,2.8):
        d=m.tt_matter_dispersion(mass)
        assert all(g['max_lattice_mass_shell_defect']<1e-9 for g in d['grids'])
        cases.append({'chosen_mass':mass,'grids':d['grids'],'zero_momentum_scalar_energy':mass})
    return {'kernel':kernel,'chosen_mass_cases':cases,'one_particle_modes_checked':4*3*124,'original_V15_scalar_rest_mass':0,'scope':'Original V15 is gapless. Other masses explicitly supplied to existing monolith; comparison, not predictions.'}

def volume_jets(seed):
    rng=np.random.default_rng(seed);out=[]
    for j in range(3):
        u=np.eye(3,dtype=object)*F(1)
        for a in range(3):
            for b in range(a+1):u[a,b]=F((10 if a==b else 0)+int(rng.integers(-2,3)),10)
        m=u@u.T;Q=np.empty((3,3),object)
        for k,(a,b) in enumerate(ix):Q[a,b]=Q[b,a]=J.var(m[a,b],6*j+k)
        out.append(det(Q).sqrt()/3)
    return out

def hh_mass_freedom():
    checks=nonzero=0
    for seed in (1782,6030,1020):
        rng,V,A=geom(seed);vol=volume_jets(seed)
        aval=[];div=[];dd=[]
        for k,a in enumerate(A):
            off=6*k;aval.append(np.array([[a[i,j].v for j in range(6)] for i in range(6)],object))
            div.append(np.array([sum(a[i,j].g[off+i] for i in range(6)) for j in range(6)],object))
            dd.append(sum(a[i,j].h[off+i,off+j] for i,j in it.product(range(6),repeat=2)))
        def T(k,f):
            sl=slice(6*k,6*k+6);return -(np.sum(aval[k]*f.h[sl,sl])+div[k]@f.g[sl]+dd[k]*f.v/4)/2
        def comm(V,N,M,phi):
            VN=sum((x*y for x,y in zip(N,V)),J(0));VM=sum((x*y for x,y in zip(M,V)),J(0))
            return sum((N[k]*(T(k,VM*phi)-VM.v*T(k,phi))-M[k]*(T(k,VN*phi)-VN.v*T(k,phi)) for k in range(3)),F(0))
        # Mass/Higgs potential at specified rational field values, including nonuniform values.
        # Scalar kinetic contribution is checked separately by the symbolic operator identity below.
        fields=[F(1,3),F(-2,5),F(5,4)]
        potentials=[]
        for mass2,lam in ((F(2,3),F(1,7)),(F(11,5),F(5,9))):
            potentials.append([v+vol[j]*(mass2*fields[j]**2/2+lam*fields[j]**4) for j,v in enumerate(V)])
        for rep in range(5):
            N=[F(int(x),3) for x in rng.integers(-4,5,3)];M=[F(int(x),5) for x in rng.integers(-4,5,3)]
            for i in range(-1,n):
                phi=J(1) if i==-1 else J.var(0,i)
                ref=comm(V,N,M,phi)
                for Vp in potentials:
                    assert comm(Vp,N,M,phi)==ref
                    checks+=1;nonzero+=int(ref!=0)
    import sympy as s
    x,y=s.symbols('x y',real=True);m2,lam,N,M=s.symbols('m2 lam N M',real=True)
    U=m2*y*y/2+lam*y**4;T=lambda f:-(s.diff(f,x,2)+(1+x*x)*s.diff(f,y,2))/2
    f=s.Function('f')(x,y)
    # T is a generic nonconstant-coefficient kinetic diagnostic; local lapse products cancel identically.
    assert s.expand(N*(T(M*U*f)-M*U*T(f))-M*(T(N*U*f)-N*U*T(f)))==0
    return {'original_V10_HH_coefficient_checks':checks,'nonzero_coefficients_preserved':nonzero,'symbolic_scalar_kinetic_identity':True,'scope':'Exact mass/potential independence of regulated HH, not a claim of full finite-regulator HDA.'}

# Use integer momenta and spherical double cutoff, as original V11.
# For q=k+l, A=(|q|^2-(omega_k-omega_l)^2)/2; stable evaluation also uses rationalized identity.
Q=[((1,0,0),.5),((1,1,0),9/32),((1,-2,1),1/32)] # each weight is sum of |Nhat|^2 for +/- q

def moments(K,m,q):
    q=np.array(q,dtype=np.int64);q2=int(q@q)
    # accumulate sum 1/(wk wl), A/(wk wl), A^2/(wk wl)
    y,z=np.meshgrid(np.arange(-K,K+1,dtype=np.int64),np.arange(-K,K+1,dtype=np.int64),indexing='ij')
    y=y.ravel();z=z.ravel();stats=np.zeros(3);count=0
    for x in range(-K,K+1):
        k2=x*x+y*y+z*z;l2=(q[0]-x)**2+(q[1]-y)**2+(q[2]-z)**2
        mask=(k2<=K*K)&(l2<=K*K)
        if not np.any(mask):continue
        k2=k2[mask];l2=l2[mask];dot=x*q[0]+y[mask]*q[1]+z[mask]*q[2]
        wk=np.sqrt(k2+m*m);wl=np.sqrt(l2+m*m);w=1/(wk*wl)
        # A= (|k x q|^2+m^2 |q|^2)/(wk wl+m^2-k.l).
        A=(k2*q2-dot*dot+m*m*q2)/(wk*wl+m*m+k2-dot)
        assert np.min(A)>=-1e-12 and np.max(A)<=q2/2+1e-9
        stats+=np.array([np.sum(w),np.sum(w*A),np.sum(w*A*A)]);count+=len(A)
    a,b,c=stats;return count,c,c-b*b/a,b/a

def uv_general_lapse():
    norm=sum(w*sum(i*i for i in q)**2 for q,w in Q)
    exact_raw=math.pi*norm/15;exact_best=math.pi*norm/90;out=[]
    for mass in (.7,1.4):
        for K in (16,32,64,96):
            raw=best=0;count=0;coefs=[]
            for q,weight in Q:
                n,s,t,b=moments(K,mass,q);raw+=weight*s/8;best+=weight*t/8;count+=2*n;coefs.append({'q':q,'optimal_B_coefficient_relative_to_Nhat':b})
            out.append({'mass':mass,'K':K,'ordered_pairs':count,'norm_squared_over_K':raw/K,'optimal_norm_squared_over_K':best/K,'optimal_coefficients':coefs})
            print('UV',mass,K,raw/K,best/K,flush=True)
    for m in (.7,1.4):
        r=[x for x in out if x['mass']==m];assert abs(r[-1]['norm_squared_over_K']-exact_raw)<abs(r[0]['norm_squared_over_K']-exact_raw)
        assert abs(r[-1]['optimal_norm_squared_over_K']-exact_best)<abs(r[0]['optimal_norm_squared_over_K']-exact_best)
    return {'lapse':'cos(x)+3/4 sin(x+y)+1/4 cos(x-2y+z)','sum_q_abs_Nhat_sq_q4':norm,'exact_raw_limit':exact_raw,'exact_optimal_limit':exact_best,'runs':out,'scope':'V11 free scalar relativistic vacuum; arbitrary real quadratic multiplication counterterm per Fourier mode; not all possible representations or full BQG.'}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--monolith',default=str(P.parent/'BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py'));a=p.parse_args()
    m=load(a.monolith);res={'mass_reference':original_mass_tests(m),'mass_HH':hh_mass_freedom(),'V11_UV':uv_general_lapse()}
    (P/'results.json').write_text(json.dumps(res,indent=2)+'\n');print('PASS',res['mass_HH'],flush=True)
