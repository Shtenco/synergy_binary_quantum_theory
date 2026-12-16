"""V15 finite torus test. Units hbar=1. No fitted parameters or Einstein evolution."""
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from itertools import product
import json
from math import pi

def lattice(n):
    shape=(3,3,n)
    sites=np.array(list(product(*[range(d) for d in shape])))
    R=len(sites)
    a=2*pi/(4*n)
    modes=np.array(list(product(*[2*pi*np.fft.fftfreq(d) for d in shape])))
    basis=np.zeros((6,3,3))
    for j,(x,y) in enumerate([(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]):
        basis[j,x,y]=basis[j,y,x]=1 if x==y else 1/np.sqrt(2)
    blocks=[]
    for m in modes:
        q=2*np.sin(m/2)/a
        w=np.linalg.norm(q)
        TT=np.zeros((6,6))
        if w>0:
            P=np.eye(3)-np.outer(q,q)/w**2
            for j,X in enumerate(basis):
                Y=P@X@P-P*np.trace(P@X)/2
                TT[:,j]=np.sum(basis*Y,axis=(1,2))
            assert np.linalg.norm(TT@TT-TT)<1e-12 and abs(np.trace(TT)-2)<1e-12
        M=w*np.eye(7)
        M[:6,:6]+=3*(np.eye(6)-TT)
        blocks.append(M)
    F=np.exp(1j*sites@modes.T)/np.sqrt(R)
    K=np.einsum('ip,pab,jp->iajb',F,blocks,F.conj(),optimize=True).reshape(7*R,7*R)
    assert np.linalg.norm(K.imag)<1e-10
    K=K.real
    K[abs(K)<1e-13]=0
    assert np.linalg.norm(K-K.T)<1e-10
    # Product state |0>+A*c_i|1> per logical register, individually normalized.
    c=np.kron(np.exp(2j*pi*sites[:,2]/n),[.5,-.5,0,0,0,0,0])
    omega=2*np.sin(pi/n)/a
    assert np.linalg.norm(K@c-omega*c)<1e-10
    return K,c,np.repeat(sites,7,axis=0),shape,a,omega

def test(n,lam):
    K,c,loc,shape,a,w=lattice(n)
    d=len(c)
    i,j=np.triu_indices(d,1)
    m=len(i)
    idx=np.full((d,d),-1,dtype=int)
    idx[i,j]=idx[j,i]=np.arange(m)
    dx=abs(loc[i]-loc[j])
    r2=np.sum(np.minimum(dx,np.array(shape)-dx)**2,axis=1)*a**2
    V=lam*np.maximum(1-r2/.45**2,0)**2
    # Symmetric two-particle sector with forbidden coincident logical indices.
    # Scatter the two orientations as a symmetric matrix, apply K on each leg.
    Ks=sp.csr_matrix(K)
    def action(x):
        x=x.reshape(-1)
        B=np.zeros((d,d),dtype=x.dtype)
        B[i,j]=B[j,i]=x
        C=Ks@B
        return C[i,j]+C[j,i]+V*x
    H=sp.linalg.LinearOperator((m,m),matvec=action,rmatvec=action,dtype=float)
    z=c[i]*c[j]
    H2z=action(action(z))
    # The same-site pair xx,yy enters <exp((Xxx+Xyy)/2)> at order A^2.
    probe=idx[0,1]
    s=np.tanh(.5)**2
    curvature=-s*H2z[probe].real
    # Independent first step using the excluded coincident terms.
    Hz=action(z)
    closed=(2*w+V)*z-K[i,j]*(c[i]**2+c[j]**2)
    assert np.max(abs(Hz-closed))<1e-10
    # Direction d/du=(d/dt-d/dz)/2. Interpolate total momentum 2k unwrapped.
    k=4
    modes=idx[7*np.arange(n),7*np.arange(n)+1]
    d2=-s/4*(H2z[modes]+4*k*Hz[modes]+4*k*k*z[modes]).real
    beta_u=-(w+k)*np.sin(-2*pi*np.arange(n)/n)/4
    Ric2=-2*(d2+beta_u**2)
    assert abs(np.mean(d2))<1e-9
    assert abs(np.mean(Ric2)+(w+k)**2/16)<1e-9
    assert abs(action(z)[probe].imag)<1e-11
    phase=np.exp(4j*pi*np.arange(n)/n)
    assert np.max(abs(H2z[modes]-phase*H2z[probe]))<1e-9
    assert abs(np.mean(H2z[modes]))<1e-9
    traj=expm_multiply(-1j*H,z,start=0,stop=pi/8,num=5,
                       traceA=-1j*((d-1)*np.trace(K)+sum(V)))
    assert np.max(abs(np.linalg.norm(traj,axis=1)-np.linalg.norm(z)))<1e-8
    assert np.max(abs(traj[:,modes]-traj[:,probe,None]*phase))<1e-9
    # Reference normalization b(t)/b(0). At z=0, u=t, physical k=4.
    b2=s*(traj[:,probe].real-z[probe].real)
    target=-( (pi/2)**2-1 )/16
    return dict(grid=list(shape),lambda_pair=lam,logical_registers=d,pairs=m,
                b2_uu_crest=round(float(d2[0]),10),
                mean_Ric_uu_second_order=round(float(np.mean(Ric2)),10),
                omega=round(float(w),10),b2_ddot_at_zero=round(float(curvature),10),
                b2_samples=[round(float(x),10) for x in b2],
                required_continuum_at_end=round(target,10))

if __name__=='__main__':
    print(json.dumps([test(n,lam) for n in (3,5,7) for lam in (0,.6)],indent=2))
