#!/usr/bin/env python3
"""Dependency-free checks for metric resolvent and the full TSCO comparison bound."""
import math
import numpy as np


def close(a, b, tol=2e-10):
    assert abs(a-b) <= tol*max(1.0, abs(a), abs(b)), (a,b)


def laplacian_cycle(n):
    L=np.zeros((n,n))
    for i in range(n):
        L[i,i]=2.0
        L[i,(i-1)%n]-=1.0
        L[i,(i+1)%n]-=1.0
    return L


def main():
    # M=(I+cL)^-1 is nonnegative, row stochastic, and infinity-norm 1.
    for n in (5, 11, 23):
        L=laplacian_cycle(n)
        c=.005*.2
        M=np.linalg.inv(np.eye(n)+c*L)
        assert np.min(M) > -1e-12
        assert np.max(np.abs(M@np.ones(n)-np.ones(n))) < 1e-12
        close(np.max(np.sum(np.abs(M),axis=1)),1.0)

    T,dt=300,.005
    h=T*dt/(T-1)
    r=math.exp(-h/2)
    Iinf=dt*r*1.85/(1-r)
    bmax=1+.3*Iinf
    close(r,.9974947821052172)
    close(Iinf,3.6830436001948623)
    close(bmax,2.1049130800584583)

    # Metric direct derivative interval over g in [0.5,2].
    Rlo=1-dt*(.8+3*.1*2.0**2)
    Rhi=1-dt*(.8+3*.1*.5**2)
    close(Rlo,.990)
    close(Rhi,.995625)

    # Inner-map derivatives with stopping count m in [1,15].
    lam=.05
    gmax=2.
    delta=.1*lam*dt
    qmax=.9+delta*gmax
    C=qmax**15
    B=1/(1-lam*dt*gmax)
    H=(1-C)*B
    Cg=max(m*delta*(.9+delta*gmax)**(m-1) for m in range(1,16))
    Bg=lam*dt*B**2
    Eg=Cg+(Cg*B+(1-C)*Bg)*bmax
    close(C,.2060627747781051)
    close(B,1.0005002501250624)
    close(H,.7943343924181039)
    close(Cg,9.690356057420044e-5)
    close(Bg,.0002502501876250781)
    close(Eg,.0007191894888304889)

    Q=1.9
    Smax=2*dt*lam
    Rmax=Rhi
    K=np.array([
        [C,.3*H,Eg],
        [dt*r*Q*C,r+dt*r*Q*.3*H,dt*r*Q*Eg],
        [Smax*C,Smax*.3*H,Rmax+Smax*Eg]
    ])
    eig=np.linalg.eigvals(K)
    rho=max(abs(eig))
    close(K[0,0],.2060627747781051)
    close(K[0,1],.23830031772543114)
    close(K[0,2],.0007191894888304889)
    close(K[1,0],.0019526921549591827)
    close(K[1,1],.999752963678516)
    close(K[1,2],6.815183743306644e-6)
    close(K[2,0],.00010303138738905255)
    close(K[2,1],.00011915015886271557)
    close(K[2,2],.9956253595947444)
    close(rho,1.0003390874155924)
    assert rho>1.0

    # Memory e-folding time is exactly 2 in source time units.
    tau=h/(-math.log(r))
    close(tau,2.0)
    print("PASS: metric resolvent, invariant bounds, 3x3 comparison matrix and spectral radius")


if __name__=="__main__":
    main()
