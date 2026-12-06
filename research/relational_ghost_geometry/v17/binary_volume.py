#!/usr/bin/env python3
"""V17 binary exchange derivation and charge checks, standalone NumPy.
No BQG physical dynamics or KKV closure is claimed.
"""
import itertools as it
import json
import math
from pathlib import Path
import numpy as np
I=np.eye(2,dtype=complex)
sigma=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
def kron(xs):
    a=np.array([[1]],complex)
    for b in xs:a=np.kron(a,b)
    return a
def local(n):return [[kron([p/2 if k==a else I for k in range(n)]) for p in sigma] for a in range(n)]
def perm(n,p):
    out=np.zeros((2**n,2**n),complex)
    for k,bits in enumerate(it.product(range(2),repeat=n)):
        j=0
        for q in p:j=2*j+bits[q]
        out[j,k]=1
    return out
def swap(n,a,b):
    p=list(range(n));p[a],p[b]=p[b],p[a];return perm(n,p)
def sign(p):return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
def triple(J,a,b,c):
    return sum(sign(p)*J[a][p[0]]@J[b][p[1]]@J[c][p[2]] for p in it.permutations(range(3)))
def exchange(n,a,b,c):
    A,B=swap(n,a,b),swap(n,b,c);return 1j/4*(A@B-B@A)
def sym(J):return sum((-1)**(r+1)*triple(J,*[a for a in range(4) if a!=r]) for r in range(4))/4
def absroot(T):
    e,U=np.linalg.eigh(T); e=np.where(abs(e)<1e-12,0,e);return (U*np.sqrt(abs(e)))@U.conj().T
def charge(J):
    tot=[sum(x[a] for x in J) for a in range(3)];return sum(x@x for x in tot)
def project(A,val):
    e,U=np.linalg.eigh(A);return U[:,abs(e-val)<1e-9]
def run():
    J=local(4);T=sym(J);Q=charge(J);V=absroot(T);T0=triple(J,0,1,2)
    errors={};errors['exchange_identity']=max(np.linalg.norm(triple(J,*p)-exchange(4,*p)) for p in it.combinations(range(4),3))
    errors['S4_orientation']=max(np.linalg.norm(perm(4,p)@T@perm(4,p).conj().T-sign(p)*T) for p in it.permutations(range(4)))
    errors['SU2_invariance']=max(np.linalg.norm(T@sum(x[a] for x in J)-sum(x[a] for x in J)@T) for a in range(3))
    G=project(Q,0);errors['Gauss_equivalence']=np.linalg.norm((T-T0)@G)
    errors['volume_Gauss_equivalence']=np.linalg.norm((V-absroot(T0))@G)
    X=[[J[f][a]-J[3][a] for a in range(3)] for f in range(3)]
    W=np.zeros_like(T)
    for p in it.permutations(range(3)):
        A=[X[f][p[f]] for f in range(3)]
        W+=sign(p)*sum(A[r[0]]@A[r[1]]@A[r[2]] for r in it.permutations(range(3)))/6
    errors['Weyl_difference_identity']=np.linalg.norm(W-4*T)
    rows=[]
    for j in (0,1,2):
        B=project(Q,j*(j+1));a=B.conj().T@T@B;b=B.conj().T@T0@B
        rows.append(dict(J=j,dimension=B.shape[1],symmetric_signed_spectrum=np.linalg.eigvalsh(a).tolist(),original_signed_spectrum=np.linalg.eigvalsh(b).tolist(),symmetric_norm=float(np.linalg.norm(a,2)),original_norm=float(np.linalg.norm(b,2))))
    errors['charged_zero']=max(r['symmetric_norm'] for r in rows[1:])
    n=5;L=local(n);groups=[[0,1],[2],[3],[4]];F=[[sum(L[i][a] for i in g) for a in range(3)] for g in groups]
    U=sym(F);Uex=np.zeros_like(U)
    for r in range(4):
        gs=[groups[f] for f in range(4) if f!=r]
        Uex+=(-1)**(r+1)*sum(exchange(n,*p) for p in it.product(*gs))/4
    errors['collective_exchange_identity']=np.linalg.norm(U-Uex)
    P=(np.eye(2**n)+swap(n,0,1))/2
    errors['collective_symmetry_preservation']=np.linalg.norm(U@P-P@U)
    hit=[]
    for s in (0,2):
        j=s/2;d=s+1;m=np.arange(j,-j-1,-1);jp=np.zeros((d,d),complex)
        for k in range(1,d):jp[k-1,k]=math.sqrt(j*(j+1)-m[k]*(m[k]+1))
        sm=[(jp+jp.T)/2,(jp-jp.T)/(2j),np.diag(m)]
        spins=[sm]+[[x/2 for x in sigma] for _ in range(3)];dims=[d,2,2,2]
        Fs=[[kron([p if a==f else np.eye(dims[a]) for a in range(4)]) for p in spins[f]] for f in range(4)]
        q=charge(Fs);b=project(q,.75);u=sym(Fs);a=b.conj().T@u@b
        f=1+.75/(1+j*(j+1)+3*.75)**2
        v=absroot(u);hit.append(dict(intermediate_spin=j,charge_half_dimension=b.shape[1],signed_spectrum=np.linalg.eigvalsh(a).tolist(),charged_volume_norm=float(np.linalg.norm(v@b,2)),bounded_deformation_factor=f,charged_volume_difference_norm=float((f-1)*np.linalg.norm(v@b,2))))
    assert max(errors.values())<1e-10,errors
    assert all(x['charged_volume_norm']>0 for x in hit)
    return dict(scope='Binary SU(2) exchange algebra and candidate volume; not selection by original BQG histories',checks={k:float(v) for k,v in errors.items()},max_error=float(max(errors.values())),charge_sectors=rows,one_hit_charged_sectors=hit)
if __name__=='__main__':
    r=run();s=json.dumps(r,indent=2)+'\n';Path(__file__).with_name('binary_volume_results.json').write_text(s);print(s)
