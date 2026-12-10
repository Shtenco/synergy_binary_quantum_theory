#!/usr/bin/env python3
"""V50: strong shape gluing obstruction and equal-spin weak gluing code lift.
No full Hamiltonian, physical constraint solution or continuum result is claimed.
Run python verify_spin_geometry.py (numpy, scipy, sympy).
"""
from pathlib import Path
import itertools as it
import json, math
import numpy as np
from scipy.linalg import eigh_tridiagonal
from sympy import Rational, Matrix, diag, eye, sqrt, simplify, zeros, I
from sympy.physics.wigner import wigner_6j

# k=0,...,2j is the intermediate spin in the (12)(34) singlet coupling.
# Signs of offdiagonal entries of B are a real diagonal basis gauge.
def pair_exact(n):
    j=Rational(n,2); J=j*(j+1)
    a=diag(*[Rational(k*(k+1),2)-J for k in range(n+1)])
    b=diag(*[-Rational(k*(k+1),4) for k in range(n+1)])
    for k in range(1,n+1):
        b[k,k-1]=b[k-1,k]=Rational(k*((n+1)**2-k*k),4)/sqrt(4*k*k-1)
    c=-J*eye(n+1)-a-b
    return a,b,c

def recoupling_check(n):
    j=Rational(n,2); a,b,c=pair_exact(n); d=n+1
    # Racah recoupling, from original SU(2) pair-dot definition.
    u=Matrix(d,d,lambda k,l:sqrt((2*k+1)*(2*l+1))*wigner_6j(j,j,k,j,j,l))
    assert (u*u.T-eye(d)).applyfunc(simplify)==zeros(d)
    r=(u*a*u.T).applyfunc(simplify)
    assert all(simplify(r[k,k]-b[k,k])==0 for k in range(d))
    assert all(simplify(r[k,l]**2-b[k,l]**2)==0 for k in range(d) for l in range(d))
    assert (a+b+c+j*(j+1)*eye(d))==zeros(d)
    q=I*(a*b-b*a)
    assert q==q.H
    if n==1:assert q*q==Rational(3,16)*eye(d)
    return str(simplify(q.charpoly().as_expr())) if n<=4 else None

# Exact local commutator identity on a 3-node tensor product;
# two comparisons share the source node, not the remote endpoints.
def strong_check(n):
    from sympy import kronecker_product as kron
    a,b,c=pair_exact(n); d=n+1; i=eye(d)
    d1=kron(a,i,i)-kron(i,a,i)
    d2=kron(b,i,i)-kron(i,i,b)
    q=I*(a*b-b*a)
    assert (I*(d1*d2-d2*d1)-kron(q,i,i)).applyfunc(simplify)==zeros(d**3)
    # Numeric illustration; exact operator identity above is the proof.
    a1=np.array(d1,dtype=complex); b1=np.array(d2,dtype=complex)
    gram=a1@a1+b1@b1
    ev,U=np.linalg.eigh(gram); tol=1e-9*max(1,ev[-1]); Z=U[:,ev<tol]
    q1=np.array(kron(q,i,i),dtype=complex)
    return {'j':n/2,'three_node_dimension':d**3,'numerical_joint_kernel_dim':int(Z.shape[1]),'minimum_master_eigenvalue':float(ev[0]),'volume_operator_residual_on_kernel':float(np.linalg.norm(q1@Z))}

# For each equal j select the two extremal opposite orientations of Q=i[A,B].
# In the V46 code, every single-node marginal is I2/2 and every Q4-edge
# marginal is I4/4 in the encoded two-level system.  Therefore the exact
# shape master mean is 32 * 2 * sum_{p=A,B,C} Var_{rho}(p).
# All logical codewords share this mean.  No physical constraints are fitted.
def lift(n):
    j=n/2; J=j*(j+1); d=n+1; k=np.arange(d,dtype=float)
    aa=k*(k+1)/2-J; bb=-k*(k+1)/4
    off=k[1:]*((n+1)**2-k[1:]**2)/(4*np.sqrt(4*k[1:]**2-1))
    a=np.diag(aa); b=np.diag(bb)+np.diag(off,1)+np.diag(off,-1); c=-J*np.eye(d)-a-b
    # Q is unitarily equivalent to real tridiagonal with positive k*off.
    # Diagonal phase transformation p_k=i^k for Q lower diagonal +i*k*off.
    qe,qv=eigh_tridiagonal(np.zeros(d), k[1:]*off, select='i',select_range=(d-1,d-1))
    plus=(1j**k)*qv[:,0]; minus=plus.conj(); w=np.column_stack([plus,minus]); q=1j*(a@b-b@a); qmax=qe[0]
    orth=float(np.linalg.norm(w.conj().T@w-np.eye(2)))
    qerr=float(np.linalg.norm(q@w-w*np.array([qmax,-qmax]))/qmax)
    assert max(orth,qerr)<1e-10
    means=[]; variances=[]; offdiags=[]
    for o in (a,b,c):
        ow=o@w; comp=w.conj().T@ow
        m=float(np.trace(comp).real/2)
        v=float(np.sum(abs(ow)**2)/2-m*m)
        means.append(m/J);variances.append(v/J**2);offdiags.append(float(abs(comp[0,1])/J))
    # normalized by 96 comparisons and (j(j+1))^2.
    err=2*sum(variances)/3
    # regular tetrahedron Q_classical = 4/(3 sqrt(3)) * J^(3/2).
    qratio=qmax/(4/(3*math.sqrt(3))*J**1.5)
    return {'j':j,'local_dimension':d,'volume_eigenvalue':math.sqrt(qmax),'normalized_volume_to_classical':math.sqrt(qratio),'normalized_shape_mean':err,'normalized_shape_rms':math.sqrt(err),'normalized_pair_means':means,'normalized_pair_variances':variances,'normalized_pair_offdiagonals':offdiags,'orthogonality_defect':orth,'orientation_eigen_residual':qerr}

def code_check():
    # Reproduce all V46 local Pauli tests in integer arithmetic, including
    # independent witness at weight 4.  Local isometries preserve this KL
    # detection property for all operators on up to 3 full local spaces.
    vs=range(16); G=[]
    for p in it.permutations(range(4)):
        odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
        for t in vs:
            G.append((tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in vs),65535*odd))
    def orbit(s):return sorted({sum(1<<q[i] for i in vs if s>>i&1)^c for q,c in G})
    O=[orbit(s) for s in (1782,6030,1020)]; owner={s:i for i,o in enumerate(O) for s in o}
    assert list(map(len,O))==[96]*3 and len(owner)==288
    def comp(f,z):
        a=[[0]*3 for _ in range(3)]
        for j,o in enumerate(O):
            for s in o:
                i=owner.get(s^f)
                if i is not None:a[i][j]+=(-1)**((s&z).bit_count()%2)
        return a
    counts=[]
    for k in range(4):
        n=0
        for sites in it.combinations(vs,k):
            for labels in it.product('XYZ',repeat=k):
                f=sum(1<<v for v,p in zip(sites,labels) if p in 'XY'); z=sum(1<<v for v,p in zip(sites,labels) if p in 'YZ')
                a=comp(f,z);assert all(a[i][j]==(a[0][0] if i==j else 0) for i in range(3) for j in range(3));n+=1
        counts.append(n)
    wit=comp(0,sum(1<<v for v in (0,1,6,7))); assert wit==[[0,0,0],[0,32,0],[0,0,32]]
    edge_count=0
    for v in vs:
        for k in range(4):
            u=v^(1<<k)
            if u<=v:continue
            assert comp(0,(1<<v)|(1<<u))==[[0]*3 for _ in range(3)]
            edge_count+=1
    assert edge_count==32
    return {'orbit_sizes':list(map(len,O)),'weight_counts':counts,'weight_four_witness_numerator':wit,'edge_marginals_maximally_mixed':edge_count}

if __name__=='__main__':
    checks=[{'j':n/2,'Q_charpoly':recoupling_check(n)} for n in range(1,9)]
    strong=[strong_check(n) for n in range(1,5)]
    print('Exact recoupling checks:',len(checks),'strong commutator identities:',len(strong),flush=True)
    code=code_check();print('Code checks:',code,flush=True)
    ns=[1,2,3,4,6,8,10,16,20,32,40,64,100,128,200,256]
    scan=[lift(n) for n in ns]
    for r in scan:print('j=',r['j'],'relative M=',r['normalized_shape_mean'],'volume ratio=',r['normalized_volume_to_classical'],flush=True)
    tail=[r for r in scan if r['j']>=10]
    fit=np.polyfit(np.log([r['j'] for r in tail]),np.log([r['normalized_shape_mean'] for r in tail]),1)
    out={'scope':'Exact local operator identities; numerical equal-spin orientation code lift on Q4. No physical Hamiltonian kernel or continuum claim.', 'recoupling_exact_checks':checks,'strong_three_node_checks':strong,'code':code,'scan':scan,'numerical_loglog_slope_j_ge_10':float(fit[0]),'numerical_prefactor':float(math.exp(fit[1]))}
    Path(__file__).with_name('spin_geometry_results.json').write_text(json.dumps(out,indent=2)+'\n')
