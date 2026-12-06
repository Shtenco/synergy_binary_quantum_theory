#!/usr/bin/env python3
"""Finite reference gates for BQG relational geometry (not physical gravity).
Requires Python 3 and NumPy. Run: python bqg_relational_gates.py
All quantum and metric readout models are explicitly assumed controls.
"""
import itertools
import json
import numpy as np

TOL = 1e-11
rng = np.random.default_rng(20261206)
results = {}

def check(name, residual, **info):
    residual = float(residual)
    results[name] = dict(passed=bool(residual < TOL), residual=residual, **info)
    assert residual < TOL, (name, residual)

def err(x):
    return np.max(np.abs(x))

def hadamard(q):
    n=2**q
    return np.array([[(-1)**((i&j).bit_count()) for j in range(n)] for i in range(n)], dtype=int)

# 1. Walsh geometry, pure-qubit overlaps, orientation, SIC tomography.
N=hadamard(2)[:,1:]/np.sqrt(3)
K=(4*np.eye(4)-np.ones((4,4)))/3
check('walsh_gram',err(N@N.T-K),rank=int(np.linalg.matrix_rank(N)))
for q in range(1,8):
    H=hadamard(q); D=H[:,1:]
    assert np.array_equal(D@D.T,(2**q)*np.eye(2**q,dtype=int)-1)
check('walsh_simplex_integer_q1_to_q7',0,dimensions=[2**q-1 for q in range(1,8)])
S=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
R=np.array([(np.eye(2)+np.einsum('i,ijk->jk',n,S))/2 for n in N])
P=np.einsum('aij,bji->ab',R,R)
check('qubit_overlap_gram',err(2*P-1-K))
res=[]
for a,b,c in itertools.permutations(range(4),3):
    B=np.trace(R[a]@R[b]@R[c]); det=np.linalg.det(N[[a,b,c]])
    res.extend([abs(B-1j*det/4),abs(abs(B)-1/(3*np.sqrt(3)))])
check('bargmann_orientation_all_ordered_triples',max(res),cases=24)
res=[]
for _ in range(1000):
    v=rng.normal(size=3); v=v/np.linalg.norm(v)*rng.random()**(1/3)
    rho=(np.eye(2)+np.einsum('i,ijk->jk',v,S))/2
    p=np.einsum('aij,ji->a',R,rho).real/2
    res.append(err(3*p@N-v)); assert min(p)>-TOL
check('sic_tomography',max(res),cases=1000)

# 2. C8 electric-flux / charge gauge completion on an oriented graph.
# B[e] = +1 at source, -1 at target. Gauss law m+B*l=0 mod 8.
n=8; z=np.exp(2j*np.pi/n)
# One link; all 8^3 possible assignments; local projector vs diagonal only.
assign=np.array(list(itertools.product(range(n),repeat=3)))
mA,mB,l=assign.T
GA=mA+l; GB=mB-l
mask=(GA%n==0)&(GB%n==0)
physical=assign[mask]
projector=np.mean(z**(GA[:,None]*np.arange(n)),axis=1)*np.mean(z**(GB[:,None]*np.arange(n)),axis=1)
check('local_C8_projector',err(projector-mask),physical_rank=int(sum(mask)),ambient_dim=len(assign))
assert len(physical)==8
assert sum((mA+mB)%n==0)==64
# S_d shifts (mA,mB,l) -> (mA+d,mB-d,l-d); commutes with local constraints.
for d in range(n):
    shifted=(assign+np.array([d,-d,-d]))%n
    assert np.array_equal((shifted[:,0]+shifted[:,2])%n,GA%n)
    assert np.array_equal((shifted[:,1]-shifted[:,2])%n,GB%n)
check('dressed_charge_transport',0,all_shifts=8,all_basis_states=512)
# Phase accessible to a fully dressed operator, not to reduced AB state.
a=(1,7,7); b=(7,1,1); res=[]
for phi in np.linspace(0,2*np.pi,129):
    psi=np.zeros((8,8,8),complex); psi[a]=1/np.sqrt(2); psi[b]=np.exp(1j*phi)/np.sqrt(2)
    AB=psi.reshape(64,8)@psi.reshape(64,8).conj().T
    target=np.zeros((64,64)); target[15,15]=target[57,57]=0.5
    X=2*np.real(np.conj(psi[a])*psi[b]); Y=2*np.imag(np.conj(psi[a])*psi[b])
    res.extend([err(AB-target),abs(X-np.cos(phi)),abs(Y-np.sin(phi))])
check('dressed_phase_and_invisible_marginals',max(res),phases=129,phase_qfi=1,local_qfi=0)
# Incidence matrix graph generalization: one tree, triangle, disconnected, parallel edge.
graphs=[(3,[(0,1),(1,2)],1),(3,[(0,1),(1,2),(2,0)],1),(4,[(0,1),(2,3)],2),(2,[(0,1),(0,1)],1)]
for v,edges,c in graphs:
    E=len(edges); B=np.zeros((v,E),int)
    for j,(u,w) in enumerate(edges): B[u,j]+=1; B[w,j]-=1
    flux=np.array(list(itertools.product(range(n),repeat=E)))
    charge=(-flux@B.T)%n
    _,counts=np.unique(charge,axis=0,return_counts=True)
    assert len(counts)==n**(v-c) and np.all(counts==n**(E-v+c))
check('graph_Gauss_law_flux_count',0,graphs=4)
# Finite relational history: |Psi> = sum_t |t> U^t|psi>/sqrt(8)
U=np.diag(z**np.arange(8)); initial=rng.normal(size=8)+1j*rng.normal(size=8); initial/=np.linalg.norm(initial)
history=np.array([np.linalg.matrix_power(U,t)@initial for t in range(8)])/np.sqrt(8)
check('cyclic_relational_history',err(np.roll(history@U.T,1,axis=0)-history),period=8)

# 3. Correlation / Walsh imaging of known linear response.
W=hadamard(3)[:,:6]
x=rng.normal(size=(1000,6))
Y=x@W.T
check('Walsh_six_channel_recovery',err(Y@W/8-x),cases=1000)
# Two independent masks (all 8*8 pairs); each acts on the same sample.
# E_r,s[r_i*s_j*(r.y)*(s.y)] = y_i*y_j.
raw=np.einsum('na,nb->ab',Y,Y)/len(Y)
second=W.T@raw@W/64
check('joint_mask_covariance',err(second-x.T@x/len(x)),mask_pairs=64)
# 4. Six tetrahedral edge directions; symmetric tensor in Frobenius basis.
D=np.array([[0,1,1],[1,0,1],[1,1,0],[1,-1,0],[1,0,-1],[0,1,-1]],float)/np.sqrt(2)
basis=[]
for i in range(3):
    A=np.zeros((3,3)); A[i,i]=1; basis.append(A)
for i,j in [(0,1),(0,2),(1,2)]:
    A=np.zeros((3,3)); A[i,j]=A[j,i]=1/np.sqrt(2); basis.append(A)
J=np.einsum('ei,kij,ej->ek',D,np.array(basis),D)
vals=np.linalg.eigvalsh(J.T@J)
check('metric_frame_singular_values_squared',err(vals-[.5,.5,1,1,1,2]),condition_number=float(np.linalg.cond(J)))
inv=np.linalg.inv(J); p=np.eye(6)-np.ones((6,6))/6
assert np.linalg.matrix_rank(p@J)==5
x=rng.normal(size=(2000,6)); y=x@J.T
check('metric_reconstruction',err(y@inv.T-x),cases=2000,full_rank=6,balanced_rank=5)
Cx=np.cov(x,rowvar=False); Cy=np.cov(y,rowvar=False)
check('metric_covariance_reconstruction',err(inv@Cy@inv.T-Cx))
# exact finite anisotropy control in declared coordinate representation
E=np.zeros((6,6)); E[:3,:3]=np.eye(3)-np.ones((3,3))/3
T=np.diag([0,0,0,1,1,1]); lE=1.1111917875584736; lT=1.0220278507464782
Cx=E/lE+T/lT; Cy=J@Cx@J.T
Qe=J@E@J.T/.5; Qt=J@T@J.T
ratio=2*(np.trace(Qe@Cy)/2)/(np.trace(Qt@Cy)/3)
check('optical_ratio_precursor_control',abs(ratio-lT/lE),ratio=float(ratio),physical_prediction=False)

# 4b. Intrinsic tetrahedron from face flux Gram (no metric as input).
# A=[a b c]; oriented dual F=[bxc cxa axb]/2; g=2 sqrt(det Q) Q^{-1}.
res=[]
for _ in range(1000):
    A=rng.normal(size=(3,3))
    if np.linalg.cond(A)>30: continue
    F=np.column_stack([np.cross(A[:,1],A[:,2]),np.cross(A[:,2],A[:,0]),np.cross(A[:,0],A[:,1])])/2
    Q=F.T@F; g=2*np.sqrt(np.linalg.det(Q))*np.linalg.inv(Q)
    res.append(err(g-A.T@A)/max(1,err(A.T@A)))
check('intrinsic_flux_gram_metric',max(res),cases=len(res))
# Four spin-1/2 Gauss singlet: exact two-dimensional recoupling control.
I=np.eye(2); zero=np.array([1.,0.]); onev=np.array([0.,1.])
sing=(np.kron(zero,onev)-np.kron(onev,zero))/np.sqrt(2)
t0=(np.kron(zero,onev)+np.kron(onev,zero))/np.sqrt(2)
tp=np.kron(zero,zero); tm=np.kron(onev,onev)
V=np.column_stack([np.kron(sing,sing),(np.kron(tp,tm)-np.kron(t0,t0)+np.kron(tm,tp))/np.sqrt(3)])
Jspin=np.empty((4,3,16,16),complex)
for site in range(4):
    for a in range(3):
        A=np.ones((1,1))
        for j in range(4): A=np.kron(A,S[a]/2 if j==site else I)
        Jspin[site,a]=A
check('four_spin_gauss_singlet',max(err(Jspin.sum(axis=0)@V),err(V.conj().T@V-np.eye(2))))
Aij=lambda i,j: sum(Jspin[i,a]@Jspin[j,a] for a in range(3))
A12=V.conj().T@Aij(0,1)@V; A13=V.conj().T@Aij(0,2)@V
Tfull=(Aij(0,1)@Aij(0,2)-Aij(0,2)@Aij(0,1))/1j
Tred=V.conj().T@Tfull@V
val,vec=np.linalg.eigh(Tred)
check('orientation_from_flux_commutator',err(val-[-np.sqrt(3)/4,np.sqrt(3)/4]),eigenvalues=val.tolist(),A12=A12.real.tolist(),A13=A13.real.tolist())
res=[]
for i in range(2):
    psi=V@vec[:,i]
    Q=np.array([[np.vdot(psi,Aij(j,k)@psi).real for k in range(3)] for j in range(3)])
    res.append(err(Q-(np.eye(3)-np.ones((3,3))/4)))
    g=2*np.sqrt(np.linalg.det(Q))*np.linalg.inv(Q)
    res.append(err(g-(np.eye(3)+np.ones((3,3)))))
    res.append(abs(np.linalg.det(Q)-.25)); res.append(abs(val[i]**2-3/16))
check('quantum_flux_mean_geometry_and_factorization_defect',max(res),det_mean_gram=.25,oriented_triple_squared=3/16,difference=1/16,relative_squared_defect=.25)

# 5. Dynamics cannot be inferred from equal-time vacuum correlations.
# Oscillator H_s=s*(p^2+w^2*q^2)/2; same ground-state covariance, different pole.
w=1.7; speeds=np.array([.5,1.,2.,4.]); C0=np.full(4,1/(2*w)); poles=speeds*w
assert len(np.unique(poles))==4
check('equal_time_dynamics_counterexample',err(C0-C0[0]),equal_time_covariance=float(C0[0]),distinct_poles=poles.tolist())
# 6. Spectral residue PSD and rank distinguish visible channels, not all particles.
v=np.array([1+0j,2j]); one=np.outer(v,v.conj())
V=np.array([[1.,0.],[0.,2.]])
two=V@V.T
assert np.linalg.matrix_rank(one)==1 and np.linalg.matrix_rank(two)==2
check('spectral_residue_rank_controls',max(0,-min(np.linalg.eigvalsh(one))),rank_one=1,rank_two=2)

output={'scope':'finite mathematical reference controls; no BQG physical projector, metric, photon, graviton or infoton derived','tolerance':TOL,'seed':20261206,'passed':sum(x['passed'] for x in results.values()),'total':len(results),'gates':results}
print(json.dumps(output,indent=2,ensure_ascii=False))
