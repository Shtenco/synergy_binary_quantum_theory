#!/usr/bin/env python3
"""V49: historical aligned V33 shape mismatch + V45 exchange + V46/48 information.
Exact rational calculations; eigenvalue/time scans explicitly numerical.
Requires sibling bqg_v48/verify_kernel_qfi.py; no physical H assumed.
"""
import contextlib,io,json,sys,math,itertools as it
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bqg_v48'))
with contextlib.redirect_stdout(io.StringIO()):
    import verify_kernel_qfi as q
V,R,T,D,L,edges,owner=q.V,q.R,q.T,q.D,q.L,q.edges,q.owner
n=len(R)
I=sp.eye(2); X=sp.Matrix([[0,1],[1,0]]); Z=sp.diag(1,-1)
ops=[-I/4-Z/2,-I/4+Z/4-sp.sqrt(3)*X/4,-I/4+Z/4+sp.sqrt(3)*X/4]
Medge=sum(((sp.kronecker_product(a,I)-sp.kronecker_product(I,a))**2 for a in ops),sp.zeros(4))
assert sp.simplify(Medge-(sp.Rational(3,2)*sp.eye(4)-sp.Rational(3,4)*(sp.kronecker_product(X,X)+sp.kronecker_product(Z,Z))))==sp.zeros(4)
M=48*sp.eye(n)-sp.Rational(3,2)*T
assert L.T*D*M*L/96==48*sp.eye(3)
Ts=sp.zeros(32)
for s in range(32):
    for j in range(1,5):
        f=1|(1<<j)
        if (s&f).bit_count()==1:Ts[s^f,s]+=1
ss=Ts.eigenvals(); assert max(float(e) for e in ss)==math.sqrt(6)
d=np.array(D.diagonal(),dtype=float).ravel(); A=np.sqrt(d)[:,None]*np.array(T,dtype=float)/np.sqrt(d)[None,:]
evals,U=eigh(A); assert np.allclose(A,A.T)
tmax=evals[-1]; ground=U[:,-1]; physical_L=np.sqrt(d)[:,None]*np.array(L,dtype=float)/np.sqrt(96)
overlap=float(np.linalg.norm(physical_L.T@ground)**2)
states=sorted(owner); idx={s:i for i,s in enumerate(states)}; rr=[];cc=[]
for s in states:
    for a,b in edges:
        f=(1<<a)|(1<<b)
        if (s&f).bit_count()==1:rr.append(idx[s^f]);cc.append(idx[s])
full=coo_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(states),len(states))).tocsr()
fullmax=eigsh(full,k=2,which='LA',tol=1e-11,v0=np.ones(len(states)),return_eigenvectors=False); fullmax.sort(); assert abs(fullmax[-1]-tmax)<1e-8
# Exact commutator derivatives using only the 72 orbit sector and true open powers of T.
def diagonal_form(fn):return sp.diag(*(sum(fn(s) for s in o) for o in R))
def z(s,v):return 1-2*((s>>v)&1)
TL=[L]
for _ in range(4):TL.append(T*TL[-1])
def deriv(F,k):return sp.I**k*sum(((-1)**j*sp.binomial(k,j)*TL[k-j].T*F*TL[j] for j in range(k+1)),sp.zeros(3))/96
def scalar(M):return M==M[0,0]*sp.eye(3)
def mat(M):return [[str(x) for x in row] for row in M.tolist()]
local={}
for distance,b in [(1,1),(2,3),(3,7),(4,15)]:
    F=diagonal_form(lambda s:z(s,0)*z(s,b)); ds=[deriv(F,k) for k in range(5)]
    assert scalar(ds[0]); assert ds[1]==sp.zeros(3)
    local[str(distance)]={'initial':mat(ds[0]),'first_nonscalar_order':next((k for k,m in enumerate(ds) if not scalar(m)),None),'second_derivative':mat(ds[2]),'fourth_derivative':mat(ds[4])}
# Global Bures eigenvalue of staggered unit Walsh mode: <(sum q_i Z_i)^2>/64.
qsign=[(-1)**v.bit_count() for v in V]
Fstag=diagonal_form(lambda s:sum(qsign[v]*z(s,v) for v in V)**2)
assert L.T*Fstag*L==sp.zeros(3)
coeff=TL[1].T*Fstag*TL[1]/(96*64)
walsh={}
for w in range(5):
    a=(1<<w)-1; ch=[(-1)**((a&v).bit_count()) for v in V]
    F=diagonal_form(lambda s:sum(ch[v]*z(s,v) for v in V)**2)
    walsh[str(w)]={'initial':mat(deriv(F,0)/64),'second_derivative':mat(deriv(F,2)/64)}
num={}; F1=np.array(diagonal_form(lambda s:z(s,0)*z(s,1)).diagonal(),dtype=float).ravel()/d; Fs=np.array(Fstag.diagonal(),dtype=float).ravel()/d/64
for t in [0.,.001,.01,.05,.1,.2,.5,1.]:
    W=U@(np.exp(-1j*t*evals)[:,None]*(U.T@physical_L)); E=W.conj().T@(F1[:,None]*W); ev=np.linalg.eigvalsh(E); B=W.conj().T@(Fs[:,None]*W); sv=np.linalg.eigvalsh(B)
    num[str(t)]={'nearest_ZZ_spectral_diameter':float(ev[-1]-ev[0]),'staggered_bures_min':float(sv[0]),'staggered_bures_max':float(sv[-1]),'exchange_compression_norm':float(np.linalg.norm(W.conj().T@A@W))}
stars=[sum(1<<(v^(1<<j)) for j in range(4)) for v in V]
selected=[i for i,o in enumerate(R) if all((o[0]&m) not in (0,m) for m in stars)]
B=sp.eye(n)[:,selected]; K=B*sp.Matrix.hstack(*(T*B).nullspace()); assert K.cols==3
assert M*K==48*K
H=K.T*D*K; F1e=diagonal_form(lambda s:z(s,0)*z(s,1)); J=K.T*F1e*K; spec=(H.inv()*J).eigenvals(); assert len(spec)==3
result={'scope':'Exact finite aligned all-half Q4 shape and exchange candidate; not full graph-changing physical constraint.', 'shape':{'identity':'M_shape=48 I-3 T/2','star_exchange_spectrum':{str(k):v for k,v in ss.items()},'analytic_lower_bound':'48-12*sqrt(6)','analytic_lower_bound_numeric':float(48-12*sp.sqrt(6)), 'code_and_joint_kernel_shape_energy':48,'numeric_ground_energy_balanced':float(48-1.5*tmax),'numeric_ground_gap_invariant':float(1.5*(evals[-1]-evals[-2])),'numeric_top_T_eigenvalue':float(tmax),'full_balanced_top_T_eigenvalue':float(fullmax[-1]),'full_balanced_top_T_gap':float(fullmax[-1]-fullmax[-2]),'ground_overlap_code':overlap},'local_dynamics':local,'staggered_metric':{'t_squared_coefficient':mat(coeff),'eigenvalues':{str(k):v for k,v in coeff.eigenvals().items()},'positive_definite':bool(coeff.is_positive_definite)},'walsh_metric_derivatives':walsh,'numerical_time_scan':num,'joint_kernel':{'dimension':K.cols,'shape_energy':48,'nearest_ZZ_spectrum':{str(k):v for k,v in spec.items()}},'status':'PASS'}
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
