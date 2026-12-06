#!/usr/bin/env python3
"""Finite route projection and F/R phase-uniform tests. Exact route identities, float history bounds."""
import json,itertools as it
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
I=np.eye(2,dtype=np.int64); X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);I4=np.eye(4,dtype=np.int64)
X1=np.kron(X,I);X2=np.kron(I,X);Z1=np.kron(Z,I);Z2=np.kron(I,Z);A=X1+X2
S=np.zeros((4,4),dtype=np.int64);g=[0,1,3,2]
for i in range(4):S[g[(i+1)%4],g[i]]=1
# All these matrices are dyadic rational or integer; use scaled integer checks.
M=I4-X1@X2;L=2*I4-A
assert np.array_equal(M@M,2*M) and np.trace(M)==4
assert np.array_equal(A@M,0*M) and np.array_equal(S@S@M,-M)
U=X1;V=Z1@Z2
assert np.array_equal(U@M,M@U) and np.array_equal(V@M,M@V)
assert np.array_equal((U@V+V@U)@M,0*M)
assert np.array_equal(U@U@M,M) and np.array_equal(V@V@M,M)
assert np.array_equal((U@V@U@V)@M,-M)
G=(I4+X1)@(I4+X2)
assert np.array_equal(G@G,4*G) and np.trace(G)==4 and np.array_equal(L@G,0*G)
assert np.array_equal(S+S.T,A)
assert np.array_equal(sum(np.linalg.matrix_power(S,k) for k in range(4)),G)
# Commutant dimension of A and S via eigenvalue multiplicities; exact rank computed as rational.
from sympy import Matrix,eye,kronecker_product
commA=kronecker_product(eye(4),Matrix(A))-kronecker_product(Matrix(A.T),eye(4))
commS=kronecker_product(eye(4),Matrix(S))-kronecker_product(Matrix(S.T),eye(4))
assert 16-commA.rank()==6 and 16-commS.rank()==4
# Exact matrix-algebra dimension of compressed Weyl basis; no physical projector assumed.
weyl=[np.linalg.matrix_power(X1,a)@np.linalg.matrix_power(X2,b)@np.linalg.matrix_power(Z1,c)@np.linalg.matrix_power(Z2,d) for a,b,c,d in it.product(range(2),repeat=4)]
rank_mid=Matrix(np.column_stack([(M@W@M).ravel() for W in weyl])).rank();rank_avg=Matrix(np.column_stack([(G@W@G).ravel() for W in weyl])).rank()
assert rank_mid==4 and rank_avg==1
route={'A_spectrum':[2,0,0,-2],'positive_L_spectrum':[0,2,2,4],'middle_projector_rank':2,'middle_compressed_Weyl_algebra_dimension':rank_mid,'middle_logical_mixed_loop':'-I','active_shift_mid_square':'-I','active_shift_commutant_dimension':4,'adjacency_commutant_dimension':6,'untwisted_active_average_rank':1,'averaged_Weyl_algebra_dimension':rank_avg,'middle_is_positive_L_kernel':False}
rows=[];grams=[]
for i in range(5):
    with np.load(HERE/f'node{i}_history_grams.npz') as z:
        f,r,c=z['FF'],z['RR'],z['FR'];grams.append(z['EGram'].copy());G=f+r;D=f-r;C=(c-c.conj().T)/(2j);H=(c+c.conj().T)/2
    w,U=np.linalg.eigh(G);B=(U/np.sqrt(w))@U.conj().T
    J=np.block([[f,c],[c.conj().T,r]]);ej=np.linalg.eigvalsh(J)
    lo=min(np.linalg.eigvalsh(G+2*H)[0],np.linalg.eigvalsh(G-2*H)[0])-2*np.linalg.norm(C,2)
    ys=np.array([[0,-1j],[1j,0]]);Y=np.ones((1,1),complex)
    for v in range(5):Y=np.kron(Y,ys if v==i else np.eye(2))
    rho=[]
    for sign in (1,-1):
        s=(np.eye(32)+sign*Y)/32
        rho.append(np.array([[np.trace(B@f@B@s),np.trace(B@c.conj().T@B@s)],[np.trace(B@c@B@s),np.trace(B@r@B@s)]]))
    assert max(abs(np.trace(a)-1) for a in rho)<1e-12
    delta=float(np.sum(abs(np.linalg.eigvalsh(rho[0]-rho[1])))/2)
    rows.append({'node':i,'joint_min':float(ej[0]),'joint_max':float(ej[-1]),'joint_rank_1e_10':int(sum(ej>1e-10)),'phase_odd_opnorm':float(np.linalg.norm(C,2)),'phase_even_minmax':np.linalg.eigvalsh(H)[[0,-1]].tolist(),'F_trace':float(np.trace(f).real),'R_trace':float(np.trace(r).real),'uniform_phase_min_lower_bound_numeric':float(lo),'whitened_phase_odd_opnorm':float(np.linalg.norm(B@C@B,2)),'whitened_phase_even_minmax':np.linalg.eigvalsh(B@H@B)[[0,-1]].tolist(),'whitened_rate_minmax':np.linalg.eigvalsh(B@D@B)[[0,-1]].tolist(),'whitened_channel_source_orientation_trace_distance':delta})
base=HERE.parent/('bqg_v5' if (HERE.parent/'bqg_v5').exists() else 'v5');old=json.loads((base/'full_results.json').read_text());ref=np.array(old['gram_real'])+1j*np.array(old['gram_imag']);err=float(np.max(abs(sum(grams)-ref)));assert err<1e-9
out={'scope':'Exact finite route projection algebra; numerical first-shell F/R Gram bounds on local transcription, not certified primary errors or physical history measure','route':route,'nodes':rows,'all_node_V5_gram_max_difference':err}
(HERE/'projector_phase_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
