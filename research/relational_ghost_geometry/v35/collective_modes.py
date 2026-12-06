#!/usr/bin/env python3
"""V35: actual V20/V22 return Gram audit. No physical time generator or particle pole."""
import itertools as it, json, hashlib
from pathlib import Path
import numpy as np
P={ 'I':np.eye(2,dtype=complex),'X':np.array([[0,1],[1,0]],complex),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1.,-1.]).astype(complex)}
def kron(ws):
    a=np.ones((1,1),complex)
    for w in ws:a=np.kron(a,P[w])
    return a
def norm(x):return float(np.linalg.norm(x))
def cmat(x):return [[[float(z.real),float(z.imag)] for z in r] for r in x]
def density(a):return np.outer(a,a.conj())
def td(a,b):return float(np.sum(np.abs(np.linalg.eigvalsh((a-b+(a-b).conj().T)/2)))/2)
def audit(root):
    words=[''.join(w) for w in it.product('IXYZ',repeat=5)]; mats=np.array([kron(w) for w in words]); weights=np.array([sum(c!='I' for c in w) for w in words]); full=mats.reshape(1024,-1).conj()
    a=np.array([1,1j])/np.sqrt(2); b=a.conj();u=a;v=b
    for _ in range(4):u=np.kron(u,a);v=np.kron(v,b)
    W=np.stack([u,v],axis=1); Pc=W@W.conj().T; plus=(u+v)/np.sqrt(2);minus=(u-v)/np.sqrt(2)
    rho_diff=density(plus)-density(minus); contrast=np.einsum('aij,ji->a',mats,rho_diff)
    assert max(abs(contrast[weights<5]))<1e-12
    assert abs(np.vdot(plus,kron('ZZZZZ')@plus)-1)<1e-12
    assert abs(np.vdot(minus,kron('ZZZZZ')@minus)+1)<1e-12
    assert abs(np.vdot(plus,kron('XXXXX')@plus))<1e-12
    assert norm(W.conj().T@kron('YIIII')@W-P['Z'])<1e-12
    # Five-qubit perfect stabilizer code: comparator, NOT a BQG selected state.
    gens=[kron(w) for w in ['XZZXI','IXZZX','XIXZZ','ZXIXZ']];Q=np.eye(32,dtype=complex)
    for g in gens:Q=Q@(np.eye(32)+g)/2
    e,V=np.linalg.eigh(Q);W5=V[:,e>.5];assert W5.shape==(32,2)
    low=np.array([W5.conj().T@M@W5 for M in mats[(weights>0)&(weights<=2)]])
    assert np.max(abs(low))<1e-12
    # Local metric Pauli operators generate full algebra. Verify normalized pair dots recover X,Z.
    A=-P['I']/4-P['Z']/2;B=-P['I']/4+P['Z']/4-np.sqrt(3)*P['X']/4;C=-P['I']/4+P['Z']/4+np.sqrt(3)*P['X']/4
    assert norm(-2*(A+P['I']/4)-P['Z'])<1e-12
    assert norm(2*(C-B)/np.sqrt(3)-P['X'])<1e-12
    def check(G,V):
        n=V.shape[1];proj=V@V.conj().T
        R=G.reshape(25,32,32);K=np.array([V.conj().T@r@V for r in R]);tr=K.trace(axis1=1,axis2=2)/n;D=K-tr[:,None,None]*np.eye(n)
        leakage=np.array([norm((np.eye(32)-proj)@r@V) for r in R]);
        return {'max_nonscalar_return_fro':float(max(np.linalg.norm(d) for d in D)),'sum_nonscalar_squared':float(np.sum(abs(D)**2)),'sum_return_leakage_squared':float(np.sum(leakage**2)),'max_return_leakage_fro':float(max(leakage)), 'master_compression':cmat(sum(K[5*i+i] for i in range(5))),'master_eigenvalues':np.linalg.eigvalsh(sum(K[5*i+i] for i in range(5))).tolist()}
    out={'scope':'Kinematic 32D equal-half Gauss carrier, actual open E return Grams from V20/V22. No full H, physical projector or propagator. Five-qubit code only a comparator.', 'cat':{'local_observable_max_difference_weight_lt5':float(max(abs(contrast[weights<5]))),'Z5_expectations':[float(np.vdot(x,kron('ZZZZZ')@x).real) for x in [plus,minus]],'X5_expectations':[float(np.vdot(x,kron('XXXXX')@x).real) for x in [plus,minus]],'orientation_compression':cmat(W.conj().T@kron('YIIII')@W)},'five_qubit_comparator':{'nonidentity_weight_1_2_count':int(len(low)),'max_compressed_entry':float(np.max(abs(low)))},'data':{}}
    for label,path in [('original',root/'bqg_v20'/'return_grams.npz'),('symmetric',root/'bqg_v22'/'symmetric_return_grams.npz')]:
        with np.load(path) as f:G=f['E']
        assert G.shape==(5,5,32,32)
        assert max(norm(G[i,j]-G[j,i].conj().T) for i in range(5) for j in range(5))<1e-10
        joint=G.transpose(0,2,1,3).reshape(160,160); assert np.linalg.eigvalsh(joint)[0]>-1e-10
        M=sum(G[i,i] for i in range(5));Cs=[(G[i,j]-G[j,i])/1j for i,j in it.combinations(range(5),2)]
        # Gram of five histories, diagonal trace intensity. The normalized matrix is a conditional label state, not a physical evolution.
        def history(x):
            h=np.array([[np.vdot(x,G[j,i]@x) for j in range(5)] for i in range(5)]);return h/np.trace(h)
        phase=[]
        for theta in [0,np.pi/2,np.pi,3*np.pi/2]:
            p=(u+np.exp(1j*theta)*v)/np.sqrt(2);q=(u-np.exp(1j*theta)*v)/np.sqrt(2)
            phase.append({'phi_over_pi':float(theta/np.pi),'master_expectations':[float(np.vdot(x,M@x).real) for x in [p,q]],'history_trace_distance':td(history(p),history(q)), 'max_commutator_expectation_difference':float(max(abs(np.vdot(p,c@p)-np.vdot(q,c@q)) for c in Cs))})
        R=G.reshape(25,32,32)
        products=np.array([r@s for r in R for s in R]);K=np.array([W.conj().T@r@W for r in products]);D=K-K.trace(axis1=1,axis2=2)[:,None,None]*np.eye(2)/2
        norms=np.linalg.norm(D,axis=(1,2));k=int(np.argmax(norms));diffs=np.array([abs(np.vdot(plus,r@plus)-np.vdot(minus,r@minus)) for r in products]);l=int(np.argmax(diffs))
        # Projected return products, not unprojected four-Hamiltonian paths.
        pair=lambda t:[list(divmod(t//25,5)),list(divmod(t%25,5))]
        cd=np.array([[np.trace(W.conj().T@G[i,j]@W)/2 for j in range(5)] for i in range(5)]);cd=(cd+cd.conj().T)/2
        cd_ev=np.linalg.eigvalsh(cd)
        deep={'count':len(products),'max_nonscalar_fro':float(norms[k]),'max_nonscalar_pair':pair(k),'max_nonscalar_matrix':cmat(K[k]),'max_real_cat_phase_difference':float(diffs[l]),'max_phase_pair':pair(l),'number_nonscalar_gt_1e_10':int(sum(norms>1e-10)),'label_gram_eigenvalues':cd_ev.tolist(),'label_gram_rank':int(sum(cd_ev>1e-10))}
        coeff=full@G.reshape(25,-1).T/32;weights_power=[float(np.sum(abs(coeff[weights==w])**2)) for w in range(6)]
        out['data'][label]={'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'cat_return_test':check(G,W),'projected_double_return_test':deep,'five_qubit_return_test':check(G,W5),'cat_phase_scan':phase,'return_pauli_weight_power':weights_power,'max_cat_offdiag_return':float(max(abs(np.vdot(u,r@v)) for r in G.reshape(25,32,32))),'max_cat_diagonal_difference':float(max(abs(np.vdot(u,r@u)-np.vdot(v,r@v)) for r in G.reshape(25,32,32)))}
    return out
if __name__=='__main__':
    here=Path(__file__).resolve().parent; import sys
    root=Path(sys.argv[1]) if len(sys.argv)>1 else here.parent
    result=audit(root);s=json.dumps(result,indent=2)+'\n';(here/'collective_modes_results.json').write_text(s);print(s)
