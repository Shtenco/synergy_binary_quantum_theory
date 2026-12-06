#!/usr/bin/env python3
"""Reproduce V36, correct phase, test symmetry explanation on V20/V22 archived Euclidean forms."""
import itertools as it,json,sys,hashlib
from pathlib import Path
import numpy as np
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'bqg_v21'))
from automorphism_audit import recouplings,k5_rep,parity

def run():
    perms=list(it.permutations(range(5)));r,_=recouplings();U=np.array([parity(p)*k5_rep(p,r)[0] for p in perms]);I=np.eye(32)
    T=sum(u for p,u in zip(perms,U) if sum(i!=j for i,j in enumerate(p))==2);t,V=np.linalg.eigh(T)
    C=U.mean(0);s=np.array([1,1j])/np.sqrt(2);u=s;v=s.conj()
    for _ in range(4):u=np.kron(u,s);v=np.kron(v,s.conj())
    W=np.column_stack([u,v]);L=W@np.array([[1,1],[np.exp(1j*np.pi/3),-np.exp(1j*np.pi/3)]])/np.sqrt(2)
    P=V[:,t>0]@V[:,t>0].conj().T;J=2*P-I
    # The sign polynomial is exact on the six eigenvalues of the class sum.
    from fractions import Fraction as F
    # Interpolation of sign(x)/x at x^2=4,25,100.
    a=F(0);b=F(0);c=F(0)
    for x,y in [(4,F(1,2)),(25,F(1,5)),(100,F(1,10))]:
        z,w=[k for k in [4,25,100] if k!=x];q=y/F((x-z)*(x-w));a+=q;b-=q*(z+w);c+=q*z*w
    polynomial=float(a)*np.linalg.matrix_power(T,5)+float(b)*np.linalg.matrix_power(T,3)+float(c)*T
    assert np.linalg.norm(polynomial-J)<1e-10
    result={'scope':'Fixed all-half K5, archived Euclidean Gram forms only, not physical energy or full constraints.', 'signed_representation':'global parity times local recoupling permutation representation; verify convention with physical graph action', 'class_sum_eigenvalues':{str(k):int(sum(abs(t-k)<1e-8)) for k in [-10,-5,-2,2,5,10]}, 'sign_polynomial_coefficients_5_3_1':[str(a),str(b),str(c)],'sign_polynomial_error':float(np.linalg.norm(polynomial-J)), 'group_average_rank':float(np.trace(C)), 'corrected_phase_over_pi':1/3, 'corrected_phase_invariant_weights':np.sum(abs(C@L)**2,axis=0).tolist(), 'corrected_phase_positive_class_weights':np.sum(abs(P@L)**2,axis=0).tolist(), 'data':{}}
    for label,path in [('original',ROOT/'bqg_v20'/'return_grams.npz'),('symmetric',ROOT/'bqg_v22'/'symmetric_return_grams.npz')]:
        G=np.load(path)['E'];M=sum(G[i,i] for i in range(5));e,B=np.linalg.eigh(M);blocks=[]
        for k,x in enumerate(e):
            if not blocks or abs(x-e[blocks[-1][0]])>1e-9:blocks.append([k])
            else:blocks[-1].append(k)
        scans={}
        for phase in [-np.pi/3,np.pi/3]:
            S=W@np.array([[1,1],[np.exp(1j*phase),-np.exp(1j*phase)]])/np.sqrt(2);p=np.array([np.sum(abs(B[:,b].conj().T@S)**2,axis=0) for b in blocks]);scans[str(round(phase/np.pi,8))]={'tv':float(np.sum(abs(p[:,0]-p[:,1]))/2),'overlap':float(np.min(p,axis=1).sum()),'weights':p.tolist()}
        K=L.conj().T@M@L;K2=L.conj().T@M@M@L
        result['data'][label]={'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'eigenvalues':[float(e[b[0]]) for b in blocks],'multiplicity':[len(b) for b in blocks],'phase_scan':scans,'covariance_max':float(max(np.linalg.norm(u@M@u.T-M) for u in U)),'sign_commutator_norm':float(np.linalg.norm(J@M-M@J)), 'minimum_master':float(e[0]),'first_moments':K.diagonal().real.tolist(),'second_moments':K2.diagonal().real.tolist(),'variance':(K2.diagonal().real-K.diagonal().real**2).tolist(),'symmetry_class_by_spectral_block':[float(np.trace(B[:,b].conj().T@T@B[:,b]).real/len(b)) for b in blocks]}
    return result
if __name__=='__main__':
    result=run();p=Path(__file__).resolve().parent/'symmetry_spectral_results.json';p.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
