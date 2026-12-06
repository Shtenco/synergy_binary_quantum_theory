#!/usr/bin/env python3
"""Algebra and coherence diagnostics from actual V20 cross-node return Grams."""
import itertools as it,json,hashlib
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
I=np.eye(2);X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);P=dict(I=I,X=X,Y=Y,Z=Z)
def kron(w):
    a=np.ones((1,1),complex)
    for p in w:a=np.kron(a,P[p])
    return a

def run():
    path=HERE/'return_grams.npz'
    with np.load(path) as d:E=d['E'];J=d['FR']
    n=32;ident=np.eye(n);lap=np.zeros((n*n,n*n),complex)
    # Hilbert-Schmidt commutant Laplacian, includes all 25 ordered returns.
    for a in E.reshape(25,n,n):
        q=np.kron(ident,a)-np.kron(a.T,ident)
        lap+=q.conj().T@q
    ev,U=np.linalg.eigh(lap);u=ident.ravel(order='F')/np.sqrt(n)
    err=float(np.linalg.norm(lap@u));assert err<1e-9
    words=[''.join(w) for w in it.product('IXYZ',repeat=5)];B=np.array([kron(w) for w in words]);Bflat=B.reshape(1024,-1).conj()
    rows=[]
    for v,w in it.combinations(range(5),2):
        A=(E[v,w]-E[w,v])/1j;cs=Bflat@A.ravel()/n;Yv=kron('I'*v+'Y'+'I'*(4-v));Yw=kron('I'*w+'Y'+'I'*(4-w));
        # Condition on product Pauli eigenstates on the environment: find a concrete witness.
        best=None
        for a in range(5):
            for axes in it.product('XYZ',repeat=4):
                for sgns in it.product([1,-1],repeat=4):
                    rho1=np.array([[1]],complex);rho2=rho1.copy();j=0
                    for k in range(5):
                        if k==a:r=(I+Y)/2;t=(I-Y)/2
                        else:r=t=(I+sgns[j]*P[axes[j]])/2;j+=1
                        rho1=np.kron(rho1,r);rho2=np.kron(rho2,t)
                    contrast=float(np.trace(A@(rho1-rho2)).real)
                    if best is None or abs(contrast)>abs(best['contrast']):best={'source':a,'environment_axes':''.join(axes),'environment_signs':sgns,'contrast':contrast,'plus':float(np.trace(A@rho1).real),'minus':float(np.trace(A@rho2).real)}
        rows.append({'pair':[v,w],'opnorm':float(np.linalg.norm(A,2)),'best_product_orientation_witness':best,'source_single_Y_max':float(max(abs(cs[words.index('I'*k+'Y'+'I'*(4-k))]) for k in range(5)))})
    # Verify a global spectral bound allowing arbitrary complex weights, not only uniform lapse.
    em=E.transpose(0,2,1,3).reshape(160,160);jm=J.transpose(0,2,1,3).reshape(320,320)
    emin=float(np.linalg.eigvalsh(em)[0]);jmin=float(np.linalg.eigvalsh(jm)[0]);
    result={'scope':'Numerical finite return algebra and product-state witnesses; no physical sector, no full HDA. Commutant of 25 actual Euclidean return blocks in 32D, not exact certified rank.','return_grams_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'commutant_laplacian_min_eigenvalues':ev[:8].tolist(),'commutant_numerical_nullity_at_1e_9':int(sum(ev<1e-9)),'commutant_gap':float(ev[1]),'identity_residual':err,'identity_overlap_min_mode':float(abs(np.vdot(u,U[:,0]))**2),'E_joint_lower_bound':emin,'FR_joint_lower_bound':jmin,'witnesses':rows}
    (HERE/'return_structure_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':run()
