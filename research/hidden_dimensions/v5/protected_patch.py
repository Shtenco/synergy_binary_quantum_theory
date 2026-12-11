"""V5: isometric repair of V4 KKV gate. Exact integer support rank;
KKV amplitudes numerical. One selected output, not the full Hamiltonian.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import itertools as it,json,math
import numpy as np
import scipy.linalg as la
import sympy as sp
from sympy.polys.matrices import DomainMatrix
H=Path(__file__).resolve().parent
V4=H.parent/'bqg_hd_v4'; V3=H.parent/'bqg_hd_v3'
if not V4.exists():V4=H/'deps/bqg_hd_v4'
if not V3.exists():V3=H/'deps/bqg_hd_v3'
V=list(range(16)); act=[0,1,2,3,4,8,12]; q1=[0,1,2,3]; q2=[4,8,12]; chosen={0:1,1:0,2:0,3:0}
Z=np.load(V4/'patch_kkv_matrices.npz');A,B=Z['A'],Z['B15']; W=np.load(V3/'deps/bqg_v61/joint_six_candidate.npz')['axis_W'].reshape((2,)*16+(3,))
group=[(tuple(z^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in V),sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2) for p in it.permutations(range(4)) for z in V]
orbs=[{sum(1<<g[v] for v in V if k>>v&1)^(65535*f) for g,f in group} for k in (1782,6030,1020)]
assert list(map(len,orbs))==[96]*3
# Exact local real frame factors are unitary; projection onto a fixed real
# basis bit gives equal or opposite coefficients in the Y eigenbasis.
def bits(x,vs):return sum(((x>>v)&1)<<(len(vs)-1-i) for i,v in enumerate(vs))
def exact_rank(S,fix):
    rest=[v for v in V if v not in S and v not in fix];d=2**len(S);cols={}
    for i,o in enumerate(orbs):
        for x in o:
            key=(bits(x,rest),i);r=bits(x,S)
            c=cols.setdefault(key,[0]*d);c[r]+=(-1)**sum((x>>v)&1 for v in fix if chosen[v])
    return int(DomainMatrix.from_Matrix(sp.Matrix(list(cols.values()))).rank()),len(cols)
def conditional(S,fix):
    sl=tuple(chosen[v] if v in fix else slice(None) for v in V)+(slice(None),)
    rem=[v for v in V if v not in fix]; return W[sl].transpose([rem.index(v) for v in S]+[rem.index(v) for v in rem if v not in S]+[len(rem)]).reshape(2**len(S),-1)
def flatten(W,S):return W.transpose(S+[v for v in V if v not in S]+[16]).reshape(2**len(S),-1)
def unflatten(z,S):return z.reshape((2,)*16+(3,)).transpose(list(np.argsort(S+[v for v in V if v not in S]))+[16])
def complete_isometry(R,Y):
    X=np.linalg.pinv(R,rcond=1e-12)@Y;assert np.linalg.norm(R@X-Y)<1e-10
    g=X.conj().T@X;vals=la.eigvalsh(g);c=float(vals[-1])*(1+1e-10)
    N=la.null_space(R,rcond=1e-12);ev,Q=la.eigh(c*np.eye(len(g))-g);Q=Q[:,ev>1e-12];ev=ev[ev>1e-12]
    assert N.shape[1]>=len(ev),(N.shape,len(ev))
    U0=(X+(N[:,:len(ev)]*np.sqrt(ev))@Q.conj().T)/np.sqrt(c)
    assert np.linalg.norm(U0.conj().T@U0-np.eye(len(g)))<1e-9
    return U0,c,vals,N.shape[1]
def make(S):
    fix=[v for v in q1 if v not in S]; ww=conditional(S,fix); us,sv,vh=la.svd(ww,full_matrices=False);rk=int(sum(sv>1e-10));erk,nc=exact_rank(S,fix);assert rk==erk,(rk,erk)
    d=2**len(S);ind=[i for i in range(d) if all(((i>>(len(S)-1-S.index(v)))&1)==chosen[v] for v in q1 if v in S)]
    assert len(ind)==8;R=np.zeros((8,d),complex);P=np.zeros_like(R);R[:,ind]=B[:,64:72];P[:,ind]=A[:,64:72]
    V0=us[:,:rk]; U0,c,vals,kn=complete_isometry(R,-P@V0)
    U=U0@V0.conj().T+la.null_space(U0.conj().T)@la.null_space(V0.conj().T).conj().T
    unit=float(np.linalg.norm(U.conj().T@U-np.eye(d)));assert unit<1e-9
    X=unflatten(np.sqrt(c)*U@flatten(W,S),S);w=flatten(W,act);x=flatten(X,act)
    residual=float(np.linalg.norm(A@w+B@x));assert residual<1e-9
    G=x.reshape(-1,3).conj().T@x.reshape(-1,3);assert np.linalg.norm(G-c*np.eye(3))<1e-8
    return X,U,{'active':S,'fixed_for_row':fix,'exact_schmidt_rank':rk,'nonzero_columns_integer_matrix':nc,'dimension':d,'kernel_dimension':kn,'cost':c,'infimum_cost':float(vals[-1]),'anchor_weight':1/(1+c),'unitarity_defect':unit,'row_residual':residual,'cost_gram_defect':float(np.linalg.norm(G-c*np.eye(3))),'untouched_nodes':[v for v in V if v not in S]}
records=[]
for S in ([0,1,2,4,8,12],act):
    X,U,r=make(S);records.append(r);print('isometry',r,flush=True)
    np.savez_compressed(H/f'protected_{len(S)}.npz',X=X.reshape(-1,3),U=U,active=S,cost=r['cost'])
    if len(S)==6:best=X/np.sqrt(r['cost']);best_r=r
WW=flatten(W,act);v,sv,_=la.svd(WW,full_matrices=False);rk=int(sum(sv>1e-10));v=v[:,:rk]
U0,c,vals,kn=complete_isometry(Z['B'],-A@v);XX=np.sqrt(c)*U0@(v.conj().T@WW)
assert np.linalg.norm(Z['B']@XX+A@WW)<1e-9
G=XX.reshape(-1,3).conj().T@XX.reshape(-1,3)
sector_leaks=[];i=0
for k in range(16):
    d=Z['B'+str(k)].shape[1];g=XX[i:i+d].reshape(-1,3).conj().T@XX[i:i+d].reshape(-1,3);sector_leaks.append(float(np.linalg.norm(g-np.trace(g)/3*np.eye(3),2)/(1+c)));i+=d
allrepair={'cost':c,'rank':rk,'kernel':kn,'anchor_weight':1/(1+c),'residual':float(np.linalg.norm(Z['B']@XX+A@WW)),'cost_gram_defect':float(np.linalg.norm(G-c*np.eye(3))),'max_spin_sector_projector_leak':max(sector_leaks)}
print('all-sector',allrepair,flush=True)
report={'scope':__doc__,'single_sector':records,'all_sector_isometry':allrepair}
(H/'protected_patch_results.json').write_text(json.dumps(report,indent=2)+'\n')
# Verify all Pauli products at weights 1,2,3 in the spin-preserving sectors.
pauli=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]],complex),np.diag([1,-1]).astype(complex)]
local={};worst=[];max_untouched=0.;total_untouched=0
for k in (1,2,3):
    count=leaks=0;largest=0.;safe=0
    for S in it.combinations(V,k):
        z=flatten(best,list(S)).reshape(2**k,-1,3).transpose(0,2,1).reshape(3*2**k,-1)
        g=(z.conj()@z.T).reshape(2**k,3,2**k,3)
        subset_max=0.
        for inds in it.product(range(3),repeat=k):
            op=pauli[inds[0]]
            for j in inds[1:]:op=np.kron(op,pauli[j])
            m=np.einsum('ab,aibj->ij',op,g);dif=m-np.trace(m)/3*np.eye(3);leak=float(np.linalg.norm(dif,2));count+=1;leaks+=leak>1e-10;subset_max=max(subset_max,leak)
            if not set(S).intersection(best_r['active']):max_untouched=max(max_untouched,leak);total_untouched+=1
            if leak>largest:largest=leak;worst.append((k,S,inds,leak))
        safe+=subset_max<=1e-10
    local[str(k)]={'operators':count,'nonscalar':int(leaks),'max_correction_sector_leak':largest,'fully_scalar_subsets':int(safe),'subsets':math.comb(16,k),'max_mixture_leak':largest*best_r['cost']/(1+best_r['cost'])};print('pauli',k,local[str(k)],flush=True)
    report.update(spin_preserving_pauli_tests_six_node=local,untouched_pauli_tests=total_untouched,max_untouched_leak=max_untouched,max_witness=max(worst,key=lambda x:x[-1]));(H/'protected_patch_results.json').write_text(json.dumps(report,indent=2)+'\n')
