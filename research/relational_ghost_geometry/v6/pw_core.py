# Minimal local transcription of the audited primitive conventions of
# k5_peter_weyl_safe_hda_column.py and zeroaware volume patch.
import functools as ft, itertools as it, math
import numpy as np
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan
VERT=tuple(range(5)); EDGES=tuple(it.combinations(VERT,2)); EIDX={e:i for i,e in enumerate(EDGES)}
NEIG={v:tuple(w for w in VERT if w!=v) for v in VERT}; LEGIDX={(v,w):NEIG[v].index(w) for v in VERT for w in NEIG[v]}
@ft.lru_cache(None)
def cg2(s1,s2,S,m1,m2,M):
    if m1+m2!=M: return 0.
    return float(clebsch_gordan(*[Rational(x,2) for x in (s1,s2,S,m1,m2,M)]).evalf())
@ft.lru_cache(None)
def m2vals_t(s): return tuple(range(s,-s-1,-2))
@ft.lru_cache(None)
def allowed_k2_t(s1,s2,s3,s4): return tuple(sorted(set(range(abs(s1-s2),s1+s2+1,2)) & set(range(abs(s3-s4),s3+s4+1,2))))
@ft.lru_cache(None)
def intertwiner_tensor_cached(spins,K):
    dims=[s+1 for s in spins]; T=np.zeros(dims,complex)
    mvs=[m2vals_t(s) for s in spins]
    for idx in it.product(*[range(d) for d in dims]):
        m=[mvs[a][idx[a]] for a in range(4)]; M=m[0]+m[1]
        if sum(m)==0 and abs(M)<=K and (K-M)%2==0:
            T[idx]=cg2(spins[0],spins[1],K,m[0],m[1],M)*cg2(spins[2],spins[3],K,m[2],m[3],-M)*(-1)**((K-M)//2)/math.sqrt(K+1)
    return T
@ft.lru_cache(None)
def spin_mats_cached(s):
    j=s/2; ms=np.array(m2vals_t(s),float)/2; d=s+1; Jz=np.diag(ms).astype(complex); Jp=np.zeros((d,d),complex)
    for col,m in enumerate(ms):
        if col: Jp[col-1,col]=math.sqrt(max(0,j*(j+1)-m*(m+1)))
    Jm=Jp.conj().T
    return ((Jp+Jm)/2,(Jp-Jm)/(2j),Jz)
def apply_axis_np(T,axis,M): return np.moveaxis(np.tensordot(M,np.moveaxis(T,axis,0),axes=(1,0)),0,axis)
def local_spins(spins,v): return tuple(spins[EIDX[tuple(sorted((v,w)))]] for w in NEIG[v])
@ft.lru_cache(None)
def cg_leg_matrix(s_in,s_out,a2):
    return np.array([[cg2(s_in,1,s_out,m,a2,mo) for m in m2vals_t(s_in)] for mo in m2vals_t(s_out)],complex)
def hit_mats(s_in,s_out,x,y,i,j):
    if x<y: return cg_leg_matrix(s_in,s_out,1 if i==0 else -1),cg_leg_matrix(s_in,s_out,1 if j==0 else -1),math.sqrt((s_in+1)/(s_out+1))
    return cg_leg_matrix(s_out,s_in,1 if j==0 else -1).conj().T,cg_leg_matrix(s_out,s_in,1 if i==0 else -1).conj().T,math.sqrt((s_out+1)/(s_in+1))
@ft.lru_cache(None)
def epsilon_j(s):
    E=np.zeros((s+1,s+1),complex)
    for i in range(s+1): E[i,s-i]=(-1)**i
    return E
@ft.lru_cache(None)
def oriented_intertwiner(v,spins_local,K):
    T=intertwiner_tensor_cached(tuple(spins_local),K).copy()
    for leg,w in enumerate(NEIG[v]):
        if w<v:T=apply_axis_np(T,leg,epsilon_j(spins_local[leg]))
    return T
@ft.lru_cache(None)
def volume123_matrix(s1,s2,s3):
    mats=[spin_mats_cached(s) for s in (s1,s2,s3)]; d=(s1+1)*(s2+1)*(s3+1); Q=np.zeros((d,d),complex)
    for p in it.permutations(range(3)):
        e=(-1)**sum(p[i]>p[k] for i in range(3) for k in range(i+1,3))
        Q+=e*np.kron(np.kron(mats[0][p[0]],mats[1][p[1]]),mats[2][p[2]])
    ev,U=np.linalg.eigh((Q+Q.conj().T)/2); tau=1000*np.finfo(float).eps*d*max(1.,max(abs(ev))); V=(U*np.where(abs(ev)>tau,np.sqrt(abs(ev)),0.))@U.conj().T
    return (V+V.conj().T)/2

def apply_volume_tensor_oriented(T,spins_local,v):
    X=T
    for leg,w in enumerate(NEIG[v]):
        if w<v:X=apply_axis_np(X,leg,epsilon_j(spins_local[leg]).conj().T)
    d1,d2,d3,d4=[s+1 for s in spins_local]; X=(volume123_matrix(*spins_local[:3])@X.reshape(d1*d2*d3,d4)).reshape(d1,d2,d3,d4)
    for leg,w in enumerate(NEIG[v]):
        if w<v:X=apply_axis_np(X,leg,epsilon_j(spins_local[leg]))
    return X

def adjoint_sequence(seq):
    return tuple(op if op[0]=='V' else ('P',tuple(reversed(op[1])),op[3],op[2]) for op in reversed(seq))
def T_sequences(v,a,b,c):
    seqs=[]
    for i,j,k in it.product(range(2),repeat=3):
        base1=(('V',v),('P',(c,v),k,i),('P',(v,c),j,k));base2=(('P',(c,v),k,i),('V',v),('P',(v,c),j,k));pf=('P',(v,a,b,v),i,j);pr=('P',(v,b,a,v),i,j)
        seqs += [(+1,base1+(pf,)),(-1,base1+(pr,)),(-1,base2+(pf,)),(+1,base2+(pr,))]
    return tuple(seqs)
def oriented_specs(v):
    specs=[]; neigh=NEIG[v]
    for r in range(4):
        a,b,c=tuple(neigh[i] for i in range(4) if i!=r);sign=(-1)**r
        specs += [(sign,(v,a,b,c)),(sign,(v,b,c,a)),(sign,(v,c,a,b))]
    return tuple(specs)
