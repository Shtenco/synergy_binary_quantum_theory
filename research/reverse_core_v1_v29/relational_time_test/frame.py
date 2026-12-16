"""Frame-independent rank test. Rational constants and numerical controls for the polar construction."""
import numpy as np,json
from fractions import Fraction as F
k=F(179,10000)**2/3
c2=k/(24*F(813,1000)**2)
s2=F(131,331)
eta2=c2*s2
dims=[]
for a,e,x in [(243,2621,2864),(171,2126,2297),(171,0,171)]:
    dims.append(dict(anchor=a,even_extra=e,odd=x,rank_threshold=a+e+x,
                     compression_size=a+13648+x,conditional_rank_threshold=e+x))
assert dims[0]['compression_size']==16755
rng=np.random.default_rng(290316)
def ortho(n,r):
    z=rng.normal(size=(n,r))+1j*rng.normal(size=(n,r))
    return np.linalg.qr(z)[0]
def polar(A):
    U,_,V=np.linalg.svd(A,full_matrices=False)
    return U@V
def adj(X):return X.conj().T
def low(A):return np.linalg.svd(A,compute_uv=False)[-1]
count=0
for n in (1,2,3,5,8):
    for p in (0,1,3):
        for mode in ('inside','outside','mixed','endpoints'):
            for _ in range(4):
                W=ortho(n,n)
                c=rng.uniform(.05,.76,n)
                C=(W*c)@adj(W)
                S=(W*np.sqrt(1-c**2))@adj(W)
                # L=(A,B) is an n-plane orthogonal to the p even vectors.
                t=rng.uniform(0,1,n)
                if mode=='inside':t[:]=1
                if mode=='outside':t[:]=0
                if mode=='endpoints':t[::2]=0;t[1::2]=1
                R=ortho(n,n)
                A=(ortho(n,n)*t)@R
                B=(ortho(n+2,n)*np.sqrt(1-t*t))@R
                B=np.vstack((np.zeros((p,n)),B))
                Z=np.eye(B.shape[0])[:,:p]
                L=np.vstack((A,B))
                J=polar(np.linalg.solve(S,C@A))
                Q=np.vstack((np.zeros((p,n)),polar(B[p:])@adj(J)))
                U=np.vstack((C,Q@S))
                assert np.linalg.norm(adj(Z)@Q)<1e-10
                assert np.linalg.norm(adj(U)@U-np.eye(n))<1e-10
                assert low(adj(U)@L)>=min(c)*min(np.sqrt(1-c*c))-1e-10
                count+=1
cases=0
for a,n,m in [(1,2,4),(3,3,6),(5,2,9)]:
    for i in range(1,11):
        H=ortho(a+m+3,a+n+1)
        X,Y=H[:a],H[a:a+m]
        T=np.vstack([X,Y])
        G=T@adj(T)
        Sch=Y@(np.eye(H.shape[1])-np.linalg.pinv(X)@X)@adj(Y)
        assert np.linalg.eigvalsh(Sch)[-n]+1e-10>=np.linalg.eigvalsh(G)[-a-n]
        cases+=1
print(json.dumps(dict(c_squared=str(c2),s_squared=str(s2),alignment_sq=str(eta2),
    alignment_sq_display=float(eta2),dimensions=dims,
    numerical_alignment_cases=count,numerical_interlacing_cases=cases,
    physical_spectrum_computed=False),indent=2))
