"""Expand V26 by all 16 Euclidean face patterns and the constant label-3 KKV face.
Run with arguments V26-dir V12-dir return_mixing-dir face_pair-dir."""
import sys
sys.path[:0]=sys.argv[2:4]
import interval_b as I
from build import *
import frontier as f
F=Path(sys.argv[4])
q=(4,8)
corners=[0,4,8,12]
base=(1,)*32
def block(name):
    d=json.loads((F/(name+'.json')).read_text())
    return I.B(np.array(d['center'],float)/d['denominator'],
               np.array(d['radius'],float)/d['denominator']+1e-14)
def axis(t,v):
    # change from sorted neighbours to axes
    js=I.P.local(t,v)
    a=I.basis(0,js)
    idx=[list(I.P.N[v]).index(v^b) for b in axes]
    b=I.basis(0,tuple(js[i] for i in idx))
    d=a.c.shape[1]
    R=b.T@a.reshape(tuple(i+1 for i in js)+(d,)).transpose(idx+[4]).reshape(-1,d)
    assert (R.T@R-I.eye(d)).normbound()<1e-11
    return R
def one(t):
    if max(t)==3:
        C=-block('face3').T
    else:
        C=I.fromI(I.C.block(base,t,q))
        if min(t)==1:
            ref=block('anchorE')
            assert np.all(abs(C.c-ref.c)<=C.r+ref.r)
    return I.kron([axis(t,v) for v in corners])@C@I.kron([axis(base,v).T for v in corners])
def patterns():
    for ds in it.chain(it.product((0,2),repeat=4),[(3,)*4]):
        t=list(base)
        for edge,x in zip(f.QS[q],ds):t[edge]=x
        t=tuple(t);assert f.dim(t)>0
        yield t
def move(t,h):
    return tuple(t[f.edge(v^h,w^h)] for v,w in f.ED)
def rotate(C,t,h):
    perm=[corners.index(v^h) for v in corners]
    ds=[len(I.P.ks(I.P.local(t,v))) for v in corners]
    return C.reshape(tuple(ds)+(16,)).transpose(perm+[4]).reshape(-1,16)
if __name__=='__main__':
    A={t:one(t) for t in patterns()}
    print('blocks',len(A),flush=True)
    # Root Gram = (24 faces /16 roots)*4 corners times a sum over offsets.
    # Apply the weight attached to each spin assignment before summation.
    W,m=orbit(False)
    others=sorted(set(order)-set(corners))
    p=[order.index(v) for v in corners+others]
    W=W[np.arange(65536).reshape([2]*16).transpose(p).ravel()]
    X=reduce(np.kron,[np.array(chi.evalf(),complex)]*4)
    K0=np.load('K.npz')['K']
    import threadpoolctl
    threadpoolctl.threadpool_limits(4)
    audit={}
    for mode in ['raw','weighted']:
        audit[mode]=[]
        K=K0.copy()
        for h in corners:
            D=I.zeros(16,16)
            for t in A:
                u=move(t,h)
                Z=A[t].T@rotate(A[u],u,h)
                if mode=='weighted':Z=Z.mul(I.Fr(3**13,max(t)**13))
                D=D+Z
            perm=[others.index(v^h) for v in others]
            T=sp.eye(4096,format='csr')[[shuffle(perm,i) for i in range(4096)]]
            print(mode,h,'ball',np.linalg.norm(D.r),'norm',np.linalg.norm(D.c),flush=True)
            assert np.linalg.norm(D.r)<(1e-9 if mode=='raw' else 1e-7)
            assert np.linalg.norm(D.c)<(2 if mode=='raw' else 1e5)
            audit[mode].append([h,float(np.linalg.norm(D.r)),float(np.linalg.norm(D.c))])
            L=sp.kron(X.conj().T@D.c@X,T,format='csr')
            K+=6*(W.conj().T@(L@W)).toarray()
        print('sym',np.linalg.norm(K-K.conj().T),flush=True)

        np.save('extended_'+mode+'.npy',K)
    Path('balls.json').write_text(json.dumps(audit,indent=2)+'\n')
