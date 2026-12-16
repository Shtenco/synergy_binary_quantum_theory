"""Usage: python residual.py V12_MODULE_DIR FACE_PAIR_DIR. Output binary64 values as JSON."""
import sys,json
sys.path.insert(0,sys.argv[2])
from joint import I,F,np,a,b,d,e,f,Z,check,upper,U,perm
# Input weights of the high faces are nonzero scalar column multipliers.
X=I.bmat([[a.mul(F(1,4))],[d.mul(F(1,9))]])
Z0=I.bmat([[b.mul(F(1,4)),Z],[e.mul(F(1,9)),f.mul(F(1,9))]])
test=check('rescaled high columns',Z0)
assert test['rank_at_least']==32
s=F(test['sigma_exact_lower'])
Y=I.B(np.linalg.lstsq(Z0.c,X.c,rcond=None)[0])
R=X-Z0@Y
# R - (I-P_Z)X is in ran Z. Bound it by its normal equation.
eps=upper(Z0.T@R)/s
G=R.T@R
# The exact Gram differs by a PSD subtraction of norm at most eps^2.
L=G.kron(I.eye(4))
V=U.T.kron(I.eye(16))[:,perm]
H=L+V.T@L@V
def eig(H,loss):
    lam,Q=np.linalg.eigh((H.c+H.c.T)/2)
    Q=I.B(Q)
    D=Q.T@H@Q
    a=upper(Q.T@Q-I.eye(len(lam)))
    b=upper(D-I.B(np.diag(lam)))
    assert a<1
    lo=F(float(lam[0]))-b
    lo=lo/(1+a if lo>=0 else 1-a)-loss
    hi=(F(float(lam[-1]))+b)/(1-a)
    return dict(lower=str(lo),upper=str(hi),lower_display=float(lo),upper_display=float(hi),
                numeric_eigenvalues=lam.tolist(),orth_error=str(a),diag_error=str(b))
pair=eig(H,2*eps**2)
from stack import AX,nodes,rec,enclose,sp,it
# Sum the six face Grams on one 3-cube in Q4.
cube=I.zeros(256,256)
for i,j in it.combinations((1,2,4),2):
    k=7-i-j
    for t in (0,k):
        g=lambda v:t^sum(y for x,y in zip(AX,(8,k,i,j)) if v&x)
        image=[g(v) for v in nodes]
        T=enclose(sp.kronecker_product(*[rec((1,)*32,g,v) for v in nodes]))
        A=(T@G@T.T).kron(I.eye(16))
        order=image+sorted(set(range(8))-set(image))
        idx=np.arange(256).reshape([2]*8).transpose(np.argsort(order)).ravel()
        cube=cube+A[idx,:][:,idx]
cube_spec=eig(cube,6*eps**2)
lo=max(12*F(pair['lower']),4*F(cube_spec['lower']))
assert lo>F(44814675,10**12)
def enclosure(M,extra):
    r=I.up(M.r+np.nextafter(float(extra),np.inf))
    # Compact dyadic balls. Round both matrix entries and extra errors outwards.
    import math
    scale=2**49
    c=np.rint(M.c*scale).astype(int)
    assert np.max(abs(c))<2**52
    w=[[math.ceil(F(float(rad))*scale+abs(F(float(x))*scale-int(m)))
        for x,rad,m in zip(row,rr,cc)] for row,rr,cc in zip(M.c,r,c)]
    return dict(denominator=scale,center=c.tolist(),radius=w)
print(json.dumps(dict(scope='anchor vs 4,5 only; two orbits; no other inputs',
    sigma=str(s),projection_error=str(eps),single=eig(G,eps**2),pair=pair,cube=cube_spec,
    global_lower=str(lo),global_lower_display=float(lo),
    gain=float(lo/F(44814675,10**12)),gram16=enclosure(G,eps**2),
    residual128x16=enclosure(R,eps)),separators=(',',':')))
