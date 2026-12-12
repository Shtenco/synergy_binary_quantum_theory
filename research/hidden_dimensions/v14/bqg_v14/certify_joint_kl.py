"""A posteriori local joint KL certificate for archived V13 candidate.
Conditional on the V12 interval A,B enclosures and fixed operator conventions.
IEEE binary64 round-to-nearest, no unsafe fast-math/FTZ, standard dot-product
error bound. No full-H or HDA claim. Run with path to V13 directory.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys, json, math
from pathlib import Path
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from fractions import Fraction as Fr
H=Path(__file__).resolve().parent
D=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else H.parent/'bqg_v13'
sys.path.insert(0,str(D))
from interval_b import B,eye,up,gamma
from certify_logical_kl import fro,pos
from joint_error_linear import constraints,exact_eliminate
from logical_kl import W46

def fup(x):
    # Bound exact Frobenius norm of a dyadic array using nonnegative sums.
    x=np.asarray(x,dtype=float); z=up(x*x); z=up(z+np.finfo(float).tiny)
    return float(up(np.sqrt(up(z.sum()*(1+gamma(z.size))))))
def prod_err(a,b):
    # Normwise roundoff enclosure ||fl(A B)-A B||_F.  Conservative
    # gamma(k) from interval_b includes ordinary multiply/add roundoff.
    return float(up(gamma(a.shape[1])*fup(a)*fup(b)*(1+32*2**-53)+1e-290))
def residual(a,b,c):
    v=a@b; d=v-c
    return float(up(fup(d)+prod_err(a,b)+gamma(2)*(fup(v)+fup(c))))
def gram_inf(a):
    # symmetric exact Gram => spectral norm <= infinity norm.
    g=a.T@a
    return float(up(np.max(up(np.sum(up(abs(g)),axis=1)*(1+gamma(len(g)))))+prod_err(a.T,a)*math.sqrt(len(g))*(1+1e-12)))
def ortho_bound(a):
    # Distance from exact polar factor <= ||A^T A-I||_F, if full rank.
    e=residual(a.T,a,np.eye(a.shape[1]));assert e<.5;return e

def main():
    # Independently regenerate the exact integer row space, not merely a
    # floating rank. Verify archived basis contains exactly the same rows.
    z=np.load(D/'logical_kl_candidate.npz'); u=np.load(D/'joint_error_candidate.npz'); j=np.load(D/'joint_jacobian.npz'); a=np.load(D/'joint_error_integer_rows.npz')
    ii,jj=a['ix0'],a['ix1']; T=sp.csr_matrix((a['values'].astype(float),a['indices'],a['rowptr']),shape=(len(a['pivots']),len(ii))).toarray()
    active=json.loads((D/'parallel_B_results.json').read_text())['active']; rest=[v for v in range(16) if v not in active]; W=W46().transpose(active+rest+[16]).reshape(64,1024,3)
    assert np.array_equal(W,z['W_active']); rows,ix,counts=constraints(W); piv,ops=exact_eliminate(rows)
    assert len(piv)==1450 and np.array_equal(ix[0],ii) and np.array_equal(ix[1],jj)
    def rowkey(row):return tuple((int(k),int(row[k])) for k in np.flatnonzero(row))
    assert set(map(rowkey,T))==set(piv.values()), 'archived integer row basis mismatch'
    print('exact basis verified',len(rows),len(piv),flush=True)
    # Exact A,B lie in archived interval boxes. Re-establish polar and
    # positive-root factor perturbation bounds for the NEW orthogonal U.
    ai=np.load(D/'exact_A_intervals.npz'); bi=np.load(D/'kkv_interval_matrix.npz')
    A=B(ai['center'],ai['radius']); BB=B(bi['center'],bi['radius']); x=B(z['X0']); n=B(z['N']); U=B(u['U']); ss=np.triu(z['S'])+np.triu(z['S'],1).T; S=B(ss)
    pos(A@A.T,.30**2,1e-4);pos(eye(64).mul(Fr(.4146**2))-x.T@x,0,1e-6);pos(S,.089,1e-4);pos(eye(64).mul(Fr(.423))-S,0,1e-4)
    Y=B(-np.linalg.solve(z['A']@z['A'].T,z['B'])); r=fro(A@x+BB); rs=fro(x-A.T@Y)
    # Slightly widen bounds before using them in the analytic inequalities.
    dx=1.1e-8;assert r/.30+rs<dx
    dn0=fro(A@n)/.30;dng=fro(n.T@n-eye(64))+(2*1.0001+dn0)*dn0;dn=1e-10;assert dn0+dng<dn and dng<.5
    du=1e-10;assert ortho_bound(U.c)<du
    ds0=fro(eye(64).mul(Fr(9,50))-x.T@x-S@S);ds=5.5e-8;assert (ds0+(2*.4146+dx)*dx)/.177<ds
    assert .4146+dx<.415 # exact S lower > .088, approximate S lower > .089
    # Exact factors: x*=-A^+B, n* is polar of P_ker(A)n, U* polar(U),
    # S*=sqrt(9/50 I-x*^T x*).  ||X*||_2=sqrt(.18)<.425.
    X=(x+n@U@S); Xh=X.c; X1=Xh[:64]; dX=7e-8
    assert dx+.425*dn+.425*1.0001*du+1.0002*ds+fro(B(np.zeros(X.c.shape),X.r))<dX
    assert .425+dX<.426
    # L is the *exact dyadic* triangular matrix stored in the archive,
    # Q=L^-1 T. Qhat is merely a floating approximation with residual check.
    L=j['L'];R=j['R']; assert np.array_equal(L,np.tril(L)) and np.min(np.diag(L))>0
    Li=la.solve_triangular(L,np.eye(len(L)),lower=True); eL=residual(Li,L,np.eye(len(L))); assert eL<1e-5
    invL=fup(Li)/(1-eL); assert invL<92
    Qh=la.solve_triangular(L,T,lower=True); dq=invL*residual(L,Qh,T); print('row whitening error',dq,flush=True)
    qnorm=math.sqrt(gram_inf(Qh.T))+dq;assert qnorm<1.001
    # Actual residual and tangent matrix at approximate factors. All
    # derivatives of X in the skew-coordinate basis are rank-two outer
    # products, so bound their numerical error without interval SVD.
    gh=X1.T@X1; gherr=prod_err(X1.T,X1)
    fh=Qh@gh[ii,jj]; fround=prod_err(Qh,gh[ii,jj,None]);
    fbound=fup(fh)+fround+qnorm*(gherr+(2*.425+dX)*dX)+dq*fup(gh[ii,jj]);
    Yh=(n@U)[:64]; Yc=Yh.c; Yerr=fro(B(np.zeros(Yc.shape),Yh.r));
    tri=np.tril_indices(64,-1); Jg=np.empty((len(ii),len(tri[0]))); sumerr2=0.
    for col,(k,l) in enumerate(zip(*tri)):
        d=np.outer(Yc[:,k],ss[l])-np.outer(Yc[:,l],ss[k]);
        # Conservative rounding for the two outer products and subtraction.
        derr=gamma(4)*(fup(Yc[:,k])*fup(ss[l])+fup(Yc[:,l])*fup(ss[k]))+2*Yerr*fup(ss)
        g=X1.T@d+d.T@X1; Jg[:,col]=g[ii,jj]
        er=2*.426*derr+prod_err(X1.T,d)+prod_err(d.T,X1)+gamma(2)*2*fup(X1)*fup(d)
        sumerr2+=er*er
    Jhat=Qh@Jg; jround=prod_err(Qh,Jg)+qnorm*math.sqrt(sumerr2)*(1+1e-10)+dq*fup(Jg)
    # Uniform directional derivative bound, not a sum over 2016 columns.
    # Exact dX(theta) = N* U* K(theta) S*; ||K||_F=sqrt(2)||theta||.
    dd=math.sqrt(2)*(.425*dn+.425*1.0001*du+1.0002*ds)
    jerr=jround+qnorm*2*(.425*math.sqrt(2)*dX+.426*dd)
    rnorm=math.sqrt(gram_inf(R));assert rnorm<335
    defect=residual(Jhat,R,np.eye(Jhat.shape[0]))+jerr*rnorm
    # In output coordinates y, use theta=R y.  Derivative of G= X1^T X1
    # has Lipschitz constant <=2||Q||[(sqrt(2)*.425)^2+.425*(2*.425)].
    # Exact U*exp(K) is orthogonal for every real skew K, so bound is global.
    hess=1.45;assert 2*qnorm*((math.sqrt(2)*.425)**2+.425*(2*.425))<hess
    # Generous outward margins for the scalar arithmetic in the proof.
    f0=math.nextafter(fbound*1.001+1e-12,math.inf); d0=math.nextafter(defect*1.001+1e-12,math.inf)
    assert f0<8.5e-7 and d0<.00123
    radius=2e-6; contraction=.00123+1.45*335**2*radius; image=8.5e-7+contraction*radius
    # Use strict, widened rational bounds 0.328 and 1.51e-6.
    assert contraction<.328 and image<1.51e-6
    contraction=.328; image=1.51e-6
    out=dict(scope=__doc__,integer_rows=len(rows),rank=len(piv),nullity=len(ii)-len(piv),dx=dx,dn=dn,du=du,ds=ds,dX=dX,L_inverse_bound=invL,whitening_error=dq,Q_norm_upper=qnorm,f0_upper=f0,J_rounding_and_whitening=jround,J_perturbation_upper=jerr,R_norm_upper=rnorm,derivative_defect_upper=d0,hessian_bound=hess,output_ball_radius=radius,contraction_upper=contraction,self_map_image_upper=image,certified=bool(contraction<1 and image<radius))
    (H/'joint_kl_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
    assert out['certified'],'inconclusive, not a proof'
if __name__=='__main__':main()
