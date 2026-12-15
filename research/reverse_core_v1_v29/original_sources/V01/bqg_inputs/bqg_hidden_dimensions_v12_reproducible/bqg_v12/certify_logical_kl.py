"""A posteriori existence certificate for exact selected-row isometric repair
with scalar V46 spin-sector labels. Assumes interval_b and exact_A enclosures.
Orthogonal tangent correction in four directions, rigorous contraction test.
Does NOT certify products of spin-label and spectator error algebras.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np, math,json
from fractions import Fraction as F
from pathlib import Path
from interval_b import B,up,gamma,eye,scalar
from logical_kl import W46
H=Path(__file__).parent

def fro(a):
    v=up(abs(a.c)+a.r);z=up(v*v);return float(up(np.sqrt(up(np.sum(z)*(1+gamma(z.size))))))
def pos(a,mu,margin=1e-5):
    # A >= mu I via L L^T + margin I, with residual bounded in spectral norm
    # by infinity norm of a symmetric enclosure.
    n=a.c.shape[0];shift=mu+margin;L=B(np.linalg.cholesky((a.c+a.c.T)/2-shift*np.eye(n)));D=a-L@L.T-eye(n).mul(F(float(shift)));err=D.normbound();assert err<margin*.99,(mu,err,margin)
    return err

def polar_bound(M):
    d=fro(M.T@M-eye(M.c.shape[1]));assert d<.5;return d

def trace_product(C,G):
    n=C.c.shape[0];return B(np.ones((1,n*n)))@(C.mul(G)).reshape(n*n,1)
def main():
    a=np.load(H/'exact_A_intervals.npz');b=np.load(H/'kkv_interval_matrix.npz');A=B(a['center'],a['radius']);BB=B(b['center'],b['radius']);z=np.load(H/'logical_kl_candidate.npz');x=B(z['X0']);n=B(z['N']);u=B(z['U']);ss=z['S'].copy();ss=np.triu(ss)+np.triu(ss,1).T;S=B(ss)
    # certified sigma_min(A) > .30, exact norm bounds for numerical factors
    pos(A@A.T,.30**2,1e-4);pos(eye(64).mul(F(.4146**2))-x.T@x,0,1e-6);pos(S,.089,1e-4);pos(eye(64).mul(F(.423))-S,0,1e-4)
    Y=B(-np.linalg.solve(z['A']@z['A'].T,z['B']));r=fro(A@x+BB);rs=fro(x-A.T@Y);dx=float(up(r/.30+rs));assert dx<.0003
    # X0 exact lies in rowspace. Orthogonal projection of N into ker A,
    # followed by polar normalization, yields exact N within dn.
    dn0=float(up(fro(A@n)/.30));dng=float(up(fro(n.T@n-eye(64))+(2*1.0001+dn0)*dn0));assert dng<.5
    dn=float(up(dn0+dng));du=polar_bound(u)
    assert dn<1e-8 and du<1e-8
    # exact c = 9/50. Sylvester bound for positive square roots.
    assert .4146+dx<.415
    ds0=fro(eye(64).mul(F(9,50))-x.T@x-S@S)
    # sqrt(.18-.415^2)>.088; sigma_min(S)>.089, hence denominator>.177
    ds=float(up((ds0+(2*.4146+dx)*dx)/.177));assert ds<.01
    # Exact W46 integer support contraction. C5 uses 1/192, exact fifth zero.
    active=json.loads((H/'parallel_B_results.json').read_text())['active'];rest=[v for v in range(16) if v not in active];w=(W46()!=0).astype(np.int64).transpose(active+rest+[16]).reshape(64,1024,3)
    D=np.einsum('api,bpj->ijab',w,w,optimize=True);cc=np.stack([D[0,0]-D[2,2],D[1,1]-D[2,2],D[0,1],D[0,2],D[1,2]]);cc=cc+cc.transpose(0,2,1);assert np.all(cc[4]==0)
    Cs=[]
    for i in range(4):
        co=cc[i]/192;rad=up(np.abs(co)*2.**-52);Cs.append(B(co,rad))
    cn=float(up(math.sqrt(sum(fro(c)**2 for c in Cs))));assert cn<.32
    # Numerical X expression recomputed in interval arithmetic from point factors.
    X=x+n@u@S;XX=X[:64,:];f0=np.concatenate([trace_product(c,XX.T@XX).c.ravel() for c in Cs]);f0b=B(f0,np.array([trace_product(c,XX.T@XX).r.item() for c in Cs]))
    # exact X0+N U S at the origin differs by dx+dn||S||+...+ds.
    dX=float(up(dx+.425*dn+.425*1.0001*du+1.0002*ds+fro(B(np.zeros(X.c.shape),X.r))));
    fbound=float(up(fro(f0b)+cn*(.425+.426)*dX));
    # Four tangent directions orthonormal in lower-triangle coordinates.
    Cnum=cc[:4]/192;U=z['U'];N=z['N'];G=np.stack([2*(N[:64]@U).T@X.c[:64]@c@ss.T for c in Cnum]);G=G-G.transpose(0,2,1);inds=np.tril_indices(64,-1);J=G[:,inds[0],inds[1]];uu,sv,vh=np.linalg.svd(J,full_matrices=False);Ks=[]
    for row in vh:
        k=np.zeros((64,64));k[inds]=row;Ks.append(k-k.T)
    # For any t, ||K(t)||_F <= 1.415 ||t||_2 (Gram bound).
    kk=B(np.stack([k.ravel() for k in Ks]));gk=(kk@kk.T).normbound();assert gk<1.415**2
    deriv=[]
    for k in Ks:
        dXX=(n@u@B(k)@S)[:64,:];M=XX.T@dXX+dXX.T@XX;deriv.append([trace_product(c,M) for c in Cs])
    JJ=B(np.array([[deriv[j][i].c.item() for j in range(4)] for i in range(4)]),np.array([[deriv[j][i].r.item() for j in range(4)] for i in range(4)]))
    inv=B(np.linalg.inv(JJ.c));invnorm=float(up(math.sqrt((inv.T@inv).normbound())));assert invnorm<2000
    # derivative perturbation bound: exact exp(K) derivative at origin K.
    ddX=float(up(1.415*(.425*dn+.425*1.0001*du+1.0002*ds)))
    dj=float(up(2*cn*(.602*dX+.426*ddX)));e0=float(up((eye(4)-inv@JJ).normbound()*2+invnorm*dj))
    # For skew K(t), exponentials are orthogonal. First and second Fréchet
    # derivatives bounded by products of tangent norms via Duhamel formula.
    # ||dX||_F <= .425*1.415; ||d^2 X||_F <= .425*1.415^2.
    # f Hessian <= 2 cn[(.425*1.415)^2+.425^2*1.415^2] < .47.
    L=.47;assert 2*cn*((.425*1.415)**2+.425**2*1.415**2)<L
    eta=float(up(invnorm*fbound));success=False
    for rr in (0.0001,.0002,.0003,.0005,.0007,.001,.0015,.002):
        k=float(up(e0+invnorm*L*rr));image=float(up(eta+k*rr))
        if k<1 and image<rr:success=True;break
    out=dict(scope=__doc__,exact_C5_zero=True,dx=dx,dn=dn,du=du,ds=ds,dX=dX,f0_bound=fbound,jacobian_perturbation=dj,inverse_norm_upper=invnorm,initial_derivative_defect=e0,hessian_bound=L,eta=eta,ball_radius=rr,contraction_bound=k,self_map_image_bound=image,certified=success)
    (H/'logical_kl_exact_certificate.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(H/'logical_kl_tangent_certificate.npz',K=np.array(Ks),J=JJ.c,J_radius=JJ.r,C_integer=cc,approximate_inverse=inv.c)
    print(json.dumps(out,indent=2));assert success,'inconclusive, NOT proof'
if __name__=='__main__':main()
