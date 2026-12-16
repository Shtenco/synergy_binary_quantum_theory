"""Verify K and off-diagonal inverse mixing with conservative Frobenius budgets.
See README for input enclosures and binary64 assumptions. Run without -O.
"""
import numpy as np,json
from fractions import Fraction as F
from pathlib import Path
assert __debug__
f=np.load('K.npz')
K,H,m=[f[i] for i in ('K','H','m')]
assert K.shape==(2864,2864) and H.shape==(2864,171) and sum(m>0)==2297
assert np.linalg.norm(H[m==0])==0
adj=lambda A:A.conj().T
norm=np.linalg.norm
k=F(179,10000)**2/3
# Decimal test targets deliberately rounded away from measured values.
rad=F(33,10**10)
base=F(813,1000)
source=24*(2*base+rad)*rad
construction=F(1,10**8)
assert source+construction<F(15,10**8)
assert norm(K)<8 and norm(H)<14
assert norm(K-adj(K))<1e-11
def chol(A,level,sgn):
    R=sgn*(A+adj(A))/2-sgn*level*np.eye(len(A))
    L=np.linalg.cholesky(R)
    return float(norm(sgn*(A-level*np.eye(len(A)))-L@adj(L))),float(norm(L))
lower=chol(K,.01093,1)
upper=chol(K,.35527,-1)
assert max(lower[0],upper[0])<1e-10 and max(lower[1],upper[1])<35
# 64*(n+2)*2^-53 for complex products. Factor 2 and additive
# slack for residual formation, norm, inputs and underflow.
dot=F(64*(2864+2),2**53)
assert 2*dot*35**2+F(1,10**9)<F(6,10**8)
kmin=F(109,10000);kmax=F(356,1000)
assert F(1093,100000)-F(21,10**8)>kmin
assert F(35527,100000)+F(21,10**8)<kmax
Y=np.linalg.solve(K,float(k)*H)
err=norm(K@Y-float(k)*H)
assert norm(Y)<.027 and err<1e-12
# H is an isometry in exact arithmetic. Include its assembly error.
hErr=F(1,10**9)
solveErr=(F(15,10**8)*F(27,1000)+F(1,10**10)+k*hErr)/kmin
assert solveErr<F(4,10**7)
U=adj(H)@Y
M=Y-H@U
M[m==0]=0
assert norm(U)<.027 and norm(M)<.03
# Orthogonal projection is nonexpansive; product and H errors are <1e-8.
assert 2*dot*14*F(27,1000)*16+2*hErr*F(27,1000)+F(1,10**10)<F(1,10**8)
leak=adj(M)@M
lo=chol(leak,.000240**2,1)
hi=chol(leak,.003410**2,-1)
assert max(lo[0],hi[0])<1e-17 and max(lo[1],hi[1])<.06
assert 2*dot*(F(3,100)**2+F(6,100)**2)+F(1,10**16)<F(3,10**13)
gap=F(3,10**13)
assert F(240,10**6)**2-gap>F(2399,10**7)**2
assert F(341,10**5)**2+gap<F(3411,10**6)**2
ell=F(239,10**6)
assert F(2399,10**7)-solveErr-F(1,10**8)>ell
assert F(3411,10**6)+solveErr+F(1,10**8)<F(342,10**5)
s=1-k/kmin
delta=2*s/(1+s)
assert delta>F(995,1000)
sigma=ell
assert sigma>F(23,10**5)
flux=F(7,32)*sigma**2/(1+sigma**2)
assert flux>F(12,10**9)
np.savez_compressed('mix.npz',M=M,H=H,m=m)
print(json.dumps(dict(scope='V26 selected invariant KKV return row, no full projection',
    dimension=len(K),active=int(sum(m>0)),homogeneous=H.shape[1],
    center_cholesky=[lower,upper],interval_gram_error_plus_assembly=str(source+construction),
    invariant_gram_min_gt=str(kmin),invariant_gram_max_lt=str(kmax),
    solve_defect_display=float(err),solve_error_bound=str(solveErr),
    mixing_cholesky=[lo,hi],mixing_rank=171,mixing_sigma_gt=str(ell),mixing_sigma_lt='0.00342',
    prediction_delta_Y_min_nonzero_gt=str(delta),prediction_rank_Y=2126,
    output_mixing_sigma_gt=str(sigma),conditional_flux_increase_gt=str(flux),
    singular_values_display=np.linalg.svd(M,compute_uv=False).tolist()),indent=2))
