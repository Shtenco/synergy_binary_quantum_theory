"""Robust non-scalar witness throughout the certified local KL root ball.
Uses exact integer V46 support and interval point-matrix operations.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np,json
from fractions import Fraction as F
from pathlib import Path
from interval_b import B,eye,up
from certify_logical_kl import trace_product
from logical_kl import W46
H=Path(__file__).parent
z=np.load(H/'logical_kl_candidate.npz');j=json.loads((H/'logical_kl_exact_certificate.json').read_text());assert j['certified'];active=json.loads((H/'parallel_B_results.json').read_text())['active'];rest=[v for v in range(16) if v not in active]
s=z['S'];s=np.triu(s)+np.triu(s,1).T;X=B(z['X0'])+B(z['N'])@B(z['U'])@B(s);g=X[:64,:].T@X[:64,:]
w=(W46()!=0).astype(np.int64).transpose(active+rest+[16]).reshape(64,1024,3);v=7;ph=1-2*((np.arange(1024)>>(9-rest.index(v)))&1);D=(w[:,:,0]*ph)@w[:,:,0].T-(w[:,:,1]*ph)@w[:,:,1].T;co=D/96;C=B(co,up(abs(co)*2.**-52));m=trace_product(C,g).mul(F(50,59));lo=float(np.nextafter(m.c.item()-m.r.item(),-np.inf));hi=float(np.nextafter(m.c.item()+m.r.item(),np.inf));
# Across exact root ball ||X_exact-X_tilde||_F <= dX + .425*1.415*r.
# Use widened rational upper bound 0.000061. ||X_exact||<.425 and ||X_tilde||<.426.
assert j['dX']+.425*1.415*j['ball_radius']<.000061
# Two diagonal expectations differ by at most 2 * operator compression error.
err=2*.851*.000061/1.18;lower=float(np.nextafter(lo-err,-np.inf));assert lower>0
out=dict(scope=__doc__,vertex=v,sector=1,operator='spin-projector times Z_7',numerical_interval=[lo,hi],exact_root_ball_error_upper=err,non_scalar_diagonal_difference_lower=lower,certified=True)
(H/'mixed_witness_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
