"""Compressed first-shell lift. Run after replaying return_mixing in a temporary directory."""
from fractions import Fraction as F
import json, numpy as np
from pathlib import Path
assert __debug__
z=np.load('K.npz'); K=z['K']; idx=z['m']>0; H=z['H'][idx]
cert=json.loads(Path('cert.json').read_text())
k=F(32041,300000000)
a=F(cert['invariant_gram_min_gt'])
s2=1-k/a
assert a==F(109,10000) and s2>F(99,100)
n=2297
assert H.shape==(n,171) and K.shape==(2864,2864)
S2=np.eye(n)-float(k)*np.linalg.inv(K)[idx][:,idx]
S2=(S2+S2.conj().T)/2
D=np.eye(n)-H@H.conj().T
G=(D+S2)/2
e=np.linalg.eigvalsh(G)
U=np.linalg.inv(G)
# phi = (Z D U + Q S U)/sqrt(2) in the orthogonal frame of frame.md
res=np.linalg.norm(G@U-np.eye(n))
assert e[0]>float(s2/2) and e[-1]<1 and res<1e-10
print(json.dumps(dict(scope='weighted input branch; all outputs through shell 1 only',
 count=n,gram_lower=str(s2/2),norm_squared_upper=str(2/s2),
 eigenvalues_center=[float(e[0]),float(e[-1])],lift_norm_center=float(1/np.sqrt(e[0])),
 right_inverse_residual_F=float(res),full_kernel_verified=False),indent=2))
np.savez('lift2297.npz',U=U,D=D,S2=S2)
