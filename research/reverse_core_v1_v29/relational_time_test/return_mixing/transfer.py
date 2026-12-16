"""Independent formula check on the actual central matrices. Numerical only."""
import numpy as np,json
load=np.load('K.npz')
K,H,m=[load[i] for i in ['K','H','m']]
k=179**2/300000000
adj=lambda A:A.conj().T
idx=m>0
S=np.eye(idx.sum())-k*np.linalg.inv(K)[idx,:][:,idx]
h=H[idx,:]
D=np.eye(idx.sum())-h@adj(h)
W=np.linalg.solve(D+S,h)
b=(D-S)@W
z=b+h
assert np.linalg.norm(adj(h)@z)<1e-12
amp=np.linalg.svd(z,compute_uv=False)
assert min(amp)>.000239
assert np.linalg.norm(adj(b)@b-np.eye(171)-adj(z)@z)<1e-11
print(json.dumps(dict(scope='central numerical diagnostic only',amplitude_extremes=[min(amp),max(amp)],
    flux_extremes=[7/32*t*t/(1+t*t) for t in (min(amp),max(amp))],
    homogeneity_error=np.linalg.norm(adj(h)@z)),indent=2))
