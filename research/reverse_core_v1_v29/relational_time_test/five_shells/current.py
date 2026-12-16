"""Numerical checks of the discrete Green identity on two consecutive cuts.
No value of the true self block or of the exterior forcing is assumed here."""
import json,numpy as np
from pathlib import Path
from ast import literal_eval
from scipy.linalg import block_diag
root=Path(__file__).parent
d=json.loads((root/'blocks.json').read_text())
r=json.loads((root/'chain.json').read_text())
assert all(v['rank_at_least']==32 for v in r['forward_windows'])
assert all(v['rank_at_least']==16 for v in r['ranks'].values())
H=np.zeros((80,80),complex)
for key,w in d.items():
    i,j=literal_eval(key)
    H[16*i-16:16*i,16*j-16:16*j]=1j*np.array(w['center'])/w['denominator']
H+=H.conj().T.copy()
adj=lambda A:A.conj().T
assert np.all(H==adj(H))
I=np.eye(32)
def ports(L):
    return np.block([[I,-1j*L],[I,1j*L]])/np.sqrt(2)
J=block_diag(I,-I)
W=ports(H[:32,32:64])
Z=ports(H[16:48,48:80])
def transfer(d):
    row=H[32:48,:64].copy()
    row[:,32:48]=d
    T=np.vstack([np.eye(64)[16:],-np.linalg.solve(H[32:48,64:],row)])
    Fi=adj(W)@J@W
    Fo=adj(Z)@J@Z
    err=np.linalg.norm(adj(T)@Fo@T-Fi)
    X=np.vstack([W[:32],(Z@T)[32:]])
    Y=np.vstack([W[32:],(Z@T)[:32]])
    S=np.linalg.solve(X.T,Y.T).T
    defect=np.linalg.norm(adj(S)@S-np.eye(64))
    assert max(err,defect)<1e-9
    return S,dict(green_error=err,unitarity_error=defect,
        ordinary_transfer_defect=np.linalg.norm(adj(T)@T-np.eye(64)))
samples=[]
for u in (0,1,-1,3):
    D=1j*u*np.kron(np.eye(8),np.array([[0,1],[-1,0]]))
    S,test=transfer(D)
    if u==0:ref=S
    samples.append(dict(control=u,distance_from_zero_block=np.linalg.norm(S-ref),**test))
assert all(t['distance_from_zero_block']>1 for t in samples[1:])
print(json.dumps(dict(scope='self-block controls only, no physical clock',samples=samples),indent=2))
