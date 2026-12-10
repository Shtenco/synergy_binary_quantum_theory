import sys,json,math
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'bqg_v50'))
import reconstruct_open_E as P
src=Path(P.__file__).with_name('open_E_columns.npz')
with np.load(src) as z:
 keys=z['keys']; inputs=z['input_spins']; blocks=[z[f'b{i}'] for i in range(len(keys))]
# vacuum and square input volumes vanish at every node (at most two active legs).
assert all(np.linalg.norm(P.vol(P.local(tuple(s),0)))<1e-12 for s in inputs)
K=[]; leak=0.; herm=0.
for s,a in zip(keys,blocks):
 s=tuple(s); local=P.local(s,0); v=P.vol(local)
 for l,w in enumerate(P.N[0]):
  assert w>0
 b=P.basis(0,local); x=a.reshape(v.shape[0],-1); y=v@x
 leak+=np.linalg.norm(y-b@(b.conj().T@y))**2
 K.append(y.reshape(a.shape)); herm=max(herm,np.linalg.norm(v-v.conj().T))
E=np.vstack(blocks); Kmat=np.vstack(K); G=Kmat.conj().T@Kmat
sv=np.linalg.svd(Kmat,compute_uv=False); rank=int(sum(sv>1e-10)); c=.47291187558574616
out=dict(scope='Open K=[V,E] on 25 vacuum/square columns, V50 symmetric volume; no charged CK or full KKV.',shape=list(Kmat.shape),rank=rank,singular_values=sv.tolist(),gauss_leak=float(np.sqrt(leak)),volume_hermiticity=herm,column_norms=np.linalg.norm(Kmat,axis=0).tolist(),uniform_K_norm=float(np.linalg.norm(Kmat[:,1:].sum(axis=1))),uniform_correction_K_norm=float(c*np.linalg.norm(Kmat[:,1:].sum(axis=1))),E_K_cross_norm=float(np.linalg.norm(E.conj().T@Kmat)))
np.savez_compressed(Path(__file__).with_name('open_K_columns.npz'),keys=keys,input_spins=inputs,**{f'b{i}':a for i,a in enumerate(K)})
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
