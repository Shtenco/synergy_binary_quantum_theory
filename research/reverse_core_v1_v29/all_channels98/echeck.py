"""Recompute both E blocks and verify zero-channel agreement."""
from verify import *
from small98 import reduced
for a,b in [((2,3),(1,3)),((2,3),(2,2))]:
 X,R=E(a,b)
 path=Path('all98/e'+''.join(map(str,a+b))+'.json')
 Y,S0=map(lambda x:np.array(x,object),json.loads(path.read_bytes()))
 assert X.shape==Y.shape and np.all(abs(X-Y)<=R+S0)
 s,t=reduced(a),reduced(b)
 [q]=[q for q in f.QS if N0.valid(s,t,q)]
 M=C.block(s,t,q)
 Y,S0=decode(list(M.shape),[[j,v.l,v.h] for j,v in enumerate(M.flat)])
 assert np.all(abs(X[0]-9*Y)<=R[0]+9*S0)
 print(a,b,X.shape,'max rad',np.max(R.astype(float)/(9*D)),flush=True)
