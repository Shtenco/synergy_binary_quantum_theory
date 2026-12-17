import sys,itertools as it,json,math
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,sys.argv[1])
import interval_b as I,parallel_B as N,numpy as np
data=json.loads(Path('private_kkv.json').read_text())
row,s,t,(j,k),a,b=next(x for x in data if x[3][0]==x[3][1])
s,t=tuple(map(int,s)),tuple(map(int,t))
q=list(it.combinations((1,2,4,8),2))[j];union=N.nodes(q)
print('row',row,'shape',b,a,'q',q,flush=True)
L=I.raw(s,t,q,q,union);R=I.raw(t,s,q,q,union)
A=(L-R.T).mul(F(8,9))
assert A.c.shape==(b,a)
u,d,v=np.linalg.svd(A.c,full_matrices=False)
print('singular_values',d,flush=True)
# Certify rank on orthonormal-proposal subspace, never infer rank from numerical singular values.
for r in range(b,0,-1):
    Z=I.B(u[:,:r].T);Y=I.B(np.linalg.pinv((Z@A).c))
    def norm2(z):return F(z.normbound())*F(z.T.normbound())
    defect=norm2(I.eye(r)-Z@A@Y)
    if defect>=F(1,10**8):continue
    low=F(1,10**6)
    if low**2*norm2(Y)*norm2(Z)>F(9999,10000)**2:continue
    print('CERTIFIED rank >=',r,'sigma_r >',low,'defect squared',float(defect),flush=True)
    Path('private_block.json').write_text(json.dumps(dict(row=row,source=''.join(map(str,s)),target=''.join(map(str,t)),square=q,shape=[b,a],rank_lower=r,sigma_lower=str(low),defect_squared_upper=str(defect),center=A.c.tolist(),radius=A.r.tolist(),left=Z.c.tolist(),right=Y.c.tolist()),indent=1)+'\n')
    break
else:raise RuntimeError('no certificate')
