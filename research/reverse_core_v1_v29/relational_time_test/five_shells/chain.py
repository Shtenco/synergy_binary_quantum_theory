"""All strict shell changes within a uniform face, root 0, axes (4,8).
Output is Im Hbar only, omitting all within-shell and external terms."""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,sys.argv[1])
import interval_b as I
import numpy as np
q=(4,8)
def face(j):return tuple(j if i in I.N.ed(q) else 1 for i in range(32))
def read(name):
    f=json.loads((Path(sys.argv[2])/(name+'.json')).read_text())
    return I.B(np.array(f['center'],float)/f['denominator'],np.array(f['radius'],float)/f['denominator']+1e-14)
def pack(M):
    D=2**50
    c=np.rint(M.c*D).astype(int)
    w=[[math.ceil(F(float(y))*D+abs(F(float(x))*D-int(m))) for x,y,m in zip(a,b,d)] for a,b,d in zip(M.c,M.r,c)]
    return dict(center=c.tolist(),radius=w,denominator=D)
B={(2,1):read('anchorE'),(3,1):-read('face3').T,(4,2):-read('face4').T,
   (4,3):-read('cross').T,(5,3):-read('face5').T}
for j in (2,4):
    B[j+1,j]=I.fromI(I.C.block(face(j),face(j+1),q))
assert len(B)==7
Z=I.zeros(16,16)
def entry(i,j):
    if i<j:return -entry(j,i).T
    return B.get((i,j),Z)
def rank(M):
    import scipy.linalg as la
    sv=np.linalg.svd(M.c,compute_uv=False)
    piv=la.qr(M.c,pivoting=True,mode='economic')[2]
    for r in range(int(sum(sv>1e-9)),0,-1):
        G=M[:,piv[:r]]
        Y=I.B(np.linalg.pinv(G.c))
        err=(I.eye(r)-Y@G).normbound()
        if err<1:return dict(rank_at_least=r,defect_upper=err,columns=list(map(int,piv[:r])),minimum_numeric=float(sv[-1]))
    return dict(rank_at_least=0)
H=I.bmat([[entry(i,j) for j in range(1,6)] for i in range(1,6)])
assert np.all(H.c==-H.c.T)
window=[rank(I.bmat([[entry(i,j) for j in (k,k+1)] for i in (k+2,k+3)])) for k in (1,2)]
results=dict(scope='one face, one root, strict shell changes only',off_diagonal=rank(H),forward_windows=window,
    ranks={str(pair):rank(M) for pair,M in B.items()})
Path('chain.json').write_text(json.dumps(results,indent=2)+'\n')
Path('blocks.json').write_text(json.dumps({str(pair):pack(M) for pair,M in B.items()},separators=(',',':'))+'\n')
