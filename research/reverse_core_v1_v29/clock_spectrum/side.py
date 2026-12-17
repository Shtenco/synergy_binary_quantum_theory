from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'orbit98_recovery/face_pair'))
from stack import *
q=(4,8)
def sector(j):return tuple(j if k in N.ed(q) else 1 for k in range(32))
E=I.fromI(I.C.block(sector(3),sector(2),q))
a=stack('anchorE',1,2)
b=I.bmat([[transport(2,h)@E@transport(3,h).T] for h in nodes])
g=lambda v:(v&6)|((v&1)<<3)|((v&8)>>3)
U=enclose(sp.kronecker_product(*[rec((1,)*32,g,v) for v in [0,4]]))
perm=np.arange(64).reshape(4,4,4).transpose(0,2,1).ravel()
A=a.kron(I.eye(4))
B=b.kron(I.eye(4))
C=(A@U.T.kron(I.eye(16)))[:,perm]
O=I.zeros(*B.c.shape)
M=I.bmat([[A,B,O],[C,O,B]])
def norm2(z):
 return F(z.normbound())*F(z.T.normbound())
def inverse_test(z,level):
 Y=I.B(np.linalg.pinv(z.c))
 e=norm2(I.eye(z.c.shape[1])-Y@z)
 assert e<F(1,10**12)
 assert (1-F(1,10**6))**2>level**2*norm2(Y)
 print('shape',z.c.shape,'sigma >',level,'defect squared < 1e-12')
inverse_test(M,F(21,1000))
inverse_test(b,F(1,10))
assert norm2(a)<25
# Uniform bound for the LS repair by 1/sigma(b) * ||a||.
print('repair norm squared <=',1+3*50**2)
k=F(14,5)*F(21,1000)**2/3**17
print('weighted residual squared lower',k,float(k))
print('necessary outside contribution squared ratio',float(k/(400*10**18*19**15)))
D=b.T@a
inverse_test(D,F(3,1000))
assert norm2(b)<25
gain=3*F(3,5000)**2/3**17
print('guaranteed squared reduction factor',gain,float(gain))
