"""Independent 64-state check of the order-A^2 extraction (axial two-channel control)."""
import numpy as np
from scipy.linalg import expm
from functools import reduce
from itertools import combinations
d=6
def at(M,i):
    return reduce(np.kron,[M if j==i else np.eye(2) for j in range(d)])
b=[at(np.array([[0.,1.],[0.,0.]]),i) for i in range(d)]
X=[v+v.T for v in b]
n=[v.T@v for v in b]
B=expm((X[0]+X[1])/2)/np.cosh(.5)**2
P=expm(1j*np.pi*sum(n))
K=np.zeros((d,d),complex)
for m in [-1,0,1]:
    p=2*np.pi*m/3
    v=np.exp(1j*p*np.arange(3))/np.sqrt(3)
    T=np.array([[1.,-1.],[-1.,1.]])/2 if m else np.zeros((2,2))
    K+=np.kron(np.outer(v,v.conj()),abs(2*np.sin(p/2))*np.eye(2)+3*(np.eye(2)-T))
c=np.kron(np.exp(2j*np.pi*np.arange(3)/3),[.5,-.5])
pairs=list(combinations(range(d),2))
Q=np.array([(b[i].T@b[j].T)[:,0] for i,j in pairs]).T
z=np.array([c[i]*c[j] for i,j in pairs])
errors=[]
for lam in [0,.6]:
    H=sum(K[i,j]*(b[i].T@b[j]) for i in range(d) for j in range(d))
    H+=lam*sum(n[i]@n[j] for i,j in pairs if i//2==j//2)
    assert np.linalg.norm(H@P-P@H)<1e-11
    for t in [.2,.5,1.]:
        U=expm(-1j*t*H)
        pair=expm(-1j*t*(Q.T@H@Q))@z
        coeff=np.tanh(.5)**2*(pair[0]-z[0]).real
        def direct(A):
            state=reduce(np.kron,[np.array([1.,A*x]) for x in c])
            y=U@state
            return np.sqrt(np.vdot(y,B@y).real/np.vdot(state,B@state).real)
        def even(h):
            return (direct(h)+direct(-h)-2)/(2*h*h)
        est=(4*even(.005)-even(.01))/3
        errors.append(abs(est-coeff))
assert max(errors)<1e-8
print('Full Fock checks:',len(errors),'max absolute discrepancy:',float(max(errors)))
