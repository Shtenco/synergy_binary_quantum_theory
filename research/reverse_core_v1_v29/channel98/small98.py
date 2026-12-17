from core98 import *
def reduced(a):return tuple(a[0] if k in A else a[1] if k in B else 0 for k in range(32))
def calc(a,b):
 x=reduced(a);t=reduced(b)
 [(p,q)]=list(pair(x,t))
 u=tuple(sorted(set(I.N.nodes(p)+I.N.nodes(q))))
 F=I.N.raw(x,t,p,q,u)[0];R=I.N.raw(t,x,p,q,u)[0]
 Z=(F-R.conj().T)*(8/9 if p==q else 16/9)
 assert np.linalg.norm(Z.imag)<1e-10
 print(a,b,Z.real.tolist(),flush=True)
if __name__=='__main__':
 calc((2,3),(2,1))
 calc((2,3),(1,2))
