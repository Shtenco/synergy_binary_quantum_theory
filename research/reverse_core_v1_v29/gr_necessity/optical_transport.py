"""Symbolic check for arbitrary smooth 2x2 transverse Rosen metric, including cross polarization."""
import sympy as s
u,v,x,y=s.symbols("u v x y")
X=[u,v,x,y]
a,b,c=[s.Function(i)(u) for i in "abc"]
G=s.Matrix([[a,c],[c,b]])
g=s.diag(s.Matrix([[0,-1],[-1,0]]),G)
gi=g.inv()
def gamma(i,j,k):
    return sum(gi[i,l]*(g[l,j].diff(X[k])+g[l,k].diff(X[j])-g[j,k].diff(X[l])) for l in range(4))/2
def ric(i,j):
    return sum(gamma(m,i,j).diff(X[m])-gamma(m,i,m).diff(X[j])+
               sum(gamma(m,m,n)*gamma(n,i,j)-gamma(m,j,n)*gamma(n,i,m) for n in range(4))
               for m in range(4))
L=G.inv()*G.diff(u)/2
theta=s.trace(L)
assert s.cancel(theta-G.det().diff(u)/(2*G.det()))==0
for i in range(4):
    for j in range(4):
        expected=-theta.diff(u)-s.trace(L*L) if i==j==0 else 0
        assert s.cancel(ric(i,j)-expected)==0
print("Rosen Ricci 16/16, expansion identity verified")
# For G = diag(1+h,1-h), the shape variable is beta = atanh(h)/2.
A,k=s.symbols('A k',positive=True)
h=A*s.cos(k*u)
beta=s.atanh(h)/2
assert s.simplify(beta.diff(u)**2*(1-h*h)**2-A*A*k*k*s.sin(k*u)**2/4)==0
assert s.simplify(s.integrate(s.sin(k*u)**2,(u,0,2*s.pi/k))*k/(2*s.pi))==s.Rational(1,2)
print("Mean focusing lower bound coefficient 1/4 verified")
