import itertools as it
import sympy as s
I=s.eye(2); X=s.Matrix([[0,1],[1,0]]); Z=s.diag(1,-1)
A=-I/4-Z/2; B=-I/4+Z/4-s.sqrt(3)*X/4; C=-I/4+Z/4+s.sqrt(3)*X/4
pairs={(0,1):A,(2,3):A,(0,2):B,(1,3):B,(0,3):C,(1,2):C}
N={v:[w for w in range(5) if w!=v] for v in range(5)}
def op(v,w,u):
    q=tuple(sorted((N[v].index(w),N[v].index(u))))
    return s.kronecker_product(*[pairs[q] if k==v else I for k in range(5)])
D=[op(v,w,u)-op(w,v,u) for v,w in it.combinations(range(5),2) for u in range(5) if u not in (v,w)]
M=sum((a*a for a in D),s.zeros(32))
p=M.charpoly(); l=p.gen
expected=(l-15)**8*(2*l*l-60*l+405)**2*(2*l*l-60*l+423)**10/4096
assert s.expand(p.as_expr()-expected)==0
print(s.factor(p.as_expr()))
