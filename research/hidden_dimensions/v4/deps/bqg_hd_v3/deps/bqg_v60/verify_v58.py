#!/usr/bin/env python3
"""Self-contained V58 exact support and dyadic rank verifier.
Python 3.10+, numpy, sympy. No historical matrix files required.
Conclusion applies to the declared fixed-Q4 square-spur covariant operator.
"""
import numpy as np, sympy as sy, math,itertools as it,json,time,functools as ft
from fractions import Fraction as Q
from collections import defaultdict
from sympy.physics.wigner import clebsch_gordan
from pathlib import Path
from types import SimpleNamespace
H=Path(__file__).resolve().parent
V=tuple(range(16)); E=tuple(sorted((v,v^(1<<a)) for v in V for a in range(4) if not(v>>a&1))); I={e:i for i,e in enumerate(E)}
N={v:tuple(sorted(v^(1<<a) for a in range(4))) for v in V}
def edge(x,y):return I[tuple(sorted((x,y)))]
def local(s,v):return tuple(s[edge(v,w)] for w in N[v])
@ft.lru_cache(None)
def ms(s):return tuple(range(s,-s-1,-2))
@ft.lru_cache(None)
def ks(s):
    a,b,c,d=s;return tuple(sorted(set(range(abs(a-b),a+b+1,2))&set(range(abs(c-d),c+d+1,2))))
def gd(s,v):return len(ks(local(s,v)))
def nodes(q):return tuple(sorted((0,*q,q[0]^q[1])))
def ed(q):return tuple(edge(x,y) for x,y in [(0,q[0]),(q[0],q[0]^q[1]),(q[0]^q[1],q[1]),(q[1],0)])
def signs(a,b,c):
    r=next(i for i,w in enumerate(N[0]) if w not in (a,b,c));return (-1)**(r+sum(x>y for i,x in enumerate((a,b,c)) for y in (a,b,c)[i+1:]))
P=SimpleNamespace(V=V,E=E,N=N,edge=edge,local=local,ms=ms,ks=ks)
M=SimpleNamespace(nodes=nodes,gd=gd,ed=ed);F=SimpleNamespace(signs=signs)
BITS=112; SCALE=1<<BITS

def ceildiv(a,b):return -((-a)//b)
def q(x):return Q(int(x.p),int(x.q)) if isinstance(x,sy.Rational) else Q(x)
class Interval:
    def __init__(self,a,b=None):self.a=q(a);self.b=q(a if b is None else b);assert self.a<=self.b
    def __add__(self,o):return Interval(self.a+o.a,self.b+o.b)
    def __neg__(self):return Interval(-self.b,-self.a)
    def __sub__(self,o):return self+(-o)
    def __mul__(self,o):
        a=[x*y for x in (self.a,self.b) for y in (o.a,o.b)];return Interval(min(a),max(a))
    def __truediv__(self,o):
        assert not o.a<=0<=o.b
        return self*Interval(1/o.b,1/o.a)
    def sqrt(self):
        assert self.a>=0
        x=math.isqrt((self.a.numerator*SCALE*SCALE)//self.a.denominator)
        y=math.isqrt((self.b.numerator*SCALE*SCALE)//self.b.denominator)
        if Q(y*y,SCALE*SCALE)<self.b:y+=1
        return Interval(Q(x,SCALE),Q(y,SCALE))
    def ball(self):
        lo=(self.a.numerator*SCALE)//self.a.denominator;hi=ceildiv(self.b.numerator*SCALE,self.b.denominator);c=(lo+hi)//2;return c,max(c-lo,hi-c)

class Ball:
    # exact integer center matrix at scale SCALE and uniform absolute radius r/SCALE
    def __init__(self,c,r=0):self.c=np.array(c,dtype=object);self.r=int(r);assert self.c.ndim==2 and self.r>=0
    @property
    def T(self):return Ball(self.c.T,self.r)
    def __add__(self,b):return Ball(self.c+b.c,self.r+b.r)
    def __neg__(self):return Ball(-self.c,self.r)
    def __sub__(self,b):return self+-b
    def __matmul__(self,b):
        a=self.c;c=b.c;n=a.shape[1];assert n==c.shape[0]
        rr=self.r*max(np.sum(abs(c),axis=0),default=0)+b.r*max(np.sum(abs(a),axis=1),default=0)+n*self.r*b.r
        return Ball((a@c)//SCALE,ceildiv(rr,SCALE)+1)
    def kron(self,b):
        a=self.c;c=b.c;rr=self.r*max(abs(c).flat,default=0)+b.r*max(abs(a).flat,default=0)+self.r*b.r
        return Ball(np.kron(a,c)//SCALE,ceildiv(rr,SCALE)+1)
    def mul(self,t):
        if not isinstance(t,Interval):t=Interval(t)
        n,r=t.ball();rr=abs(n)*self.r+r*max(abs(self.c).flat,default=0)+r*self.r
        return Ball((self.c*n)//SCALE,ceildiv(rr,SCALE)+1)
    def norminf_units(self):return int(max(np.sum(abs(self.c),axis=1),default=0)+self.c.shape[1]*self.r)
    def to_float(self):return np.asarray(self.c,dtype=float)/SCALE
    def reindex(self,indices):return Ball(self.c[np.ix_(indices,indices)],self.r)

def mat(vals,shape):
    cs=[];rs=[]
    for x in vals:
        if not isinstance(x,Interval):x=Interval(x)
        c,r=x.ball();cs.append(c);rs.append(r)
    return Ball(np.array(cs,dtype=object).reshape(shape),max(rs,default=0))
def eye(n):return Ball(np.eye(n,dtype=object)*SCALE)
def zeros(a,b):return Ball(np.zeros((a,b),dtype=object))
def kron(xs):
    a=eye(1)
    for b in xs:a=a.kron(b)
    return a

@ft.lru_cache(None)
def cg(a,b,c,m,n,p):
    if m+n!=p:return sy.S.Zero
    return clebsch_gordan(*[sy.Rational(x,2) for x in (a,b,c,m,n,p)])
def real_alg(x):
    # Clebsch-Gordan expressions and their products have rational squares.
    if x==0:return Interval(0)
    if x.is_Rational:return Interval(x)
    z=sy.simplify(x*x);assert z.is_Rational and z>0
    y=Interval(z).sqrt();assert x.is_positive or x.is_negative
    return y if x.is_positive else -y
@ft.lru_cache(None)
def leg(s,t,i):return mat([real_alg(cg(s,1,t,m,1-2*i,n)) for n in P.ms(t) for m in P.ms(s)],(t+1,s+1))
@ft.lru_cache(None)
def basis(v,s):
    dim=math.prod(x+1 for x in s);ks=P.ks(s);vals=[]
    for ix in it.product(*[range(x+1) for x in s]):
        # Incoming epsilon sends old index (s-i) to row i with sign (-1)^i.
        idx=tuple(s[i]-x if w<v else x for i,(x,w) in enumerate(zip(ix,P.N[v])));phase=(-1)**sum(x for x,w in zip(ix,P.N[v]) if w<v)
        m=[P.ms(x)[j] for x,j in zip(s,idx)];p=m[0]+m[1]
        for k in ks:
            z=sy.S.Zero
            if sum(m)==0 and abs(p)<=k and (k-p)%2==0:z=phase*(-1)**((k-p)//2)*cg(s[0],s[1],k,m[0],m[1],p)*cg(s[2],s[3],k,m[2],m[3],-p)/sy.sqrt(k+1)
            vals.append(real_alg(z))
    return mat(vals,(dim,len(ks)))

spectral=[]
@ft.lru_cache(None)
def vol_sorted(s):
    assert s==tuple(sorted(s));x=sy.Symbol('x');m=[]
    for j in s:
        a=sy.zeros(j+1);b=sy.zeros(j+1)
        for i in range(1,j+1):a[i-1,i]=j-i+1;b[i,i-1]=i
        m.append(((a+b)/2,(b-a)/2,sy.diag(*[sy.Rational(j,2)-i for i in range(j+1)])))
    d=math.prod(j+1 for j in s);R=sy.zeros(d)
    # Q=iR in the non-orthonormal polynomial-spin basis with scale sqrt(binomial(j,i)).
    for r in range(4):
        tri=[i for i in range(4) if i!=r]
        for p in it.permutations(range(3)):
            a=[sy.eye(j+1) for j in s]
            for i,l in enumerate(tri):a[l]=m[l][p[i]]
            R+=sy.Rational((-1)**(r+1+sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))),4)*sy.kronecker_product(*a)
    Z=-R*R;inds=list(it.product(*[range(j+1) for j in s]));groups=defaultdict(list)
    for i,k in enumerate(inds):groups[sum(k)].append(i)
    p=sy.Poly(1,x)
    for ids in groups.values():p=sy.lcm(p,sy.Poly(Z.extract(ids,ids).charpoly(x).as_expr(),x).sqf_part())
    # Verify the annihilating polynomial, not just a numerical eigenvalue list.
    A=sy.zeros(d)
    for c in p.all_coeffs():A=A*Z+c*sy.eye(d)
    assert A==sy.zeros(d)
    roots=p.intervals(eps=sy.Rational(1,2**(BITS+20)));assert len(roots)==p.degree() and all(m==1 for _,m in roots)
    ri=[Interval(a,b) for (a,b),_ in roots];assert all(a.a>=0 for a in ri)
    # Spectral polynomial interpolation for V=(Q^2)^(1/4).
    # Each factor interval encloses the exact eigenvalue and all coefficient operations.
    co=[Interval(0) for _ in ri]
    for i,r in enumerate(ri):
        if r.a==r.b==0:continue
        f=[r.sqrt().sqrt()];den=Interval(1)
        for j,z in enumerate(ri):
            if j==i:continue
            g=[Interval(0) for _ in range(len(f)+1)]
            for k,a in enumerate(f):g[k]=g[k]-a*z;g[k+1]=g[k+1]+a
            f=g;den=den*(r-z)
        for k,v in enumerate(f):co[k]=co[k]+v/den
    # Exact rational powers of Z; interval evaluation entry by entry.
    Zp=[sy.eye(d)]
    for k in range(1,len(co)):Zp.append(Zp[-1]*Z)
    ds=[math.prod(math.comb(j,i) for j,i in zip(s,k)) for k in inds];vals=[]
    for i,j in it.product(range(d),repeat=2):
        a=Interval(0)
        for k,c in enumerate(co):
            if Zp[k][i,j]:a=a+c*Interval(Zp[k][i,j])
        vals.append(a*Interval(Q(ds[i],ds[j])).sqrt())
    B=mat(vals,(d,d))
    spectral.append(dict(spins=s,dimension=d,annihilating_polynomial=str(p.as_expr()),root_intervals=[[str(a.a),str(a.b)] for a in ri],entry_radius_units=B.r));return B
@ft.lru_cache(None)
def vol(s):
    # Q is alternating in the four legs, so Q^2 is permutation covariant.
    p=tuple(sorted(range(4),key=lambda i:s[i]));s0=tuple(s[i] for i in p);d0=tuple(x+1 for x in s0);inds=[np.ravel_multi_index(tuple(ix[i] for i in p),d0) for ix in it.product(*[range(x+1) for x in s])]
    return vol_sorted(s0).reindex(inds)
@ft.lru_cache(None)
def cv(s,l):
    V=vol(s);d=V.c.shape[0];out=[[V if i==j else zeros(d,d) for j in range(2)] for i in range(2)];x=s[l]
    for y in (x-1,x+1):
        if y<0:continue
        t=list(s);t[l]=y;t=tuple(t);W=vol(t);w=Q(y+1,x+1);L=[kron([leg(y,x,i) if k==l else eye(a+1) for k,a in enumerate(t)]) for i in range(2)]
        for i,j in it.product(range(2),repeat=2):out[i][j]=out[i][j]-(L[i]@W@L[j].T).mul(w)
    return out
@ft.lru_cache(None)
def localmat(v,s,ops):
    # The square acts on distinct legs at each vertex, so tensor product is exact.
    z=[eye(a+1) for a in s];ss=list(s)
    for x,y,si,so,i,j in ops:
        l=P.N[v].index(y if x==v else x);assert ss[l]==si
        a=leg(si,so,i if v==x else j) if x<y else leg(so,si,j if v==y else i).T
        z[l]=a@z[l];ss[l]=so
    return kron(z)
@ft.lru_cache(None)
def projected(v,si,so,ops):return basis(v,so).T@localmat(v,si,ops)@basis(v,si)

def eball(s,t,a,b):
    # H_E/i = +(1/3) sum signed orientations: exact V55 convention.
    ns=M.nodes((a,b));ls={v:P.local(s,v) for v in ns};lt={v:P.local(t,v) for v in ns};bi=basis(0,ls[0]);bo=basis(0,lt[0]);di=math.prod(M.gd(s,v) for v in ns);do=math.prod(M.gd(t,v) for v in ns);out=zeros(do,di)
    ci=[[zeros(bi.c.shape[0],bi.c.shape[0]) for j in range(2)] for i in range(2)];co=[[zeros(bo.c.shape[0],bo.c.shape[0]) for j in range(2)] for i in range(2)]
    for c in P.N[0]:
        if c in (a,b):continue
        sg=F.signs(a,b,c);l=P.N[0].index(c);vi,vo=cv(ls[0],l),cv(lt[0],l)
        for i,j in it.product(range(2),repeat=2):ci[i][j]=ci[i][j]+vi[i][j].mul(sg);co[i][j]=co[i][j]+vo[i][j].mul(sg)
    # Multiplying input Gauss basis into ci before loop saves work.
    ci=[[a@bi for a in r] for r in ci];co=[[bo.T@a for a in r] for r in co]
    for orientation,path in [(1,(0,a,a^b,b,0)),(-1,(0,b,a^b,a,0))]:
        edges=list(zip(path,path[1:]));amp=Q(1)
        for x,y in edges:
            i=P.edge(x,y);amp*=Q(s[i]+1,t[i]+1) if x<y else Q(t[i]+1,s[i]+1)
        weight=Interval(amp).sqrt()*Interval(Q(orientation,3))
        for idx in it.product(range(2),repeat=5):
            ops={v:[] for v in ns}
            for (x,y),i,j in zip(edges,idx[:-1],idx[1:]):
                k=P.edge(x,y);op=(x,y,s[k],t[k],i,j);ops[x].append(op);ops[y].append(op)
            l0=localmat(0,ls[0],tuple(ops[0]));i,j=idx[0],idx[-1];src=bo.T@l0@ci[j][i]+co[j][i]@l0@bi
            z=src
            for v in ns[1:]:z=z.kron(projected(v,ls[v],lt[v],tuple(ops[v])))
            out=out+z.mul(weight)
    return out

G=[tuple(sum(((v>>a)&1)<<p[a] for a in range(4))^z for v in V) for p in it.permutations(range(4)) for z in V]
def move(s,g):
    t=[0]*32
    for i,(v,w) in enumerate(E):t[edge(g[v],g[w])]=s[i]
    return tuple(t)
def patterns(root):
    squares=[]
    for a,b in it.combinations(range(4),2):
        u=root^(1<<a);v=root^(1<<b);w=u^(1<<b);c=np.zeros(32,dtype=np.int16)
        for x,y in ((root,u),(u,w),(w,v),(v,root)):c[edge(x,y)]=1
        squares.append(c)
    return [('E',x) for x in squares]+[('B',a+b) for a,b in it.combinations_with_replacement(squares,2)]
def brute(t,active,root):
    d=np.abs(np.array(active,dtype=np.int16)-np.array(t,dtype=np.int16));sp={edge(root,root^(1<<k)) for k in range(4)};keep=np.array([i not in sp for i in range(32)]);out=set()
    for kind,c in patterns(root):
        ok=np.all((d&1)==(c&1),axis=1)&np.all(d[:,keep]<=c[keep],axis=1)
        for i in np.flatnonzero(ok):out.add((kind,active[i]))
    return out

def main():
    data=json.loads((H/'witnesses.json').read_text());W=data['witnesses'];assert len(W)==32
    orbits={w['orbit']:{move(tuple(w['source']),g) for g in G} for w in W};active=set().union(*orbits.values());assert len(active)==sum(map(len,orbits.values()))==8281
    assert sum(math.prod(gd(s,v) for v in V) for s in active)==170328064
    pat0={(k,tuple(c)) for k,c in patterns(0)}
    for g in G:
        ep=[edge(g[v],g[w]) for v,w in E];per=[ep.index(i) for i in range(32)];r=g[0]
        assert {(k,tuple(c[i] for i in per)) for k,c in pat0}=={(k,tuple(c)) for k,c in patterns(r)}
        assert {ep[edge(0,w)] for w in N[0]}=={edge(r,w) for w in N[r]}
    out=[]
    for w in W:
        tag=w['orbit'];s=tuple(w['source']);t=tuple(w['output']);assert brute(t,sorted(active),0)=={('E',s)};assert all(gd(t,v) for v in V)
        A=eball(s,t,*w['square']);assert A.c.shape==(w['rows'],w['columns']);Y=Ball(np.array([int(Q(float(x))*SCALE) for x in np.linalg.pinv(A.to_float()).flat],dtype=object).reshape(A.c.shape[::-1]));delta=(eye(A.c.shape[1])-Y@A).norminf_units();assert delta<SCALE
        transformed={(g[0],move(s,g),move(t,g)) for g in G};assert {x for _,x,_ in transformed}==orbits[tag];assert {r for r,_,_ in transformed}==set(V)
        active-=orbits[tag];rec=dict(orbit=tag,rows=A.c.shape[0],columns=A.c.shape[1],inverse_defect_bound_units=delta,defect_bound=float(Q(delta,SCALE)),entry_radius_units=A.r,remaining=len(active));out.append(rec);print(rec,flush=True)
    assert not active and len(out)==32
    (H/'standalone_results.json').write_text(json.dumps(dict(scope=data['scope'],bits=BITS,certificates=out,spectral_polynomials=spectral),indent=2)+'\n')
    print('PASS: 32 exact local injectivity and support certificates; conditional joint kernel zero on the declared carrier.')
if __name__=='__main__':main()
