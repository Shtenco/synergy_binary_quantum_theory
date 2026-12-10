import itertools as it
import sympy as sp
vs=range(16)
G=[]
for p in it.permutations(range(4)):
    odd=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2
    for t in vs:
        q=tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in vs)
        G.append((q,65535*odd))
def orbit(s):
    ones=[i for i in vs if s>>i&1]
    return sorted({sum(1<<q[i] for i in ones)^c for q,c in G})
O=[orbit(s) for s in (1782,6030,1020)]
union=set().union(*map(set,O))
print('orbits',list(map(len,O)),len(union),'distance',min((s^t).bit_count() for s in union for t in union if s!=t),flush=True)
logical={s:i for i,o in enumerate(O) for s in o}
def comp(f,z):
    A=[[0]*3 for _ in range(3)]
    for j,o in enumerate(O):
        for s in o:
            i=logical.get(s^f)
            if i is not None:A[i][j]+=(-1)**((s&z).bit_count()%2)
    return A
def scalar(A):return all(A[i][j]==(A[0][0] if i==j else 0) for i in range(3) for j in range(3))
for k in range(4):
    n=bad=0
    for sites in it.combinations(vs,k):
        for labels in it.product('XYZ',repeat=k):
            f=sum(1<<i for i,p in zip(sites,labels) if p in 'XY')
            z=sum(1<<i for i,p in zip(sites,labels) if p in 'YZ')
            n+=1;bad+=not scalar(comp(f,z))
    print('Pauli weight count failures',k,n,bad,flush=True)
def mask(sites):return sum(1<<i for i in sites)
for f,z in [(0,mask((0,1,6,7))),(0,mask((0,1,2,3))),(mask((0,1,6,7)),0)]:print('witness',f,z,comp(f,z),flush=True)
S=[s for s in range(65536) if s.bit_count()==8]
R=[]; owner={}
for s in S:
    if s in owner:continue
    o=orbit(s);j=len(R);R.append(o);owner.update({x:j for x in o})
E=[(1<<a)|(1<<(a^(1<<d))) for a in vs for d in range(4) if not (a>>d)&1]
T=sp.zeros(len(R))
for i,o in enumerate(R):
    for e in E:
        if (o[0]&e).bit_count()==1:T[i,owner[o[0]^e]]+=1
D=sp.diag(*map(len,R));V=sp.eye(len(R))[:,[owner[o[0]] for o in O]]
assert D*T==T.T*D
M2=V.T*D*T**2*V/96;M4=V.T*D*T**4*V/96
print('orbit quotient',len(R),'first',V.T*D*T*V/96,'second',M2,'commutator',M2*M4-M4*M2,flush=True)
W=V;cols=V;ranks=[3]
while True:
    W=T*W;c=cols.row_join(W);piv=c.rref()[1];ranks.append(len(piv))
    if len(piv)==cols.cols:break
    cols=c[:,list(piv)]
print('Krylov ranks',ranks,flush=True)
K=sp.Matrix.hstack(*T.nullspace());U=K*(K.T*D*K).inv()*K.T*D*V
Gram=V.T*D*U/96
assert T*U==sp.zeros(len(R),3)
print('kernel',K.cols,'Gram det',Gram.det(),flush=True)
z=mask((0,1));diag=sp.diag(*[sum((-1)**((s&z).bit_count()%2) for s in o) for o in R]);Q=U.T*diag*U/96
w=Q[0,0]*Gram[1,1]-Q[1,1]*Gram[0,0]
print('two-site witness',w,flush=True)
print('min boundary',min(sum((s&e).bit_count()==1 for e in E) for s in S),flush=True)
