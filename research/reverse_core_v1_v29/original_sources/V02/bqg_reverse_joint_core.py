"""Exact K5/V46/V48 comparison in declared local bases. No physical H claim."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import itertools as it,json,math
from pathlib import Path
import numpy as np
import sympy as s
from scipy.linalg import eigvalsh
R=Path(__file__).parent
j=json.loads((R/'bqg_reverse_core_results.json').read_text())
Z=list(map(s.sympify,j['exact_tensor']));V=s.Matrix(2,16,Z).T*6/s.sqrt(7)
assert (V.T*V).applyfunc(s.simplify)==s.eye(2)
P=(V*V.T).applyfunc(s.simplify);assert (P*P-P).applyfunc(s.simplify)==s.zeros(16)
Y=s.Matrix([[1,-s.I],[1,s.I]])/s.sqrt(2);r=s.sqrt(3)
M=(s.kronecker_product(Y,Y,Y,Y)*V*28/s.sqrt(7)).applyfunc(s.simplify)
def coef(z):
 re,im=s.expand(z).as_real_imag();a,b,c,d=[s.expand(x) for x in [re.coeff(r,0),re.coeff(r,1),im.coeff(r,0),im.coeff(r,1)]]
 assert all(x.is_Integer for x in [a,b,c,d]);assert s.simplify(z-a-b*r-s.I*(c+d*r))==0
 return tuple(map(int,(a,b,c,d)))
mi=np.array([[coef(s.conjugate(M[a,b])) for b in range(2)] for a in range(16)],dtype=np.int64)
def mul(x,y):
 a,b,c,d=np.moveaxis(x,-1,0);e,f,g,h=np.moveaxis(y,-1,0)
 return np.stack((a*e+3*b*f-c*g-3*d*h,a*f+b*e-c*h-d*g,a*g+3*b*h+c*e+3*d*f,a*h+b*g+c*f+d*e),axis=-1)
def expr(x):return int(x[0])+int(x[1])*r+s.I*(int(x[2])+int(x[3])*r)
vs=range(16);group=[]
for p in it.permutations(range(4)):
 odd=sum(p[i]>p[k] for i in range(4) for k in range(i+1,4))%2
 for t in vs:
  q=tuple(t^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in vs);group.append((q,65535*odd))
def orbit(x):return sorted({sum(1<<q[i] for i in vs if x>>i&1)^c for q,c in group})
orb=[];owner={}
for x in range(65536):
 if x.bit_count()!=8 or x in owner:continue
 o=orbit(x);i=len(orb);orb.append(o);owner.update({z:i for z in o})
assert len(orb)==72 and len(owner)==12870
D=s.diag(*map(len,orb));T=s.zeros(72)
edges=[(1<<a)|(1<<(a^(1<<d))) for a in vs for d in range(4) if not a>>d&1]
for i,o in enumerate(orb):
 for e in edges:
  if (o[0]&e).bit_count()==1:T[i,owner[o[0]^e]]+=1
assert D*T==T.T*D
L=s.eye(72)[:,[owner[x] for x in (1782,6030,1020)]]
stars=[sum(1<<(v^(1<<d)) for d in range(4)) for v in vs];par=sum(1<<v for v in vs if v.bit_count()%2==0)
sel=[i for i,o in enumerate(orb) if all(all((x&m) not in (0,m) for m in stars) and (x&par).bit_count()==4 for x in o)]
assert len(sel)==24
B=s.eye(72)[:,sel];K=B*s.Matrix.hstack(*(T*B).nullspace());H=K.T*D*K
assert K.cols==3 and T*K==s.zeros(72,3)
assert L.T*D*K*H.inv()*K.T*D*L/96==s.Matrix([[2376,-1082,-410],[-1082,997,197],[-410,197,1069]])/6113
xs=np.array(list(owner),dtype=np.int64);idx=np.array([owner[int(x)] for x in xs]);rootbits=np.array(list(it.product(range(2),repeat=4)))
parts=[('consecutive',[tuple(range(4*k,4*k+4)) for k in range(4)])]
for a in vs:
 if a.bit_count()%2 or a>(a^15):continue
 for b in vs:
  if not b.bit_count()%2 or b>(b^15):continue
  p=[tuple(v for v in vs if stars[c]>>v&1) for c in (a,a^15,b,b^15)];assert sorted(it.chain.from_iterable(p))==list(vs);parts.append((f'star_{a}_{b}',p))
assert len(parts)==17
# Conservative integer bounds: each product of four coefficients and sum over 12870 strings fits int64.
assert 12870*(8*int(np.max(np.abs(mi))))**4<2**63

def overlap(p):
 inds=np.stack([sum(((xs>>v)&1)<<(3-h) for h,v in enumerate(g)) for g in p],axis=1)
 arr=np.zeros((len(xs),16,4),dtype=np.int64);arr[:,:,0]=1
 for k in range(4):arr=mul(arr,mi[inds[:,k,None],rootbits[None,:,k]])
 A=np.zeros((72,16,4),dtype=np.int64);np.add.at(A,idx,arr)
 return s.Matrix(16,72,lambda i,k:expr(A[k,i]))/12544

def pos(A):
 mins=[s.simplify(A[:k,:k].det()) for k in range(1,A.rows+1)]
 return all(x.is_positive for x in mins),[str(x) for x in mins]
def evaluate(A,U):
 H=U.T*D*U;S=A*U;G=(S.conjugate().T*S).applyfunc(s.simplify);rank=G.rank();ok,mins=pos(H-G);assert ok
 ev=eigvalsh(np.array(G.evalf(),dtype=complex),np.array(H.evalf(),dtype=complex));ub=s.Rational(max(1,math.ceil(float(ev[-1])*100000)),100000)
 while not pos(ub*H-G)[0]:ub+=s.Rational(1,100000)
 assert ub<1
 return dict(rank=rank,gram=[[str(x) for x in row] for row in G.tolist()],eigenvalues=ev.tolist(),strict_max_upper_exact=str(ub),intersection_dimension=0,difference_minors=mins)
res=[]
for label,p in parts:
 A=overlap(p);a=evaluate(A,L);b=evaluate(A,K);res.append(dict(label=label,groups=p,V46=a,V48=b));print(label,'V46',a['rank'],a['eigenvalues'],'V48',b['rank'],b['eigenvalues'],flush=True)
assert s.Matrix(res[0]['V46']['gram']).applyfunc(s.sympify)==96*s.Matrix(j['exact_four_root_overlap']['gram']).applyfunc(s.sympify)
for name in ('V46','V48'):print(name,'max certified overlap',max(s.Rational(x[name]['strict_max_upper_exact']) for x in res),flush=True)
psi=s.Matrix(Z)*s.sqrt(s.Rational(18,7));sch=[]
for k in (1,2,3,4):
 vals=[]
 for ports in it.combinations(range(5),k):
  others=[v for v in range(5) if v not in ports];a=np.arange(32).reshape([2]*5).transpose(ports+tuple(others)).reshape(2**k,-1);A=s.Matrix([[psi[int(x)] for x in row] for row in a]);vals.append(max((A*A.T).applyfunc(s.simplify).eigenvals()))
 assert len(set(vals))==1
 sch.append(dict(shared_ports=k,product_projector_norm_upper=str(vals[0]),two_patch_master_gap_lower=str(1-vals[0])))
out=dict(scope='Exact K5 parent and V46/V48 kinematic overlaps, 17 fixed port assignments, not physical H.',parent=dict(rank=2,gap=1,projector_entries=[[str(x) for x in row] for row in P.tolist()]),V48_dimension=K.cols,V48_basis_gram=[[str(x) for x in row] for row in H.tolist()],partitions=res,rank_one_patch_obstruction=sch)
(R/'bqg_reverse_joint_core_results.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS')
