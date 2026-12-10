#!/usr/bin/env python3
"""Rigorous cost and local-information test for the V60 single-row dressing.
Dyadic interval arithmetic, exact Walsh code, arbitrary numerical candidate.
Uses V58 interval functions and V59 exact right-inverse norm bound.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys,json,itertools as it,math,time
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
import sympy as sy
H=Path(__file__).resolve().parent;BASE=Path(sys.argv[1]) if len(sys.argv)>1 else H.parent/'bqg_work59'
# The original self-contained V58 interval verifier is bundled unchanged.
import verify_v58 as C
B,I,S=C.Ball,C.Interval,C.SCALE;P=C.P
m=json.loads((BASE/'bqg_v59/anchor_E_results.json').read_text())['maps'];cert=json.loads((BASE/'bqg_v58/anchor_exact_certificate.json').read_text());s,t,q=tuple(cert['source']),tuple(cert['output']),tuple(cert['square']);repair=json.loads((BASE/'bqg_v59/repair_exact_certificate.json').read_text());r=Q(repair['right_inverse_l2_norm_upper_exact']);assert tuple(repair['output'])==t and tuple(repair['source'])==tuple(m[repair['index']]['source'])
start=time.monotonic();cache=np.load(H/'anchor_cost_candidate.npz');Xnp=cache['X'];Wnp=cache['W'];refs=np.load(BASE/'bqg_v59/anchor_E_maps.npz')
G=[(tuple(z^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in P.V),sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2) for p in it.permutations(range(4)) for z in P.V]
O=[{sum(((s>>v)&1)<<g[v] for v in P.V)^((2**16-1)*f) for g,f in G} for s in (1782,6030,1020)];assert list(map(len,O))==[96]*3
N=2**16;w=np.zeros((N,3),dtype=np.int64)
for j,o in enumerate(O):
 for k in o:w[sum(((k>>v)&1)<<(15-v) for v in P.V),j]=1
for i in range(16):
 z=w.reshape(-1,2,1<<i,3);a=z[:,0].copy();b=z[:,1].copy();z[:,0]=a+b;z[:,1]=a-b
ph=np.array([k.bit_count()%4 for k in range(N)]);wr=w*((ph==0).astype(int)-(ph==2).astype(int))[:,None];wi=w*((ph==1).astype(int)-(ph==3).astype(int))[:,None]
vals=np.hstack((wr,wi));scale=I(Q(1,256))/I(96).sqrt();lookup={int(k):(scale*I(int(k))).ball() for k in np.unique(vals)};W=B(np.array([lookup[int(v)][0] for v in vals.flat],dtype=object).reshape(vals.shape),max(a[1] for a in lookup.values()))
assert np.max(abs(W.to_float()[:,:3]+1j*W.to_float()[:,3:]-Wnp))<1e-14
X=B(np.array([int(Q(float(v))*S) for v in np.hstack((Xnp.real,Xnp.imag)).flat],dtype=object).reshape(N,6))
def apply(A,ns,X):
 n=X.c.shape[1];order=list(ns)+[v for v in P.V if v not in ns];z=B(X.c.reshape((2,)*16+(n,)).transpose(order+[16]).reshape(16,-1),X.r);y=A@z;return B(y.c.reshape((2,)*16+(n,)).transpose(list(np.argsort(order))+[16]).reshape(N,n),y.r)
def fro(A):
 u=sum((abs(x)+A.r)**2 for x in A.c.flat);v=math.isqrt(u);return Q(v+(v*v<u),S)
def dot(A,Bb):
 D=A.T@Bb;return [[Q(D.c[i,j]+D.c[i+3,j+3],S) for j in range(3)] for i in range(3)],[[Q(D.c[i,j+3]-D.c[i+3,j],S) for j in range(3)] for i in range(3)],Q(2*D.r,S)
A0=C.eball(s,t,*q);Y=apply(A0,tuple(C.M.nodes(q)),W)
local={};edge_local={};blocks=[];kedge=P.edge(0,4)
for i,a in enumerate(m):
 ns=tuple(a['nodes']);A=C.eball(tuple(a['source']),t,*a['square']);assert tuple(A.c.shape)==tuple(a['shape']);err=float(np.max(abs(A.to_float()-refs['A'+str(i)].imag)));assert err<1e-9
 AA=A@A.T;local[ns]=local.get(ns,C.zeros(16,16))+AA
 if a['source'][kedge]==2:edge_local[ns]=edge_local.get(ns,C.zeros(16,16))+AA
 blocks.append(dict(index=i,shape=list(A.c.shape),radius_units=A.r,reference_max_error=err));print('interval map',i,'elapsed',time.monotonic()-start,flush=True)
 C.localmat.cache_clear();C.projected.cache_clear()
GX=C.zeros(N,6)
for ns,a in local.items():GX=GX+apply(a,ns,X)
res=fro(Y-GX);e=r*r*res;yn=fro(Y);xn=fro(X)
cr,ci,rad=dot(Y,X);rad+=yn*e
center=[[Q(cr[i][j]+cr[j][i],2) for j in range(3)] for i in range(3)]
err=max(sum(abs(cr[i][j]-center[i][j])+abs(ci[i][j])+2*rad for j in range(3)) for i in range(3))
z=sy.Symbol('z');mat=sy.Matrix([[sy.Rational(v.numerator,v.denominator) for v in rr] for rr in center]);p=sy.Poly(mat.charpoly(z).as_expr(),z);sp=p.intervals(eps=sy.Rational(1,10**12));assert len(sp)==3 and all(m==1 for _,m in sp)
lohi=[(Q(int(a.p),int(a.q))-err,Q(int(b.p),int(b.q))+err) for (a,b),_ in sp];assert all(a>0 for a,b in lohi)
anchor=[(1/(1+b),1/(1+a)) for a,b in reversed(lohi)];v0=Q(658,1000);assert v0**4<Q(3,16)
DX=C.zeros(N,6);op=Q(0)
for ns,a in edge_local.items():DX=DX+apply(a,ns,X);op+=Q(a.norminf_units(),S)
Dr,Di,drad=dot(X,DX);drad+=op*(2*xn+e)*e
D00=I(Dr[0][0]-drad,Dr[0][0]+drad);D11=I(Dr[1][1]-drad,Dr[1][1]+drad);S00=I(1+cr[0][0]-rad,1+cr[0][0]+rad);S11=I(1+cr[1][1]-rad,1+cr[1][1]+rad);wit=D00*S11-D11*S00;assert wit.b<0 or wit.a>0
result=dict(scope='Exact dyadic interval verification of minimum-norm correction for single selected H0 output using 40 V59 E sectors only. Not full physical kernel.',bits=C.BITS,certified_local_maps=len(blocks)+1,local_maps=blocks,inverse_bound_exact=str(r*r),candidate_residual_fro_upper_exact=str(res),candidate_residual_fro_upper=float(res),solution_error_fro_upper=float(e),cost_spectral_error_bound=float(err),cost_eigenvalue_intervals_exact=[[str(a),str(b)] for a,b in lohi],cost_eigenvalue_intervals=[[float(a),float(b)] for a,b in lohi],normalized_anchor_weight_intervals=[[float(a),float(b)] for a,b in anchor],volume_lower_bound_exact=str(v0*min(a for a,b in anchor)),volume_lower_bound=float(v0*min(a for a,b in anchor)),edge_spin_witness={'edge':[0,4],'spin2':2,'diagonal_cross_product_interval_exact':[str(wit.a),str(wit.b)],'diagonal_cross_product_interval':[float(wit.a),float(wit.b)],'non_scalar_certified':True},spectral_polynomials=C.spectral,seconds=time.monotonic()-start)
(H/'exact_anchor_cost_results.json').write_text(json.dumps(result,indent=2)+'\n');print({k:v for k,v in result.items() if k not in ('local_maps','spectral_polynomials','cost_eigenvalue_intervals_exact','edge_spin_witness','volume_lower_bound_exact')},flush=True);print('EDGE',result['edge_spin_witness']['diagonal_cross_product_interval'],flush=True)
