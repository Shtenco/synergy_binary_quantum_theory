#!/usr/bin/env python3
"""V60: minimum correction norm for a single actual open H row, using V59 saved 40 E blocks.
Not full H; no B columns set to zero globally. All external input sectors disjoint.
Requires V59 anchor_E_maps.npz, anchor_E_results.json, V58 certificate, V50/V55 code.
Only the 16x16 anchor block is reconstructed (the older certificate stores bounds, not entries).
"""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[v]='2'
import sys,itertools as it, math,json,time
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.linalg import cho_factor,cho_solve
H=Path(__file__).resolve().parent
BASE=Path(sys.argv[1]) if len(sys.argv)>1 else H.parent/'bqg_work59'
sys.path.insert(0,str(BASE/'bqg_v55'))
import factor_open as F
P=F.P
D=json.loads((BASE/'bqg_v59/anchor_E_results.json').read_text());meta=D['maps'];Z=np.load(BASE/'bqg_v59/anchor_E_maps.npz');Aref=json.loads((BASE/'bqg_v58/anchor_exact_certificate.json').read_text());s,t=tuple(Aref['source']),tuple(Aref['output']);q=tuple(Aref['square'])
assert len({tuple(r['source']) for r in meta})==len(meta)==40
assert all(len(P.ks(P.local(t,v)))==2 for v in P.V)
# Exact historical W support; no new code distance test.
G=[(tuple(z^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in P.V),sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2) for p in it.permutations(range(4)) for z in P.V]
O=[sorted({sum(((s>>v)&1)<<g[v] for v in P.V)^((2**16-1)*f) for g,f in G}) for s in (1782,6030,1020)];assert list(map(len,O))==[96]*3
# Confirm the local real coupling convention against explicit pairings.
eps=np.array([[0,1],[-1,0]])
a=np.einsum('ab,cd->abcd',eps,eps).ravel();b=np.einsum('ac,bd->abcd',eps,eps).ravel()
ref=np.column_stack((a/2,(2*b-a)/(2*math.sqrt(3))))
assert np.max(abs(ref-P.basis(0,(1,)*4)))<1e-12
W=np.zeros((2**16,3),complex)
for j,o in enumerate(O):
 for k in o:W[sum(((k>>v)&1)<<(15-v) for v in P.V),j]=1/math.sqrt(96)
U=np.array([[1,1],[1j,-1j]])/math.sqrt(2)
for v in P.V:W=P.app(W.reshape((2,)*16+(3,)),v,U).reshape(2**16,3)
assert np.linalg.norm(W.conj().T@W-np.eye(3))<1e-12
# apply arbitrary local matrix on active sites; all target sites have dim 2.
def local_apply(A,ns,x,indims=None,outdims=None):
 indims=list(indims or [2]*len(ns));outdims=list(outdims or [2]*len(ns));ds=[2]*16
 for v,d in zip(ns,indims):ds[v]=d
 order=list(ns)+[v for v in P.V if v not in ns];rest=[ds[v] for v in order[len(ns):]];n=x.shape[1]
 z=x.reshape(tuple(ds)+(n,)).transpose(order+[16]).reshape(math.prod(indims),-1)
 y=A@z
 return y.reshape(tuple(outdims+rest)+(n,)).transpose(list(np.argsort(order))+[16]).reshape(-1,n)
ns,di,do,E,K,leak=F.square_block(s,t,*q);A0=-2*E/3
Y=local_apply(A0,ns,W,di,do)
# Sum R_s R_s^* on output. Five local terms, only 10 active vertices.
blocks=defaultdict(lambda:np.zeros((16,16),complex))
for r in meta:
 A=Z['A'+str(r['index'])];blocks[tuple(r['nodes'])]+=A@A.conj().T
active=sorted(set().union(*map(set,blocks)));na=len(active);N=2**na; gram=np.zeros((N,N),complex)
for ns,A in blocks.items():
 p=[active.index(v) for v in ns];order=p+[i for i in range(na) if i not in p];inv=np.argsort(order);M=np.kron(A,np.eye(2**(na-len(p))))
 gram+=M.reshape((2,)*(2*na)).transpose(list(inv)+list(inv+na)).reshape(N,N)
assert np.linalg.norm(gram-gram.conj().T)<1e-12
spec=np.linalg.eigvalsh(gram);assert spec[0]>0
order=active+[v for v in P.V if v not in active];iv=np.argsort(order);fac=cho_factor(gram);flat=Y.reshape((2,)*16+(3,)).transpose(order+[16]).reshape(N,-1);z=cho_solve(fac,flat);X=z.reshape((2,)*16+(3,)).transpose(list(iv)+[16]).reshape(2**16,3)
# Minimum-norm map correction F_s=-A_s^* X, sum over inputs independent.
C=np.zeros((3,3),complex);res=Y.copy();weights=[];volgram={v:np.zeros((3,3),complex) for v in P.V};zero_count=0;sector_grams=[]
for r in meta:
 A=Z['A'+str(r['index'])];ns=tuple(r['nodes']);source=tuple(r['source']);ds=[len(P.ks(P.local(source,v))) for v in P.V];d=[ds[v] for v in ns];x=-local_apply(A.conj().T,ns,X,[2]*len(ns),d);g=x.conj().T@x;C+=g;sector_grams.append(g);res+=local_apply(A,ns,x,d,[2]*len(ns));weights.append({'index':r['index'],'correction_norm2_trace':float(np.trace(g).real)})
 # Expected volume per vertex of this correction (numerical, same fixed volume convention).
 for v in P.V:
  loc=P.local(source,v);b=P.basis(v,loc);vv=b.conj().T@P.vol(loc)@b
  z0=x.reshape(tuple(ds)+(3,));zv=P.app(z0,v,vv).reshape(x.shape);volgram[v]+=x.conj().T@zv
 if any(np.linalg.norm(P.vol(P.local(source,v)))<1e-12 for v in P.V):zero_count+=1
C2=Y.conj().T@X;assert np.linalg.norm(C-C2)<1e-8
assert np.linalg.norm(res)<1e-9
# Direct normalization and physical anchor overlap for the single row solution (NOT joint kernel).
S=np.eye(3)+C;evals,ev=np.linalg.eigh(S);invsqrt=(ev/np.sqrt(evals))@ev.conj().T;anchorgram=np.linalg.inv(S)
# Volume positive from the anchor itself, with finite-spin correction. No code-distance assertion.
vhalf=3**.25/2;vmins=[float(np.linalg.eigvalsh(invsqrt@(vhalf*np.eye(3)+volgram[v])@invsqrt)[0]) for v in P.V]
# Test simple gauge-invariant edge-spin projectors in the mixed-spin carrier.
# The physical error algebra has not yet been derived; these are kinematic observables.
edge_errors=[]
for e in range(32):
 for j2 in (0,1,2):
  g=(np.eye(3,dtype=complex) if j2==1 else np.zeros((3,3),complex))
  for r,gs in zip(meta,sector_grams):
   if r['source'][e]==j2:g+=gs
  D0=invsqrt@g@invsqrt;vals=np.linalg.eigvalsh(D0)
  edge_errors.append(dict(edge=list(P.E[e]),spin2=j2,eigenvalues=vals.tolist(),spread=float(vals[-1]-vals[0])))
# Store candidate for exact residual enclosure, stripping the common i in H_E.
np.savez_compressed(H/'anchor_cost_candidate.npz',X=X/1j,W=W,sector_grams=np.array(sector_grams))
def cm(A):return {'real':A.real.tolist(),'imag':A.imag.tolist()}
result={'scope':'Single actual H0 output sector, fixed anchor W and correction only in 40 saved V59 E inputs. B and other H rows not included in this minimization. Numerical. Exact right-inverse for one correction block inherited from V59.', 'anchor_block_reconstructed':True,'input_correction_sectors':40,'active_nodes_for_row_gram':active,'row_gram_shape':list(gram.shape),'full_row_dimension':2**16,'row_gram_min_eigenvalue':float(spec[0]),'row_gram_max_eigenvalue':float(spec[-1]),'row_gram_condition':float(spec[-1]/spec[0]),'anchor_norm2_spectrum':np.linalg.eigvalsh(Y.conj().T@Y).tolist(),'correction_gram':cm(C),'correction_norm2_eigenvalues':np.linalg.eigvalsh(C).tolist(),'normalized_anchor_weight_eigenvalues':np.linalg.eigvalsh(anchorgram).tolist(),'mean_anchor_weight':float(np.trace(anchorgram).real/3),'three_column_residual_fro':float(np.linalg.norm(res)),'gram_identity_error':float(np.linalg.norm(C-C2)),'volume_min_eigenvalue_by_vertex':vmins,'global_min_volume':min(vmins),'edge_spin_projectors_tested':len(edge_errors),'edge_spin_max_spread':max(x['spread'] for x in edge_errors),'edge_spin_witness':max(edge_errors,key=lambda x:x['spread']),'edge_spin_projectors':edge_errors,'top_correction_weights':sorted(weights,key=lambda x:-x['correction_norm2_trace'])[:8]}
(H/'anchor_cost_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
np.savez_compressed(H/'anchor_cost_3x3.npz',C=C,anchorgram=anchorgram,anchor_block=A0,row_gram_spectrum=spec,volume_min_by_vertex=vmins)
