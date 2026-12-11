"""V3: 96 selected raised-square H rows, pair decomposition, reuse V59 maps.
All conclusions about all roots assume signed Q4 covariance of frozen H.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys,itertools as it,math,json,collections
from pathlib import Path
import numpy as np
H=Path(__file__).resolve().parent;D=H/'deps';BASE=D/'bqg_work59';sys.path.insert(0,str(BASE/'bqg_v55'));import factor_open as F
P=F.P
# test_pair verifies exact support and supplies the common graph grade.
from test_pair import sources,ss,t,Q,move,a,checks,mismatch
assert not mismatch
# binary edge cochain: each elementary square has odd grade.
grade=[sum((u>>i)&1 for i in range(int(math.log2(u^v))))%2 for u,v in P.E]
def g(s):return sum(x*y for x,y in zip(s,grade))%2
s0=(1,)*32
assert all(sum(grade[i] for i in q)%2==1 for q in ss.values())
assert all(g(s)==g(s0) for s in sources)
assert all(g(s)!=g(s0) for s in t.values())
# Hence B (two square flips) cannot couple any of the occupied sectors to any target.
q1=(1,2);q2=(4,8);t1=t[0,q1];t2=t[0,q2];act=[0,1,2,3,4,8,12];rest=[v for v in P.V if v not in act]
meta=json.loads((BASE/'bqg_v59/anchor_E_results.json').read_text())['maps'];meta=[r for r in meta if r['square']==[4,8]];z=np.load(BASE/'bqg_v59/anchor_E_maps.npz');old=np.load(D/'bqg_v60/anchor_cost_3x3.npz');W=np.load(D/'bqg_v61/joint_six_candidate.npz')['axis_W'];p=(2,3,0,1)
def dims(s,vs):return [len(P.ks(P.local(s,v))) for v in vs]
def embed(A,ns,s,t):
 di=dims(s,act);do=dims(t,act);idx=[act.index(v) for v in ns];other=[i for i in range(len(act)) if i not in idx];assert all(di[i]==do[i] for i in other);order=idx+other;inv=np.argsort(order);r=math.prod(di[i] for i in other)
 return np.kron(A,np.eye(r)).reshape(tuple(do[i] for i in order)+tuple(di[i] for i in order)).transpose(list(inv)+list(inv+len(act))).reshape(math.prod(do),math.prod(di))
blocks=collections.defaultdict(dict); maxleak=0
for r in meta:
 s=tuple(r['source']);A=z['A'+str(r['index'])];blocks[s][0]=embed(A,r['nodes'],s,t1)
 s2=move(s,p,0);out=F.square_block(s2,t2,*q1);assert out is not None;ns,di,do,A2,K,leak=out;blocks[s2][1]=embed(-2*A2/3,ns,s2,t2);maxleak=max(maxleak,leak)
assert len(blocks)==31 and sum(len(b)==2 for b in blocks.values())==1
R=[]
for s,b in blocks.items():
 n=math.prod(dims(s,act));R.append(np.vstack([b.get(i,np.zeros((128,n))) for i in range(2)]))
R=np.hstack(R);G=R@R.conj().T
A1=old['anchor_block'];out=F.square_block(s0,t2,*q2);A2=-2*out[3]/3;maxleak=max(maxleak,out[-1]);A=np.vstack([embed(A1,[0,1,2,3],s0,t1),embed(A2,[0,4,8,12],s0,t2)])
# W in physical neighbor-ordered basis. Separate spectator indices, keep logical columns.
Wact=W.reshape((2,)*16+(3,)).transpose(act+rest+[16]).reshape(128,-1)
Y=A@Wact
u,sig,vh=np.linalg.svd(R,full_matrices=False);rank=int(sum(sig>1e-11));x=-(vh[:rank].conj().T/sig[:rank])@(u[:,:rank].conj().T@Y)
res=R@x+Y;cost=x.reshape(-1,3).conj().T@x.reshape(-1,3);gvals=np.linalg.eigvalsh(G)
print('R',R.shape,'rank',rank,'minsig',sig[rank-1], 'res',np.linalg.norm(res),'cost',np.linalg.eigvalsh(cost),flush=True)
# weighted costs: all correction sectors contain doubled spin=2, anchor=1
# verify equality of cost for different logical vector directions at representative pair.
# Unweighted and weighted pair Gram; all pair sectors disjoint globally (verified above).
result={'scope':'selected 96 raised-square rows H_v, not all open rows; exact support and grade, numerical amplitudes, signed covariance assumed for other roots','selected_rows':96,'pairs':48,'row_coordinates':96*65536,'source_sectors':len(sources),'support_checks':checks,'cross_pair_support_mismatch':len(mismatch),'grade_checks':len(sources)+len(t),'representative_R_shape':list(R.shape),'representative_rank':rank,'min_nonzero_singular_value':float(sig[rank-1]),'gram_min':float(gvals[0]),'gram_max':float(gvals[-1]),'representative_residual_fro':float(np.linalg.norm(res)),'representative_relative_residual':float(np.linalg.norm(res)/np.linalg.norm(Y)),'representative_cost_eigenvalues':np.linalg.eigvalsh(cost).tolist(),'new_direct_blocks':17,'max_gauss_leak':maxleak,'source_gauss_dimension':sum(math.prod(dims(s,P.V)) for s in sources),'pair_source_dimensions':sum(math.prod(dims(s,P.V)) for s in blocks),'global_cost_eigenvalues_if_covariant':np.linalg.eigvalsh(48*cost).tolist(),'global_weighted_min_anchor_trial_if_covariant':float(1/(1+2**13*48*np.linalg.eigvalsh(cost)[-1])),'global_min_anchor_trial_if_covariant':float(1/(1+48*np.linalg.eigvalsh(cost)[-1])),'global_residual_if_covariant':float(math.sqrt(48)*np.linalg.norm(res))}
(H/'pair_amplitudes_results.json').write_text(json.dumps(result,indent=2)+'\n');np.savez_compressed(H/'pair_amplitudes.npz',R=R,A=A,G=G,logical_cost=cost,sources=np.array(list(blocks)),active=act);print(json.dumps(result,indent=2))
