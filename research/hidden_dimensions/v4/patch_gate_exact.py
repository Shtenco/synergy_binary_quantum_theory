"""Exact obstruction for a two-complementary-square carrier of anchor grade.
Other 24 edge spins frozen to 1. No B contribution to opposite grade output.
Zero competing E blocks follow from exchanging two spin-zero passive legs.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,math,itertools as it,json
from pathlib import Path
from fractions import Fraction as F
import numpy as np
H=Path(__file__).resolve().parent;D=H.parent/'bqg_hd_v3'
if not D.exists():D=H/'deps'/'bqg_hd_v3'
sys.path.insert(0,str(D/'deps/bqg_v60'));import verify_v58 as C
P=C.P;S=C.SCALE
q1,q2=(1,2),(4,8);e1=set(C.M.ed(q1));e2=set(C.M.ed(q2));s0=(1,)*32
t=tuple(0 if i in e1 else 1 for i in range(32));a=C.eball(s0,t,*q1);assert a.c.shape==(1,16)
# Nonroot passive Casimir requires k=0; central antisymmetry requires k=2.
allowed=8;assert all(abs(x)<=a.r for j,x in enumerate(a.c[0]) if j!=allowed);lo=F(abs(a.c[0,allowed])-a.r,S);hi=F(abs(a.c[0,allowed])+a.r,S);assert lo>0
# In Y (orientation) basis, each complement is unique among the 288 words.
# Thus reduced cross matrices vanish and every real coupling-basis diagonal
# element is 1/16, because both Y eigenvectors have equal modulus components.
group=[(tuple(z^sum(((v>>i)&1)<<p[i] for i in range(4)) for v in P.V),sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2) for p in it.permutations(range(4)) for z in P.V]
O=[{sum(1<<g[v] for v in P.V if k>>v&1)^(65535*f) for g,f in group} for k in (1782,6030,1020)];mask=sum(1<<v for v in C.M.nodes(q1));assert list(map(len,O))==[96]*3 and len({x&~mask for o in O for x in o})==288
# Check all possible square flips at root: all but q1,q2 alter frozen edges.
qs=list(it.combinations(P.N[0],2));allowed_q=[q for q in qs if set(C.M.ed(q))<=e1|e2];assert allowed_q==[q1,q2]
# Direct interval regressions of the exact passive-swap zero (uniform preimages).
zs=[]
for n in (0,2):
 s=tuple(0 if i in e1 else n if i in e2 else 1 for i in range(32));b=C.eball(s,t,*q2);assert all(abs(x)<=b.r for x in b.c.flat);zs.append({'input_uniform':n,'shape':list(b.c.shape),'zero_intervals':b.c.size,'entry_radius':float(F(b.r,S))})
# Stronger preimages on q2 with nonuniform spin magnitudes; still two passive zeros at root.
pre=[]
for vals in it.product((0,2),repeat=4):
 s=list(t)
 for e,v in zip(C.M.ed(q2),vals):s[e]=v
 if all(C.M.gd(s,v) for v in P.V):pre.append(vals)
# Each such E block has symmetric root singlet under interchange of two zero legs,
# while the frozen square-spur operator changes sign, so it vanishes exactly.
res={'scope':__doc__,'bits':C.BITS,'anchor_block_shape':list(a.c.shape),'allowed_column':allowed,'entry_lower_exact':str(lo),'entry_upper_exact':str(hi),'entry_abs_interval':[float(lo),float(hi)],'logical_residual_lower_exact':str(lo/4),'logical_residual_lower':float(lo/4),'logical_residual_upper':float(hi/4),'logical_gram_lower_exact':str(lo**2/16),'unique_complements':288,'valid_nonuniform_competing_preimages':len(pre),'nonuniform_preimages':pre,'uniform_zero_interval_regressions':zs,'root':0,'target':list(t),'anchor':list(s0),'allowed_squares':allowed_q,'volume_spectral_types':len(C.spectral)}
(H/'patch_gate_exact_results.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
