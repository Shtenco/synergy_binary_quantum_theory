"""Exact dimension and V46 logical Schmidt-rank diagnostics on joint carrier.
No inference about arbitrary superpositions with one-sided sources allowed.
"""
import json,math,numpy as np,sympy as S
from pathlib import Path
from logical_kl import W46
import frontier as F
H=Path(__file__).parent
s=(1,)*32;q1,q2=(1,8),(2,8);a,b=set(F.QS[q1]),set(F.QS[q2]);t=tuple(x+int(k in a)+int(k in b) for k,x in enumerate(s));link={i for i,(v,w) in enumerate(F.ED) if v^w==8};active=sorted({0,1,2,8,9,10});rest=[v for v in F.V if v not in active]
bs=sorted(z for z in set(F.outputs(t,F.BOP)) if all(z[k]==1 for k in link));es=[z for z in set(F.outputs(t,F.EOP.values())) if all(z[k]==1 for k in link)];assert len(bs)==16 and not es
cnt={};dims={};detail=[]
for z in bs:
    near=any(z[k]!=1 for k,(v,w) in enumerate(F.ED) if not(v&8 or w&8));far=any(z[k]!=1 for k,(v,w) in enumerate(F.ED) if v&8 and w&8);g='both' if near and far else 'one' if near or far else 'anchor';d=math.prod(F.dl(tuple(z[k] for k in F.L[v])) for v in active);cnt[g]=cnt.get(g,0)+1;dims[g]=dims.get(g,0)+d;detail.append(dict(sector=F.key(z),group=g,active_dimension=d))
W=(W46()!=0).astype(np.int64).transpose(active+rest+[16]).reshape(64,1024,3);A=W.reshape(64,-1);G=A@A.T;rank=S.Matrix(G.tolist()).rank();ranks=[S.Matrix((W[:,:,i]@W[:,:,i].T).tolist()).rank() for i in range(3)];out=dict(scope=__doc__,active=active,counts=cnt,active_dimensions=dims,logical_active_ranks=ranks,joint_logical_active_rank=rank,output_active_dimension=math.prod(F.dl(tuple(t[k] for k in F.L[v])) for v in active),sector_details=detail);(H/'boundary_dimensions_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='sector_details'})
