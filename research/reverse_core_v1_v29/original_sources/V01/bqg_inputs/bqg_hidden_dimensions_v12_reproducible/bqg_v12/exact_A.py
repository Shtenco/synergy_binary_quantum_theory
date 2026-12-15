"""Independent 112-bit dyadic E repair matrices for the selected V11 row."""
import json,math,numpy as np
from pathlib import Path
import certify_unique as C
import frontier as F
import e_pilot as E
from interval_b import fromI
H=Path(__file__).parent
j=json.loads((H/'repair_B_leakage_results.json').read_text());b=json.loads((H/'parallel_B_results.json').read_text());t=tuple(b['t']);union=tuple(b['active']);cs=[];rs=[]
for row in j['rows'][:2]:
 s=F.parse(row['sector']);q=tuple(row['q']);ns=tuple(sorted((0,*q,q[0]^q[1])));X=fromI(C.block(s,t,q));cs.append(E.lift(X.c,ns,s,t,union));rs.append(E.lift(X.r,ns,s,t,union));print(row['sector'],np.max(X.r),flush=True)
c=np.hstack(cs);r=np.hstack(rs);old=np.load(H/'logical_kl_candidate.npz')['A'];print('reg',np.linalg.norm(c-old),'rad',np.linalg.norm(r));assert np.linalg.norm(c-old)<1e-9
np.savez_compressed(H/'exact_A_intervals.npz',center=c,radius=r)
