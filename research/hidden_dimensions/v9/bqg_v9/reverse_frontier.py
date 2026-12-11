"""Exact reverse spin-support candidates for the 64 interval-certified leakage rows."""
import json,collections as co,itertools as it
from pathlib import Path
import support_and_leakage as L
H=Path(__file__).resolve().parent
cert=json.loads((H/'leakage_interval_certificate.json').read_text())['rows'];assert len(cert)==64
w=[tuple(x['target']) for x in cert];assert len(set(w))==64
old={tuple(x['source']) for x in cert};assert len(old)==64
E=co.defaultdict(set);B=co.defaultdict(set);per=[]
for i,t in enumerate(w):
 es={z for q,z in L.Eoutputs(t)};bs=set(L.Boutputs(t));assert es&old=={tuple(cert[i]['source'])};assert not bs&old
 for z in es-old:E[z].add(i)
 for z in bs:B[z].add(i)
 per.append(dict(i=i,additional_E=len(es-old),potential_B=len(bs)))
# Candidates are support upper bounds, not calculated nonzero amplitudes.
# B candidates necessarily have opposite input grade to the old even carrier.
assert all(L.grade(z)==L.grade(L.allhalf) for z in E);assert all(L.grade(z)!=L.grade(L.allhalf) for z in B)
res=dict(scope=__doc__,witness_rows=len(w),new_E_input_sectors=len(E),potential_B_input_sectors=len(B),E_max_rows_per_candidate=max(map(len,E.values())),B_max_rows_per_candidate=max(map(len,B.values())),E_incidence=sum(map(len,E.values())),B_incidence=sum(map(len,B.values())),per_row=per)
(H/'reverse_frontier_results.json').write_text(json.dumps(res,indent=2)+'\n');print({k:v for k,v in res.items() if k!='per_row'})
