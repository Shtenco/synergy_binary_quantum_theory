#!/usr/bin/env python3
"""Original support-compatible amplitude requests for orbits 82 and 98.
Does not evaluate amplitudes; both word orders and exact coefficients must
be handled by the original evaluator. No rank inference from requests.
"""
from residual_support import *
from collections import defaultdict
P=Path(__file__).parent
s=json.loads((P/'RESIDUAL_SUPPORT.json').read_text());r=json.loads((P/'FRONTIER_REBUILT.json').read_text());classes=s['classes'];groups=list(group());sq=list(QS)
words=[('E',[list(q)],op) for q,op in zip(sq,E)]+[('KKV',[list(sq[i]),list(sq[j])],op) for (i,j),op in zip(((i,j) for i in range(6) for j in range(i,6)),K)]
for rid in (82,98):
 target=tuple(map(int,r['rows'][rid]['target']));candidates=[c for c in classes if rid in c['residual_rows']];idx={}
 for c in candidates:
  t=tuple(map(int,c['representative']))
  for _,g,sg,inv in groups:
   x=pack(tuple(t[i] for i in inv));assert idx.get(x,c['id'])==c['id'];idx[x]=c['id']
 req=defaultdict(list)
 for name,q,op in words:
  for x in outputs(target,op):
   if x==S:continue
   req[pack(x)].append({'kind':name,'root_squares':q})
 assert len(req)==len(pre(target)); byclass=defaultdict(list)
 for x,ws in req.items():
  u=unpack(x);byclass[idx[x]].append({'source':''.join(map(str,u)),'word_requests':ws,'fiber_dim':dim(u),'max_shell':max(u)})
 out=[]
 for c in candidates:
  out.append({'source_orbit_id':c['id'],'global_representative':c['representative'],'invariant_input_dim':c['invariant_dim'],'selected_neighbors':c['selected_rows'],'other_residual_neighbors':[j for j in c['residual_rows'] if j!=rid],'root0_requests':sorted(byclass[c['id']],key=lambda z:z['source'])})
 out.sort(key=lambda c:(len(c['selected_neighbors']),len(c['other_residual_neighbors']),-c['invariant_input_dim'],c['source_orbit_id']))
 assert all(c['root0_requests'] for c in out)
 summary={'scope':__doc__,'orbit':rid,'target':r['rows'][rid]['target'],'invariant_output_dim':r['rows'][rid]['invariant_dim'],'source_orbits':len(out),'source_assignments':len(req),'word_incidences':sum(len(v) for v in req.values()),'minimum_selected_neighbors':min(len(c['selected_neighbors']) for c in out),'source_classes':out}
 (P/f'ORBIT{rid}_AMPLITUDE_REQUESTS.json').write_text(json.dumps(summary,indent=2)+'\n')
 print(rid,{k:v for k,v in summary.items() if k not in ('scope','source_classes')})
