#!/usr/bin/env python3
"""Reconstruct full first-frontier source union and reciprocal incidences.
This is an exact combinatorial certificate under original support rules.
"""
from residual_support import *
from collections import Counter
import time
P=Path(__file__).parent;rows=json.loads((P/'FRONTIER_REBUILT.json').read_text())['rows'];groups=list(group());t0=time.monotonic()
preimages={r['id']:pre(tuple(map(int,r['target']))) for r in rows};left=set().union(*preimages.values());rep_count=len(left);index={};classes=[]
while left:
 s=unpack(min(left));ims=[pack(tuple(s[i] for i in inv)) for _,g,sg,inv in groups];orb=set(ims);st=[g for (_,g,sg,inv),val in zip(groups,ims) if val==pack(s)];assert len(orb)*len(st)==384
 ch=[trace(s,g) for g in st];assert sum(ch)%len(st)==0 and sum(ch)>=0
 i=len(classes);classes.append({'id':i,'representative':''.join(map(str,unpack(min(orb)))),'orbit_size':len(orb),'fiber_dim':dim(s),'invariant_dim':sum(ch)//len(st),'max_shell':max(s),'incidences':[]})
 for x in orb:index[x]=i
 left.difference_update(orb)
print('full source classes',len(classes),'sectors',len(index),'seconds',time.monotonic()-t0,flush=True)
row_hits={};total=0;checks=0
for r in rows:
 k=r['id'];h=Counter(index[x] for x in preimages[k]);row_hits[k]=set(h)
 for i,n in h.items():
  c=classes[i];z=r['orbit_size']*n;assert z%c['orbit_size']==0;deg=z//c['orbit_size'];assert deg>=1
  c['incidences'].append({'target_orbit':k,'preimages_per_target':n,'targets_per_source':deg});total+=z;checks+=1
assert total==sum(r['orbit_size']*len(preimages[r['id']]) for r in rows)
assert len(index)==sum(c['orbit_size'] for c in classes)
assert total==sum(c['orbit_size']*sum(v['targets_per_source'] for v in c['incidences']) for c in classes)
shared=[[len(row_hits[i]&row_hits[j]) for j in range(118)] for i in range(118)];assert all(shared[i][j]==shared[j][i] for i in range(118) for j in range(118))
out={'scope':__doc__,'representative_preimage_union':rep_count,'source_orbit_classes':len(classes),'source_sectors':len(index),'source_full_dim':sum(c['orbit_size']*c['fiber_dim'] for c in classes),'source_invariant_dim':sum(c['invariant_dim'] for c in classes),'source_zero_invariant_classes':sum(c['invariant_dim']==0 for c in classes),'source_target_incidences':total,'reciprocity_checks':checks,'pairwise_orbit_checks':118**2,'pairs_with_shared_source_classes':sum(shared[i][j]>0 for i in range(118) for j in range(i+1,118)),'minimum_source_degree':min(sum(v['targets_per_source'] for v in c['incidences']) for c in classes),'maximum_source_degree':max(sum(v['targets_per_source'] for v in c['incidences']) for c in classes),'shared_class_counts':shared,'classes':classes}
assert (out['source_sectors'],out['source_full_dim'],out['source_target_incidences'],out['pairs_with_shared_source_classes'])==(1579368,5413670912,31178192,6903)
(P/'FULL_SUPPORT_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k not in ('classes','scope','shared_class_counts')});print('seconds',time.monotonic()-t0)
