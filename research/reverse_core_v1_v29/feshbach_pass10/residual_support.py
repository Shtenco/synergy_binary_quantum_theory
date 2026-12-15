#!/usr/bin/env python3
"""Exact source-orbit necessary-support incidence and invariant dimensions.
Independently reconstructed from V1-V29 Q4 shift/character conventions.
No amplitude-rank claim is made from support. Excludes all-half anchor.
"""
from frontier_rebuild import *
import time
R={6,7,18,21,37,41,46,47,48,49,57,69,80,81,82,96,97,98}
def pack(s):
 a=0
 for x in s:a=(a<<3)|x
 return a
def unpack(a):return tuple((a>>(3*(31-i)))&7 for i in range(32))
def pre(s):return {pack(t) for op in E+K for t in outputs(s,op)}-{pack(S)}
def main():
 t0=time.monotonic();base=Path(__file__).parent;rows=json.loads((base/'FRONTIER_REBUILT.json').read_text())['rows']; groups=list(group());
 reps={r['id']:tuple(map(int,r['target'])) for r in rows}; src={};remaining=set()
 for r in sorted(R):
  src[r]=pre(reps[r]);remaining.update(src[r]);print('residual row',r,'preimages',len(src[r]),flush=True)
 print('representative union',len(remaining),flush=True); all_remaining=set(remaining);index={};classes=[]
 while remaining:
  s=unpack(min(remaining)); images=[pack(tuple(s[i] for i in inv)) for _,g,sg,inv in groups]; orb=set(images);st=[g for (_,g,sg,inv),val in zip(groups,images) if val==pack(s)];assert len(orb)*len(st)==384
  ch=[trace(s,g) for g in st];assert sum(ch)%len(st)==0 and sum(ch)>=0
  n=len(classes);invd=sum(ch)//len(st);classes.append({'id':n,'representative':''.join(map(str,unpack(min(orb)))),'orbit_size':len(orb),'source_fiber_dim':dim(s),'invariant_dim':invd,'max_shell':max(s),'residual_rows':[],'selected_rows':[]})
  for x in orb:index[x]=n
  remaining.difference_update(orb)
 print('source orbit count',len(classes),'source sectors',len(index),'time',time.monotonic()-t0,flush=True)
 for r in range(118):
  pp=src.get(r)
  if pp is None:pp=pre(reps[r])
  hits={index[x] for x in pp if x in index}
  for c in hits:classes[c]['residual_rows' if r in R else 'selected_rows'].append(r)
  if r%20==0:print('incidence row',r,'time',time.monotonic()-t0,flush=True)
 assert all(c['residual_rows'] for c in classes)
 positive=[c for c in classes if c['invariant_dim']>0];clean=[c for c in positive if not c['selected_rows']]
 per={str(r):{'target':rows[r]['target'],'output_invariant_dim':rows[r]['invariant_dim'],'candidate_source_orbits':sum(r in c['residual_rows'] for c in classes),'positive_invariant_source_orbits':sum(r in c['residual_rows'] for c in positive),'source_invariant_dim':sum(c['invariant_dim'] for c in positive if r in c['residual_rows']),'sources_avoiding_selected':sum(r in c['residual_rows'] for c in clean)} for r in sorted(R)}
 edges=[]
 for a,b in combinations(sorted(R),2):
  common=[c for c in positive if a in c['residual_rows'] and b in c['residual_rows']];edges.append({'a':a,'b':b,'shared_positive_source_orbits':len(common),'shared_invariant_dim':sum(c['invariant_dim'] for c in common)})
 summary={'scope':__doc__,'residual_orbits':len(R),'selected_orbits':118-len(R),'residual_invariant_dim':sum(rows[r]['invariant_dim'] for r in R),'representative_preimage_union':len(all_remaining),'source_orbits':len(classes),'source_sectors':len(index),'positive_source_orbits':len(positive),'zero_invariant_source_orbits':len(classes)-len(positive),'source_invariant_dim':sum(c['invariant_dim'] for c in positive),'source_orbits_avoiding_selected':len(clean),'source_invariant_dim_avoiding_selected':sum(c['invariant_dim'] for c in clean),'residual_pair_count':len(edges),'pairs_with_shared_positive_sources':sum(e['shared_positive_source_orbits']>0 for e in edges),'per_orbit':per,'pairwise':edges,'classes':classes}
 (base/'RESIDUAL_SUPPORT.json').write_text(json.dumps(summary,indent=2)+'\n')
 print(json.dumps({k:v for k,v in summary.items() if k not in ('classes','pairwise','per_orbit')},indent=2));print('orbit 82',per['82']);print('orbit 98',per['98']);print('elapsed',time.monotonic()-t0)
if __name__=='__main__':main()
