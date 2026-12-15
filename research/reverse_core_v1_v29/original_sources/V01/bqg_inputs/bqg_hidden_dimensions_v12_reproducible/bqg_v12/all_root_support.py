"""Exact necessary spin-support audit of the ten-sector mixed expansion at all 16 roots.
No claim of nonzero amplitudes; signed root-translation covariance is used only in subsequent amplitude transport.
"""
import itertools as it,math,json,functools as ft,collections as co
from pathlib import Path
import frontier as f
H=Path(__file__).parent
@ft.lru_cache(None)
def ops(v):
 qs={q:tuple(f.edge(x^v,y^v) for x,y in [(0,q[0]),(q[0],q[0]^q[1]),(q[0]^q[1],q[1]),(q[1],0)]) for q in it.combinations(f.AX,2)}
 es={q:tuple((k,(-1,1)) for k in e) for q,e in qs.items()}
 bs=[tuple((k,(-2,0,2) if k in a and k in b else (-1,1)) for k in sorted(set(a)|set(b))) for a,b in it.combinations_with_replacement(qs.values(),2)]
 return es,bs
@ft.lru_cache(None)
def old_range(lo,hi):return frozenset(it.chain.from_iterable(f.original(m) for m in range(lo,hi+1)))
def possible_sources(t,v,new):
 # All other original uniform rays have label 1 on every q0 edge. A >3 label there excludes them, even B.
 hiq=max(t[k] for k in f.Q);loq=min(t[k] for k in f.Q);assert hiq>3
 # Every source q0 label lies in [2m-2,2m], and each transition changes an edge by at most 2.
 lo=max(1,(hiq-1)//2);hi=(loq+4)//2;es,bs=ops(v)
 return [(s,'E' if f.grade(s)!=f.grade(t) else 'B') for s in old_range(lo,hi)|new if f.support(s,t,es.values() if f.grade(s)!=f.grade(t) else bs)]
def translate(s,v):
 t=[0]*32
 for k,(x,y) in enumerate(f.ED):t[f.edge(x^v,y^v)]=s[k]
 return tuple(t)
def main():
 data=json.loads((H/'frontier_results.json').read_text());new=frozenset(f.parse(x['sector']) for x in data['E_greedy']+data['B_cover']);order=[f.parse(x['sector']) for x in data['E_greedy']+data['B_cover']];res=[]
 for s in order:
  rows=[];tested=0;unique=0;roots=[]
  for v in f.V:
   es,_=ops(v);n=0;u=0
   for q,o in es.items():
    for t in f.outputs(s,[o]):
     if max(t[k] for k in f.Q)<=3:continue
     tested+=1;n+=1;src=possible_sources(t,v,new)
     if src!=[(s,'E')]:continue
     unique+=1;u+=1;ns=(v,v^q[0],v^q[1],v^q[0]^q[1]);di=math.prod(f.dl(tuple(s[k] for k in f.L[w])) for w in ns);do=math.prod(f.dl(tuple(t[k] for k in f.L[w])) for w in ns)
     if do>=di:rows.append(dict(root=v,q=q,target=f.key(t),translated_source=f.key(translate(s,v)),translated_target=f.key(translate(t,v)),di=di,do=do,ratio=do/di))
   roots.append(dict(v=v,tested=n,unique=u))
  rows.sort(key=lambda w:(-w['ratio'],w['di'],w['root'],w['target']));res.append(dict(sector=f.key(s),grade=f.grade(s),tested=tested,unique=unique,rank_possible=len(rows),roots=roots,top=rows[:12]));print(res[-1]['sector'],tested,unique,len(rows),'first',rows[:1],flush=True)
 (H/'all_root_support_results.json').write_text(json.dumps(dict(scope=__doc__,rows=res),indent=2)+'\n')
if __name__=='__main__':main()
