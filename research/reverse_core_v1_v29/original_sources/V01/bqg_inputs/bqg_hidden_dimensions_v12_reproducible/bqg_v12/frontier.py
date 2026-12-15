"""V10 exact root-0 spin-support/coverage diagnostic, not nonzero amplitudes.
Input: 64 source/target pairs transcribed from pinned V9 leakage certificate.
"""
import itertools as it, functools as ft, collections as co, math, json
from pathlib import Path
H=Path(__file__).parent
V=range(16); AX=(1,2,4,8); ED=sorted((v,v^a) for v in V for a in AX if not v&a); IDX={x:i for i,x in enumerate(ED)}
def edge(v,w):return IDX[tuple(sorted((v,w)))]
L=[tuple(edge(v,v^a) for a in AX) for v in V]
def sq(a,b):return (edge(0,a),edge(a,a^b),edge(a^b,b),edge(b,0))
QS={q:sq(*q) for q in it.combinations(AX,2)}; Q=QS[(1,2)]
CO=[(v&((v^w)-1)).bit_count()%2 for v,w in ED]
def parse(s):return tuple(int(x,16) for x in s)
def key(s):return ''.join(format(x,'x') for x in s)
@ft.lru_cache(None)
def dl(s):
 a,b,c,d=s;lo=max(abs(a-b),abs(c-d));hi=min(a+b,c+d)
 return 0 if (a+b+c+d)%2 or hi<lo else (hi-lo)//2+1
@ft.lru_cache(maxsize=300000)
def dim(s):
 d=1
 for ls in L:
  d*=dl(tuple(s[i] for i in ls))
  if not d:break
 return d
def grade(s):return sum(x*y for x,y in zip(s,CO))%2
EOP={q:tuple((k,(-1,1)) for k in e) for q,e in QS.items()}
BOP=[]
for a,b in it.combinations_with_replacement(QS.values(),2):
 BOP.append(tuple((k,(-2,0,2) if k in a and k in b else (-1,1)) for k in sorted(set(a)|set(b))))
def outputs(s,ops):
 for o in ops:
  ix,vs=zip(*o)
  for ds in it.product(*vs):
   t=list(s)
   for k,a in zip(ix,ds):t[k]+=a
   if min(t)<0:continue
   t=tuple(t)
   if dim(t):yield t
def read():
 rows=[(int(i),parse(s),parse(t)) for i,s,t in (l.split() for l in (H/'witnesses.txt').read_text().splitlines())]
 assert [x[0] for x in rows]==list(range(64));assert all(len(s)==len(t)==32 and dim(s) and dim(t) for _,s,t in rows)
 return rows
def frontier(rows):
 old={s for _,s,_ in rows};e=co.defaultdict(int);b=co.defaultdict(int)
 for i,s,t in rows:
  es=set(outputs(t,EOP.values()));bs=set(outputs(t,BOP));assert es&old=={s} and not bs&old
  for z in es-old:e[z]|=1<<i
  for z in bs:b[z]|=1<<i
 assert all(grade(s)==0 for s in e) and all(grade(s)==1 for s in b)
 assert (len(e),len(b),sum(x.bit_count() for x in e.values()),sum(x.bit_count() for x in b.values()))==(3110,53061,4050,98438)
 return e,b
def reps(d):
 a={}
 for s,m in d.items():
  if m not in a or (dim(s),s)<(dim(a[m]),a[m]):a[m]=s
 return sorted(a.items(),key=lambda x:(-x[0].bit_count(),dim(x[1]),x[1]))
FULL=(1<<64)-1
def greedy(a):
 left=FULL;out=[]
 while left:
  m,s=min(a,key=lambda x:(-(x[0]&left).bit_count(),dim(x[1]),x[1]));assert m&left
  out.append((m,s));left&=~m
 return out
def pack(a):
 # A set of witness rows no single candidate covers twice proves a cardinality lower bound.
 co_masks=[0]*64
 for m,_ in a:
  for i in range(64):
   if m>>i&1:co_masks[i]|=m
 best=[]
 def rec(left,cur):
  nonlocal best
  if len(cur)+left.bit_count()<=len(best):return
  if not left:
   if len(cur)>len(best):best=cur[:]
   return
  # Any independent set is found by include/exclude; stop if enough for greedy upper bound.
  i=min((i for i in range(64) if left>>i&1),key=lambda i:(left&co_masks[i]).bit_count())
  rec(left&~co_masks[i],cur+[i])
  if len(best)<8:rec(left&~(1<<i),cur)
 rec(FULL,[])
 assert all((m&sum(1<<i for i in best)).bit_count()<=1 for m,_ in a)
 return best
def desc(x):
 m,s=x;return dict(sector=key(s),rows=[i for i in range(64) if m>>i&1],coverage=m.bit_count(),gauss_dimension=dim(s))
def support(s,t,ops):
 df={k for k in range(32) if s[k]!=t[k]}
 if len(df)>8:return False
 return any(df<={k for k,_ in o} and all(t[k]-s[k] in a for k,a in o) for o in ops)
def original(m):
 t=[1]*32
 for k in Q:t[k]=2*m-1
 yield tuple(t)
 groups=[((0,)+p,(1,4)) for p in it.product((0,2),repeat=3) if len(set(p))>1]+[((2,0,0,0),(2,4)),((0,2,2,2),(2,4))]
 for pat,q in groups:
  for vs in it.product((0,2),repeat=3):
   t=[1]*32
   for k,x in zip(Q,pat):t[k]=2*m-2+x
   for k,x in zip(QS[q],(2*m-1,)+vs):t[k]=x
   t=tuple(t);assert dim(t) and grade(t)==0;yield t
def unique_audit(new):
 want=co.defaultdict(list)
 for s in new:
  for q,o in EOP.items():
   for t in outputs(s,[o]):
    if max(t[k] for k in Q)>3:want[t].append((s,q))
 # Necessary finite layer bounds; other uniform rays are disjoint from Q and max transfer is 2.
 mn=min(max(1,(max(t[k] for k in Q)-1)//2) for t in want)
 mx=max((min(t[k] for k in Q)+4)//2 for t in want)
 old=set(it.chain.from_iterable(original(m) for m in range(mn,mx+1)));all_s=old|set(new)
 hits={}
 for t in want:
  gt=grade(t);hits[t]=[(s,'E' if grade(s)!=gt else 'B') for s in all_s if support(s,t,EOP.values() if grade(s)!=gt else BOP)]
 res=[]
 for s in new:
  ts=[(t,q) for t,pairs in want.items() for z,q in pairs if z==s];u=[(t,q) for t,q in ts if hits[t]==[(s,'E')]]
  poss=[]
  for t,q in u:
   ns=(0,*q,q[0]^q[1]);di=math.prod(dl(tuple(s[k] for k in L[v])) for v in ns);do=math.prod(dl(tuple(t[k] for k in L[v])) for v in ns)
   if do>=di:poss.append(dict(target=key(t),q=q,di=di,do=do))
  poss.sort(key=lambda x:(-x['do']/x['di'],x['di'],x['target']))
  res.append(dict(sector=key(s),Eoutputs=len(ts),unique_E=len(u),potential_injective=len(poss),top=poss[:3]))
 return dict(layers=[mn,mx],old_sectors=len(old),targets=len(want),results=res)
def main():
 rows=read();e,b=frontier(rows);em,bm=reps(e),reps(b);eg,bg=greedy(em),greedy(bm);pk=pack(em);assert len(eg)==8
 pairs=[]
 for i,(m,s) in enumerate(bm):
  if m.bit_count()+bm[0][0].bit_count()<64:break
  for n,t in bm[i+1:]:
   if m.bit_count()+n.bit_count()<64:break
   if m|n==FULL:pairs.append(((m,s),(n,t)))
 assert len(pairs)==1 and max(m.bit_count() for m,_ in bm)==52 and len(bg)==2
 bb=min(pairs,key=lambda p:sum(dim(x[1]) for x in p));oldD=sum(dim(s) for _,s,_ in rows);newD=sum(dim(s) for _,s in bb)
 out=dict(scope=__doc__,E_candidates=len(e),B_candidates=len(b),E_masks=len(em),B_masks=len(bm),E_incidence=sum(x.bit_count() for x in e.values()),B_incidence=sum(x.bit_count() for x in b.values()),E_greedy=[desc(x) for x in eg],E_packing=pk,E_lower=len(pk),E_upper=len(eg),B_min_cover=2,B_cover_mask_pairs=len(pairs),B_cover=[desc(x) for x in bb],old_source_dimension=oldD,B_pair_dimension=newD,old_injective_image_dimension_deficit_at_least=oldD-newD,E_only=unique_audit([s for _,s in eg]),B_only=unique_audit([s for _,s in bb]),mixed=unique_audit([s for _,s in eg+list(bb)]))
 (H/'frontier_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
