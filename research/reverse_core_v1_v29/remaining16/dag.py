from repeat import *
def reach(key,db=db):
 goals=set(key)-old
 H1=H.copy()
 for j,w in db.items():
    if j in key:
        x=f.parse(w);hh=set(hits(x))
        assert {(i,v,t) for i,v,t in hh if i==j}=={(j,0,reps[j])}
        H1[j]={i for i,v,t in hh}-{j}
 seen=set(goals)
 for _ in range(120):
    n=len(seen)
    seen|={k for j in seen for k in H1[j] if k in old|goals}
    if len(seen)==n:break
 assert not seen&set(plan['protected'])
 order1=[]
 while seen:
    now=sorted(seen-{k for j in seen for k in H1[j]})
    if not now:break
    order1+=now
    seen-=set(now)
 return order1,seen
if __name__=='__main__':
 for i in range(1,16):
    ks=[j for n,j in enumerate(db) if i&(1<<(n//2))]
    a,b=reach(ks)
    print(ks,len(a),sorted(b)[:6])
 for j,w in db.items():print(j,sorted({k for k,v,t in hits(f.parse(w))}))
