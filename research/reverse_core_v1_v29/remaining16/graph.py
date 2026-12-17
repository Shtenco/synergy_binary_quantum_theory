from support import *
pending=set(range(118))-old-{21}
H={i:set() for i in rows}
for i in rows:
 for w,*_ in rows[i][3]:H[i].update(j for j,v,t in hits(f.parse(w)) if j!=i)
H[21]={j for x in [e,s,z] for j,v,t in hits(x)}-{21,72,104}
H[104]={j for j,v,t in hits(z)}-{104}
def avoid(target):
 bad=set(target)|set(plan['protected'])
 for j in range(100):
    prev=len(bad)
    bad.update(i for i in H if H[i]&bad)
    if len(bad)==prev:return bad
if __name__=='__main__':
 for i in sorted(pending):
    print(i,len(avoid([i])),[j for j in H if i in H[j]])
