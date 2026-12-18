"""Private sources relative to ALL Q3 outputs (not just the 9 P orbits).
One constructive proposal per disjoint-square pair; exhaustive output support check.
"""
from remote import *
R=json.loads(Path('third_frontier.json').read_text())
def max3(s):
    a={i for i,x in enumerate(s) if x==4};b={i for i,x in enumerate(s) if x==5}
    links=set()
    for v,p,q in ops:
        if not b<=q or not a<=p|q:continue
        edges=sorted(p|q)
        opts=[tuple(k for k in range(4) if (abs(k-s[e])==1 if e in p else abs(k-s[e]) in (0,2))) for e in edges]
        for xs in it.product(*opts):
            y=bytearray(s)
            for e,x in zip(edges,xs):y[e]=x
            if max(y)>3:continue
            y=bytes(y)
            if dim(y):
                links.add((v,y))
                if len(links)>1:return links
    return links
def ld(s,v):
 a,b,c,d=sorted(s[k] for k in legs[v])
 return 0 if (a+b+c+d)%2 else max(0,1+(a+b-max(b-a,d-c))//2)
out=[];nc=0
for i,r in enumerate(R):
 y=bytes(map(int,r['word']))
 for a,b in it.combinations(range(6),2):
    f,g=squares[0][a],squares[0][b]
    if set(f)&set(g):continue
    edges=sorted(set(f)|set(g))
    # Require at least one raised 3 on each square, since otherwise E can return to Q3.
    if not any(y[k]==3 for k in f) or not any(y[k]==3 for k in g):continue
    z=bytearray(y)
    for k in edges:z[k]=0 if y[k]==1 else y[k]+1
    z=bytes(z)
    if z in direct or not dim(z) or max(z)!=4:continue
    nc+=1
    if max3(z)!={(0,y)}:continue
    vs={v for k in edges for v in pairs[k]}
    sz,tz=(math.prod(ld(s,v) for v in vs) for s in (z,y))
    out.append((i,r['word'],''.join(map(str,z)),(a,b),sz,tz))
covered={i for i,t,z,q,a,b in out};sufficient={i for i,t,z,q,a,b in out if a>=b}
print('tested',nc,'private candidates',len(out),'row orbits',len(covered),'potential invariant dimension',sum(R[i]['dim'] for i in covered))
print('dimension sufficient',sum(a>=b for i,w,z,q,a,b in out),'covered rows',len(sufficient),'potential invariant dimension',sum(R[i]['dim'] for i in sufficient))
Path('third_private.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
